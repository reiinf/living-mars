// Q-08 independent display/ledger audit; whole-day flows never enter an intermediate observation.
import assert from 'node:assert/strict';
import {readFileSync as read,existsSync as exists} from 'node:fs';
import {dirname,resolve,join} from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';
import {createHash} from 'node:crypto';
const here=dirname(fileURLToPath(import.meta.url));
export function findRepo(input){
 const candidates=[input,process.env.LIVING_MARS_ROOT,process.env.MARS_REPO,resolve(here,'../living-mars'),resolve(here,'../../../..'),process.cwd()].filter(Boolean);
 if(input&&!exists(join(input,'data/world.json')))throw Error('Missing explicitly requested repo');
 const dir=candidates.find(p=>exists(join(p,'data/world.json'))&&exists(join(p,'src/world.js')));
 if(!dir)throw Error('Set LIVING_MARS_ROOT');return resolve(dir);
}
export const PINS={world:'1cad455b119becc2c87efea0e1c6e6f51398da487bc1db9261bc5f7f8a0de348',clock:'07aea0821d8b6139958e6fa62deff66f263791e605c64c9cf761634e522f5c2f',water:'4f9610dd76e197b2e17ba0a276926fe021b20040a573b67bd8290d50dca05929'};
export const V7_PIN='fb088a9ba2aa981c5ca3d2aa80f9f9c66141cd9dcbfd46d36f87fe9e92c81361';
const V7_WATER='43a83c2d7dab8721b777276834381db0e3eb90db26ba7da3d8222c0b9a5de3a3';
export const sha=b=>createHash('sha256').update(b).digest('hex');
export async function connect(input,baseline=true,specFilename="world.json"){
 const repo=findRepo(input),get=name=>read(join(repo,name)),imp=name=>import(pathToFileURL(join(repo,name)).href);
 const {DAY,createWorld,SITES}=await imp('src/world.js'),{HYDROLOGY_SITES:sites}=await imp('src/hydrology.js'),{createObservationClock}=await imp('src/observation-clock.js');
 const live=get('data/world.json'),livePin=sha(live),waterPin=sha(get('src/hydrology.js'));
 let w;if(baseline){
  // If the public simulation advances to VII, its predecessor remains an explicit, immutable test fixture.
  w=livePin===PINS.world?live:get('docs/research/Q-08/v6-world.json');
  assert.equal(sha(w),PINS.world,'wrong frozen V6 world');assert([PINS.water,V7_WATER].includes(waterPin),'unreviewed hydrology');
 }else if(specFilename==='world-v7-candidate.json'){
  w=livePin===V7_PIN?live:get('data/world-v7-candidate.json');
  assert.equal(sha(w),V7_PIN,'wrong V7 world');assert.equal(waterPin,V7_WATER,'unreviewed V7 hydrology');
 }else w=specFilename==='v6-frozen'?livePin===PINS.world?live:get('docs/research/Q-08/v6-world.json'):get('data/'+specFilename);
 const c=get('data/observation-clock.json'),pins={world:sha(w),clock:sha(c),water:waterPin};assert.equal(pins.clock,PINS.clock);
 const spec=JSON.parse(w),world=createWorld(spec),epoch=world.epoch,clock=createObservationClock(epoch,JSON.parse(c));
 const rawAge=a=>world.sample(epoch+a*DAY),rawUTC=u=>world.sample(clock.modelAtUtc(u));
 return {repo,spec,world,epoch,DAY,SITES,sites,clock,pins,rawAge,rawUTC};
}
export function local(s,p){
 const {ice,liquid,vapor,groundTempC:T}=s,d=s.diagnostics;
 const pore=Math.min(liquid,p.poreRetentionKgM2),open=Math.max(0,liquid-pore),areaFraction=Math.min(p.maxWetFraction,open/p.filmDepthKgM2),total=ice+liquid+vapor;
 const H=p.heatCapacityMJ*T+.334*liquid+2.834*vapor,salt=d.saltDissolved,solid=p.saltKgM2-salt;
 assert.equal(d.saltTotal,p.saltKgM2);assert([ice,liquid,vapor,pore,open,areaFraction,salt,solid].every(x=>Number.isFinite(x)&&x>=-1e-12));
 assert(Math.abs(total-p.iceKgM2)<1e-8&&Math.abs(open-d.exposedLiquidKgM2)<1e-9&&Math.abs(pore-d.poreRetainedKgM2)<1e-9&&Math.abs(areaFraction-s.coverage)<1e-12);
 return {waterKgM2:{ice,liquid,vapor,pore,open,total},areaFraction,areaCm2:areaFraction*10000,TgroundC:T,saltKgM2:{dissolved:salt,solid,total:p.saltKgM2},H_MJm2:H,pressureMbar:d.localPressureMbar};
}
export function brief(s,i,m){
 const x=local(s.hydrology.sites[i],m.sites[m.SITES[i].id]);
 assert(s.notes.every(n=>n.day<=s.day));return {age:s.age,dayLabel:s.day+1,stage:s.stage,wetEntry:s.notes.find(n=>n.key==='wet-'+i)?.day??null,...x};
}
// Independent endpoint interpolation (not the Q07 bisection). Stocks interpolate, not instantaneous T→phase equilibrium.
// Return the first *representable real millisecond*, auditing both sides. No prediction is supplied to UI.
export function crossing(m,i,target,strict=false,last=180){
 const pred=s=>strict?s.hydrology.sites[i].liquid>target:s.hydrology.sites[i].liquid>=target;
 let a=m.rawAge(0);assert(!pred(a));
 for(let d=1;d<=last;d++){
  const b=m.rawAge(d);if(!pred(b)){a=b;continue;}
  const lo=a.hydrology.sites[i].liquid,hi=b.hydrology.sites[i].liquid,exact=d-1+(target-lo)/(hi-lo);
  let u=m.clock.firstUtc(m.epoch+exact*m.DAY);
  // Rounding at 13-digit epoch, strict > vs >= and UTC granularity can differ by one ms.
  if(!pred(m.rawUTC(u)))u++;
  if(pred(m.rawUTC(u-1)))u--;
  assert(pred(m.rawUTC(u))&&!pred(m.rawUTC(u-1)),'first millisecond');
  const end=m.clock.firstUtc(m.epoch+d*m.DAY);
  return {utc:new Date(u).toISOString(),utcMs:u,interpolatedAge:m.rawUTC(u).age,firstFullAge:d,fullUTC:new Date(end).toISOString()};
 }return null;
}
export function snapshotEvents(m){
 const i=1,p=m.sites.hellas,ev={
  firstAny:crossing(m,i,p.poreRetentionKgM2,true),oneMgOutside:crossing(m,i,p.poreRetentionKgM2+1e-6),
  stageThreshold:crossing(m,i,p.poreRetentionKgM2+.025*p.filmDepthKgM2)};
 const world=m.rawUTC(ev.stageThreshold.utcMs);
 assert.equal(world.stage,1);assert.equal(m.rawUTC(ev.stageThreshold.utcMs-1).stage,0);
 const integer=Date.parse(ev.stageThreshold.fullUTC),key='wet-1';
 assert(!m.rawUTC(integer-1).notes.some(x=>x.key===key));
 assert.equal(m.rawUTC(integer).notes.find(x=>x.key===key)?.day,ev.stageThreshold.firstFullAge);
 return {...ev,samples:{firstCompleted:brief(m.rawAge(ev.oneMgOutside.firstFullAge),i,m),
   stageFrame:brief(world,i,m),journalCompleted:brief(m.rawUTC(integer),i,m)}};
}
