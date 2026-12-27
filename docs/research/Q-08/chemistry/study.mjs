import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';
import {curves,requiredWt,solution,headTest,splitSurface,filmConcentration,coldSolidEndpoint,materialEnvelopes} from './chemistry.mjs';
import {step} from './replay.mjs';
const here=path.dirname(fileURLToPath(import.meta.url));
const options=[process.env.MARS_REPO,path.resolve(here,'../../../..'),path.resolve(here,'../living-mars')].filter(Boolean);
const repo=options.find(p=>fs.existsSync(path.join(p,'data/world.json'))&&fs.existsSync(path.join(p,'src/world.js')));
if(!repo)throw Error('Set MARS_REPO to the Living Mars checkout');
const {createWorld,DAY,SITES}=await import(pathToFileURL(path.join(repo,'src/world.js')).href),
 {HYDROLOGY_SITES}=await import(pathToFileURL(path.join(repo,'src/hydrology.js')).href),
 {createObservationClock}=await import(pathToFileURL(path.join(repo,'src/observation-clock.js')).href);
export const pins={world:'1cad455b119becc2c87efea0e1c6e6f51398da487bc1db9261bc5f7f8a0de348',clock:'07aea0821d8b6139958e6fa62deff66f263791e605c64c9cf761634e522f5c2f'};
function readPinned(name,hash){
 const choices=[path.join(repo,'data',name),...(name==='world.json'?[path.join(repo,'docs/research/Q-08/v6-world.json')]:[])];
 for(const p of choices){if(!fs.existsSync(p))continue;const b=fs.readFileSync(p);if(createHash('sha256').update(b).digest('hex')===hash)return JSON.parse(b);}
 throw Error('Нет проверенной редакции '+name+': исследования заново привязать, не перезаписывать');}
const spec=readPinned('world.json',pins.world),pol=readPinned('observation-clock.json',pins.clock);
export const canonical=createWorld(spec),epoch=canonical.epoch,clock=createObservationClock(epoch,pol);
const zeros=()=>({waterKg:0,saltKg:0,perStepHeatMJ:0,cumulativeHeatMJ:0,chargeMol:0});
function pickWater({ice,liquid,vapor,groundTempC}){return {ice,liquid,vapor,groundTempC};}
const sig=n=>Math.abs(n)<1e-14?0:+n.toPrecision(10);
const compact=o=>Array.isArray(o)?o.map(compact):o!==null&&typeof o==='object'?Object.fromEntries(Object.entries(o).map(([k,v])=>[k,compact(v)])):typeof o==='number'?sig(o):o;
const KEYS=['V6','Bodnar','BodnarMatched','BodnarHalf','BodnarSealed'],ages=new Set([43,64,65,68,70,71,72,75]);
const curveFor=k=>k==='V6'?curves.V6:k==='BodnarMatched'?curves.BodnarMatched:curves.Bodnar,accessFor=k=>k==='BodnarHalf'?.5:k==='BodnarSealed'?0:1;
function crossing(prev,now,t){
 if(prev>=t||now<t||now<=prev)return null;return (t-prev)/(now-prev);
}
function wall(age){return new Date(clock.firstUtc(epoch+age*DAY)).toISOString();}
export function run(N=365){
 if(!Number.isInteger(N)||N<1||N>1500)throw RangeError('1..1500 модельных земных суток');
 // Forcing is the V6 regional boundary at this endpoint, not read from a future local state.
 const sim={};const opening=canonical.sample(epoch).hydrology.sites;let maxControlKg=0,maxControlK=0;
 const closure=zeros(),startH={};
 for(const [i,g] of SITES.entries()){sim[g.id]={};const p=HYDROLOGY_SITES[g.id];startH[g.id]=p.heatCapacityMJ*opening[i].groundTempC;
  for(const k of KEYS)sim[g.id][k]={state:pickWater(opening[i]),cumulativeQ:0,events:{},samples:[]};}
 for(let day=1;day<=N;day++){
  const column=canonical.sample(epoch+day*DAY).hydrology.sites;
  for(const [i,{id}] of SITES.entries()){const p=HYDROLOGY_SITES[id],d=column[i].diagnostics;
   for(const k of KEYS){const e=sim[id][k],old=e.state,x=step(old,d.localTempC,d.localPressureMbar,p,curveFor(k),accessFor(k)),s=x.state; e.cumulativeQ+=x.heatMJ;
    if(k==='V6'){for(const name of ['ice','liquid','vapor'])maxControlKg=Math.max(maxControlKg,Math.abs(s[name]-column[i][name]));
     maxControlK=Math.max(maxControlK,Math.abs(s.groundTempC-column[i].groundTempC));}
    if(Object.values(pickWater(s)).some(v=>!Number.isFinite(v))||[s.ice,s.liquid,s.vapor,x.solidSaltKg,x.dissolvedSaltKg].some(v=>v< -1e-12))throw Error('Invalid phase');
    closure.waterKg=Math.max(closure.waterKg,Math.abs(s.ice+s.liquid+s.vapor-p.iceKgM2));
    closure.saltKg=Math.max(closure.saltKg,Math.abs(x.dissolvedSaltKg+x.solidSaltKg+x.inertSaltKg-p.saltKgM2));
    closure.perStepHeatMJ=Math.max(closure.perStepHeatMJ,Math.abs(x.heatResidualMJ));
    closure.cumulativeHeatMJ=Math.max(closure.cumulativeHeatMJ,Math.abs(p.heatCapacityMJ*s.groundTempC+.334*s.liquid+2.834*s.vapor-startH[id]-e.cumulativeQ));
    closure.chargeMol=Math.max(closure.chargeMol,Math.abs(x.NaPlusMol-x.ClMinusMol));
    for(const [name,level] of Object.entries({oneMgLiquid:1e-6,oneMgOutside:p.poreRetentionKgM2+1e-6,twoAndHalfPercent:p.poreRetentionKgM2+.025*p.filmDepthKgM2})){
     if(e.events[name])continue;const f=crossing(old.liquid,s.liquid,level);
     if(f!==null){const age=day-1+f;e.events[name]={age,fullFrame:day,wallUTC:wall(age)};}
    }
    if(id==='hellas'&&ages.has(day)&&['V6','Bodnar'].includes(k))
      e.samples.push({day,ice:s.ice,liquid:s.liquid,vapor:s.vapor,T:s.groundTempC,open:x.openKg,
       saltWt:x.wt,awProxy:x.aw,headPvMbar:d.localPressureMbar*s.vapor/(p.dryGasMolM2*.01801528+s.vapor),
       totalPMbar:d.localPressureMbar});
    e.state=s;
   }
  }
 }
 const events=Object.fromEntries(SITES.map(({id})=>[id,Object.fromEntries(KEYS.map(k=>[k,sim[id][k].events]))]));
 const at65s=sim.hellas.V6.samples.find(s=>s.day===65),a=at65s&&sim.hellas.Bodnar.samples.find(s=>s.day===65);
 let head65=null;
 if(at65s){const c=at65s,salt=HYDROLOGY_SITES.hellas.saltKgM2,film=splitSurface(c.liquid,HYDROLOGY_SITES.hellas.poreRetentionKgM2,salt);
  head65={V6:headTest(c.T,c.awProxy,c.headPvMbar,c.totalPMbar),
     candidate:headTest(a.T,a.awProxy,a.headPvMbar,a.totalPMbar),
     V6homogeneousFilm:film,halfFilmSeparatePaths:['freeze','evaporate'].map(mode=>filmConcentration(film.openWaterKg,film.openSaltKg,film.openWaterKg/2,mode)),
     bodnarRequiredSaltWtAtCanonicalTemperature:requiredWt(-c.T,curves.Bodnar),
     maxLiquidWaterAtV6Temp:salt*(1/requiredWt(-c.T,curves.Bodnar)-1)};
 }
 return compact({scope:'independent local binary replay; not observations or changed world',endModelEarthDay:N,pristineInputs:pins,
    controls:{maxStockDiffKg:maxControlKg,maxTemperatureDiffK:maxControlK},closure,events,
    hellasSelected: {V6:sim.hellas.V6.samples,Bodnar:sim.hellas.Bodnar.samples},head65,
    hypotheticalFrozenAllHellas:coldSolidEndpoint(24,.24),nonlocalReferencesPerDryKg:materialEnvelopes(1)});
}
if(process.argv[1]&&path.resolve(process.argv[1])===fileURLToPath(import.meta.url))process.stdout.write(JSON.stringify(run(),null,2)+'\n');
