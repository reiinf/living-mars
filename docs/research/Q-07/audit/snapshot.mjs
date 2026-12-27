/** Fixed-time canonical snapshot + independent analytical benchmark for dry finite soil.
 * No update to world, UTC, simulation or public journal. Additional threshold checks are offline only.
 */
import fs from 'node:fs'; import path from 'node:path'; import {fileURLToPath,pathToFileURL} from 'node:url';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {geometry,harmonicSlab,SOL,MY} from './physics.mjs';
const here=path.dirname(fileURLToPath(import.meta.url));
export const repo=[process.env.LIVING_MARS_ROOT,path.resolve(here,'../living-mars'),path.resolve(here,'../../../..'),path.resolve(here,'../../..'),process.cwd()].filter(x=>x&&fs.existsSync(path.join(x,'src/world.js'))&&fs.existsSync(path.join(x,'data/world.json')))[0];
if(!repo)throw Error('Set LIVING_MARS_ROOT to the unmodified V6 project root.');
const code=p=>import(pathToFileURL(path.resolve(repo,p)).href),read=p=>fs.readFileSync(path.resolve(repo,p)),hash=s=>crypto.createHash('sha256').update(s).digest('hex');
const spec=read('data/world.json'),policy=read('data/observation-clock.json');
export const config={world:hash(spec),clock:hash(policy),source:hash(read('src/world.js')),water:hash(read('src/hydrology.js'))};
assert.equal(config.world,'1cad455b119becc2c87efea0e1c6e6f51398da487bc1db9261bc5f7f8a0de348');assert.equal(config.clock,'07aea0821d8b6139958e6fa62deff66f263791e605c64c9cf761634e522f5c2f');assert.equal(config.source,'9446875eb28e4717375257c6c247956e56b10115949bc79b960ea41faab581a5');assert.equal(config.water,'4f9610dd76e197b2e17ba0a276926fe021b20040a573b67bd8290d50dca05929');
const {createWorld,DAY,STAGES}=await code('src/world.js'),{createObservationClock}=await code('src/observation-clock.js'),{HYDROLOGY_SITES}=await code('src/hydrology.js');
export function make(){
 const world=createWorld(JSON.parse(spec)),clock=createObservationClock(world.epoch,JSON.parse(policy));
 const at=u=>world.sample(clock.modelAtUtc(u)),byAge=d=>world.sample(world.epoch+d*DAY);
 const rows=Object.entries(HYDROLOGY_SITES);
 function snapshot(input){
  const u=typeof input==='number'?input:Date.parse(input);assert(Number.isSafeInteger(u)&&u>=world.epoch);
  const x=at(u);assert.equal(x.day,Math.floor(x.age));assert(x.notes.every(n=>n.day<=x.day));
  const sites=x.hydrology.sites.map((s,i)=>{
   const [id,p]=rows[i];assert(Math.abs(s.ice+s.liquid+s.vapor-p.iceKgM2)<1e-8);
   const pLiquid=Math.min(s.liquid,p.poreRetentionKgM2),open=Math.max(0,s.liquid-p.poreRetentionKgM2);
   assert(Math.abs(open-s.diagnostics.exposedLiquidKgM2)<1e-12);assert(Math.abs(pLiquid-s.diagnostics.poreRetainedKgM2)<1e-12);
   assert(Math.abs(s.coverage-Math.min(p.maxWetFraction,open/p.filmDepthKgM2))<1e-12);
   assert.equal(s.diagnostics.saltTotal,p.saltKgM2);
   return {id,iceKgM2:s.ice,liquidKgM2:s.liquid,vaporKgM2:s.vapor,poreKgM2:pLiquid,exposedKgM2:open,wetFraction:s.coverage,TcolumnC:s.groundTempC,TairProxyC:s.diagnostics.localTempC,pressureMbar:s.diagnostics.localPressureMbar,saltKgM2:p.saltKgM2};
  });return {utc:new Date(u).toISOString(),age:x.age,dayLabel:x.day+1,stage:STAGES[x.stage].name,TglobalC:x.temp,pMbar:x.pressure,pCO2Mbar:x.atmosphere.diagnostics.species.co2.partialMbar,
   sites,journal:x.notes.filter(n=>n.key.startsWith('column-liquid')||n.key.startsWith('wet-')).map(n=>({age:n.day,key:n.key}))};
 }
 // Earliest integer UTC millisecond crossing. Monotonicity required only within first bracket.
 function firstCross(predicate,last=365){
  for(let d=0;d<=last;d++){
   if(!predicate(byAge(d)))continue;const ceil=clock.firstUtc(world.epoch+d*DAY);
   let a=clock.firstUtc(world.epoch+Math.max(0,d-1)*DAY),b=ceil;
   while(b-a>1){let mid=a+Math.floor((b-a)/2);if(predicate(at(mid)))b=mid;else a=mid;}
   assert(predicate(at(b)));if(b>world.epoch)assert(!predicate(at(b-1)));
   return {firstSampleUtc:new Date(b).toISOString(),firstSampleAge:at(b).age,firstFullAge:d,firstFullUtc:new Date(ceil).toISOString()};
  }return null;
 }
 function thresholds(){
  const hellas=s=>s.hydrology.sites[1];const liquid=firstCross(s=>hellas(s).liquid>=1e-6),exposed=firstCross(s=>hellas(s).diagnostics.exposedLiquidKgM2>=1e-6),wet=firstCross(s=>hellas(s).coverage>=.025);
  const a=at(Date.parse(wet.firstSampleUtc)),b=at(Date.parse(wet.firstFullUtc)-1),c=at(Date.parse(wet.firstFullUtc));
  assert.equal(a.stage,1);assert(!b.notes.some(n=>n.key==='wet-1'));assert(c.notes.some(n=>n.key==='wet-1'&&n.day===wet.firstFullAge));
  return {liquid,exposed,wet,wetFirstSampleLiquidKgM2:hellas(a).liquid,wetFirstFullLiquidKgM2:hellas(c).liquid,wetFirstFullExposedKgM2:hellas(c).diagnostics.exposedLiquidKgM2,wetFirstFullFraction:hellas(c).coverage};
 }
 function geometryAt(input){return snapshot(input).sites.map((s,i)=>{let [id,p]=rows[i],g=geometry({capacityJm2K:1e6*p.heatCapacityMJ,dryGasMolM2:p.dryGasMolM2,iceKgM2:s.iceKgM2,liquidKgM2:s.liquidKgM2,vaporKgM2:s.vaporKgM2,pressureMbar:s.pressureMbar,TparcelK:s.TcolumnC+273.15});let cases=[SOL,MY].map(period=>{let h=harmonicSlab({D:g.depthM,gamma:270,alpha:3.93e-8,period,fluxAmplitude:1}),z=h.amplitude(0),phaseDeg=Math.atan2(z[1],z[0])*180/Math.PI;return {period,skinDepthM:h.delta,DoverDelta:g.depthM/h.delta,amplitudeVsDeep:Math.hypot(...z)*270*Math.sqrt(h.omega),phaseDeg,lagBeyondDeepEarthDays:(-phaseDeg-45)/360*period/86400}});return {id,g,cases}})}
 return {world,clock,byAge,snapshot,thresholds,geometryAt};
}
if(process.argv[1]&&path.resolve(process.argv[1])===fileURLToPath(import.meta.url)){
 const a=make(),times=process.argv.slice(2),stamp=times[0]??'2026-12-27T15:00:00Z';
 console.log(JSON.stringify({config,snapshots:(times.length?times:[stamp]).map(t=>a.snapshot(t)),offlineThresholdsChecked:a.thresholds(),geometryAndBoundaryChecks:a.geometryAt(stamp)},null,2));
}
