import {readFileSync as read,existsSync as exists,writeFileSync as write} from 'node:fs';
import {dirname,resolve,join} from 'node:path';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {createHash} from 'node:crypto';
import {runCellPair} from './transport.mjs';
function locate(){
 const starts=[process.env.LIVING_MARS_ROOT,dirname(fileURLToPath(import.meta.url)),process.cwd()].filter(Boolean);
 for(const start of starts)for(let p=resolve(start);;p=dirname(p)){
  for(const candidate of [p,join(p,'living-mars')])if(exists(join(candidate,'data/observation-clock.json'))&&exists(join(candidate,'src/hydrology.js')))return candidate;
  if(dirname(p)===p)break;
 }throw Error('Set LIVING_MARS_ROOT to a Living Mars checkout');
}
export const root=locate();
const at=x=>join(root,x),file=x=>read(at(x)),sha=b=>createHash('sha256').update(b).digest('hex');
// The Q-08 spill stand is tied to the V6 chronology from which its donor was taken.
const liveSpec=file('data/world.json'),frozen='docs/research/Q-08/v6-world.json';
const spec=sha(liveSpec)==='1cad455b119becc2c87efea0e1c6e6f51398da487bc1db9261bc5f7f8a0de348'?liveSpec:exists(at(frozen))?file(frozen):liveSpec,policy=file('data/observation-clock.json');
const hashes={world:sha(spec),clock:sha(policy)};
if(hashes.world!=='1cad455b119becc2c87efea0e1c6e6f51398da487bc1db9261bc5f7f8a0de348'||
   hashes.clock!=='07aea0821d8b6139958e6fa62deff66f263791e605c64c9cf761634e522f5c2f')
 throw Error('World/clock changed: audit this new basis; do not silently substitute it.');
const {createWorld,DAY,SITES}=await import(pathToFileURL(at('src/world.js')));
const {HYDROLOGY_SITES}=await import(pathToFileURL(at('src/hydrology.js')));
const {createObservationClock}=await import(pathToFileURL(at('src/observation-clock.js')));
const world=createWorld(JSON.parse(spec)),clock=createObservationClock(world.epoch,JSON.parse(policy));
const site='hellas',idx=SITES.findIndex(s=>s.id===site),p=HYDROLOGY_SITES[site];
export function getFrame(instant){
 const model=typeof instant==='string'?clock.modelAtUtc(Date.parse(instant)):world.epoch+instant*DAY;
 if(!Number.isFinite(model)||model<world.epoch||model>world.epoch+730*DAY)throw new RangeError('This short-window lab accepts model ages 0..730 only');
 const x=world.sample(model).hydrology.sites[idx],d=x.diagnostics;
 return {utc:new Date(clock.firstUtc(model)).toISOString(),age:(model-world.epoch)/DAY,site,areaM2:1,
   ice:x.ice,liquid:x.liquid,vapor:x.vapor,temperatureC:x.groundTempC,saltTotal:d.saltTotal,saltDissolved:d.saltDissolved,
   poreRetainedKg:d.poreRetainedKgM2,exposedKg:d.exposedLiquidKgM2,coverage:d.coverage,activity:d.waterActivity,
   pressureMbar:d.localPressureMbar,vaporPartialMbar:d.vaporPartialMbar,poreCapacityKg:p.poreRetentionKgM2,
   dryMol:p.dryGasMolM2,columnHeatCapacityJK:p.heatCapacityMJ*1e6};
}
export const settings=Object.freeze({
 sealed:{labK:0},level:{slopeDeg:0},open:{},higherSill:{sillM:.005},
 cold:{skyK:210},coldHighSill:{skyK:210,sillM:.005},throttled:{labK:2.23e-4},
 permeable:{labK:5.21e-3},noVaporExchange:{exchangePerDay:0},
 shiftedCapacity:{capacityShiftKg:.01},viscosity2:{viscosity:.002},viscosity5:{viscosity:.005},
 narrowPatch:{pondM2:.005},widePatch:{pondM2:.02}
});
export function analyze(){
 const frames=[64,'2026-12-27T21:04:14.000Z',65,68].map(getFrame);
 const cases={};
 for(const [key,f] of ['before','requested','firstDay','areaThresholdDay'].map((k,i)=>[k,frames[i]])){
  cases[key]={};
  for(const [name,opt] of Object.entries(settings)){
   const r=runCellPair(f,opt);cases[key][name]={
    exportH2Og:1000*r.crossedWaterKg,exportNaClg:1000*r.crossedSaltKg,poreIntakeG:1000*r.absorbedWaterKg,
    netIceOnSkinG:1000*r.netSkinFreezeKg,netFreezingG:1000*r.netFusionFreezeKg,evaporationG:1000*r.evapKg,sublimationG:1000*r.sublimeKg,
    dewG:1000*r.dewKg,frostG:1000*r.frostKg,IRlostJ:r.irToSpaceJ,frictionJ:r.frictionHeatJ,
    initialDonorPondMm:r.geometry.initialDonorPondDepthMm,receiverFreeWaterG:r.final[1].surfaceWaterKg*1000,
    residual:r.residual};
  }
 }
 const convergence=Object.fromEntries(['open','cold','shiftedCapacity','higherSill'].map(key=>{
   const runs=[20,10,5,2.5,1.25].map(stepS=>{const x=runCellPair(frames[2],{...settings[key],stepS});return {
    stepS,exportG:x.crossedWaterKg*1000,surfaceIceG:x.netSkinFreezeKg*1000,
    vaporTransferG:(x.evapKg+x.sublimeKg-x.dewKg-x.frostKg)*1000,errorJ:x.residual.energyJ};});
   return [key,runs];
 }));
 return {schema:1,experiment:'Q08-H: finite liquid transfer between two subareas of the same Hellas model m²; not the world.',
  input:hashes,referenceUtc:'2026-12-27T21:04:14.000Z',timescale:'one hour per independent stand, no history feedback',
  frames,cases,convergence,defaultGeometry:runCellPair(frames[2]).geometry,
  decision:{experiment:'GO independently',canonicalRouting:'NO-GO',actualDischarge:null,reason:'Microtopography, prior saturation, local brine phase law, skin temperature and K are unmeasured; controls reverse the answer.'}};
}
// Copy of named independent chemistry-control outputs (published precision). No
// runtime dependency on a sibling directory. The cross-suite audit can regenerate them.
export const CHEM_SNAPSHOT=Object.freeze({
 reference:'Q-08 brinechem/results.json, hellasSelected.Bodnar[day=65]; independently replayed from genesis, not the live frame',
 day:65,ice:22.27827383,liquid:1.703164636,vapor:.01856153165,T:-8.563069768,aw:.9178235637,pv:2.569573403,P:114.7974506
});
export function alternativeFrame(){
 const s=CHEM_SNAPSHOT,f=getFrame(s.day);
 return {...f,ice:s.ice,liquid:s.liquid,vapor:s.vapor,temperatureC:s.T,activity:s.aw,
  pressureMbar:s.P,vaporPartialMbar:s.pv,poreRetainedKg:s.liquid,exposedKg:0,coverage:0};
}
export function compact(a){
 const columns=['exportH2Og','exportNaClg','poreIntakeG','netIceOnSkinG','evaporationG','dewG','IRlostJ',
   'initialDonorPondMm','receiverFreeWaterG'];
 const errorBound={waterKg:0,saltKg:0,energyJ:0};
 const cases=Object.fromEntries(Object.entries(a.cases).map(([time,group])=>[time,Object.fromEntries(Object.entries(group).map(([k,row])=>{
  for(const key in errorBound)errorBound[key]=Math.max(errorBound[key],Math.abs(row.residual[key]));
  return [k,columns.map(col=>row[col])];
 }))]));
 const f=alternativeFrame(),r=runCellPair(f);
 return {...a,caseColumns:columns,cases,controlFromDay0:{...CHEM_SNAPSHOT,initialExposedKg:0,
  finalFreeWaterKg:r.final.map(x=>x.surfaceWaterKg),exportH2Og:1000*r.crossedWaterKg,waterResidualKg:r.residual.waterKg},
  largestAbsoluteResidual:errorBound};
}
if(process.argv[1]&&pathToFileURL(resolve(process.argv[1])).href===import.meta.url){
 const args=process.argv.slice(2);
 if((args[0]==='--at'||args[0]==='--age')&&args.length!==2)throw Error('Use --at <UTC ISO instant> or --age <0..730>');
 const instant=args[0]==='--at'?args[1]:args[0]==='--age'?Number(args[1]):null;
 const data=instant===null?analyze():(()=>{const f=getFrame(instant);return {initialFrame:f,notice:'independent one-hour conditional experiments, not observations',
  controls:Object.fromEntries(['sealed','level','open','higherSill','cold'].map(k=>[k,runCellPair(f,settings[k])]))};})();
 const out=JSON.stringify(instant===null&&!args.includes('--full')?compact(data):data,(k,v)=>typeof v==='number'?Number(v.toPrecision(11)):v,2)+'\n';
 if(process.argv[2]==='--save')write(new URL('results.json',import.meta.url),out);else process.stdout.write(out);
}
