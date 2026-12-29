import {createHash} from 'node:crypto';import {readFile,writeFile} from 'node:fs/promises';import {resolve} from 'node:path';import {pathToFileURL} from 'node:url';import assert from 'node:assert/strict';
import {advance,sealedCapacity} from './infiltration.mjs';
import {warmFluid,pureVaporPa} from './fluid.mjs';import {laboratory,satoControls} from './laboratory.mjs';
export const OBS_SHA256='55e151566ffe7bbbd0b65b09e1a61b8a890102660067406a5dbec87742af19a5';
const DAY=86400000,HORIZON=36525,SITES=['valles','hellas','olympus'],EXAMPLE=103;
export async function verifyBaseline(repo){
 const blobs=JSON.parse(await readFile(new URL('./baseline-blobs.json',import.meta.url),'utf8'));
 for(const [f,digest] of Object.entries(blobs)){const b=await readFile(resolve(repo,f));assert.equal(createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex'),digest,f);}
}
export async function sampler(repo){
 const {createWorld}=await import(pathToFileURL(resolve(repo,'src/world.js')));
 const spec=JSON.parse(await readFile(resolve(repo,'data/world.json'),'utf8'));
 assert.equal(spec.historyRevision,'coupled-water-genesis-v1');const w=createWorld(spec);
 return age=>{
  const s=w.sample(w.epoch+age*DAY);assert.equal(s.daily.engine,'climate-v9');
  return s.geochemistry.sites.map((g,i)=>{
    const h=s.hydrology.sites[i],dose=g.liquidKgM2;
    assert.equal(g.liquidKgM2,h.liquid);
    return {age,site:g.siteId,groundC:h.groundTempC,saltMolal:g.saltMolKgWater,waterKg:dose,exposedWaterKg:h.diagnostics.exposedLiquidKgM2,
      dissolvedSaltKg:g.dissolvedSaltKgM2,drySaltKg:g.undissolvedSaltKgM2,iceKg:h.ice,vaporKg:h.vapor,ambientPa:100*g.localPressureMbar,
      waterVaporPartialPa:100*g.gasPartialsMbar.h2o,canRetain:h.diagnostics.bulkCanRetainLiquid};
  });
 };
}
export function classify(s){
 if(s.waterKg===0)return 'no-liquid';
 if(s.exposedWaterKg===0)return 'no-exposed-donor';
 if(!s.canRetain)return 'native-phase-not-supported';
 if(!warmFluid(s.groundC,s.saltMolal))return 'outside-warm-fluid-interval';
 if(s.ambientPa<pureVaporPa(s.groundC))return 'bulk-pressure-unsupported';
 return 'conditional-warm-exposed';
}
const base={areaM2:.2,pondAreaM2:1,depthM:.1,deltaTheta:.25,permeabilityM2:1e-13,capillaryPa:1000,gravityMS2:3.71,directionDownCos:1};
export const scenarios={
 reference1h:{...base,seconds:3600},
 reference1d:{...base,seconds:86400},
 slow1h:{...base,permeabilityM2:1e-15,seconds:3600},
 slow1d:{...base,permeabilityM2:1e-15,seconds:86400},
 fast1h:{...base,permeabilityM2:1e-11,seconds:3600},
 weakSuction1h:{...base,capillaryPa:100,seconds:3600},
 strongSuction1h:{...base,capillaryPa:5000,seconds:3600},
 noSuction1h:{...base,capillaryPa:0,seconds:3600},
 up1h:{...base,directionDownCos:-1,seconds:3600},
 biggerReceiver1d:{...base,areaM2:1,seconds:86400},
 noContact1h:{...base,connected:false,seconds:3600},
 pureFluidCoefficient1h:{...base,pureFluidCoefficients:true,seconds:3600},
 earthG1h:{...base,gravityMS2:9.81,seconds:3600},
 zeroG1h:{...base,gravityMS2:0,seconds:3600}
};
export function nativeProbe(s,opt){
 if(classify(s)!=='conditional-warm-exposed')return null;
 const fluid=warmFluid(s.groundC,s.saltMolal),w=s.exposedWaterKg,ratio=w/s.waterKg;
 // Same native parcel partition: existing pore-retained liquid and proportional salt
 // are *not* refilled/remapped into this assumed extra connected dry increment.
 const salt=s.dissolvedSaltKg*ratio,initial={frontM:0,donorWaterKg:w,donorSaltKg:salt};
 const p={...opt,densityKgM3:opt.pureFluidCoefficients?fluid.pureDensityKgM3:fluid.densityKgM3,
  viscosityPaS:opt.pureFluidCoefficients?fluid.pureViscosityPaS:fluid.viscosityPaS,ambientPa:s.ambientPa,vaporPa:pureVaporPa(s.groundC)};
 const x=advance(initial,p,opt.seconds),emptyGasVolumeM3=p.areaM2*p.deltaTheta*p.depthM;
 const sealed=sealedCapacity(initial,p,emptyGasVolumeM3),sealedLarger=sealedCapacity(initial,p,2*emptyGasVolumeM3);
 const wBudget=w+(s.waterKg-w)+s.iceKg+s.vaporKg,sBudget=salt+(s.dissolvedSaltKg-salt)+s.drySaltKg;
 const wFinal=x.donorWaterKg+x.receiverWaterKg+(s.waterKg-w)+s.iceKg+s.vaporKg,
       saltFinal=x.donorSaltKg+x.receiverSaltKg+s.dissolvedSaltKg-salt+s.drySaltKg;
 assert(Math.abs(wBudget-wFinal)<1e-10&&Math.abs(sBudget-saltFinal)<1e-10);
 return {transferWaterKg:x.transferredWaterKg,transferSaltKg:x.transferredSaltKg,frontM:x.frontM,donorRemainingKg:x.donorWaterKg,
   saltRemainingKg:x.donorSaltKg,donorFraction:x.transferredWaterKg/w,frontLimitM:x.frontLimitM,reason:x.reason,
   gate:x.gate,pressureBeforePa:x.pressureNumeratorBeforePa,pressureAfterPa:x.pressureNumeratorAfterPa,totalWaterResidualKg:wFinal-wBudget,totalSaltResidualKg:saltFinal-sBudget,
   sealedStaticMaximumWaterKg:sealed.maxSolutionM3*p.densityKgM3*w/(w+salt),sealedTwiceGasStaticMaximumWaterKg:sealedLarger.maxSolutionM3*p.densityKgM3*w/(w+salt),
   sealedNoDynamics:true,sealedGasPressureAtLimitPa:sealed.gasPressureAtLimitPa,waterMassBefore:w,saltBefore:salt,fluid};
}
function stat(){return {n:0,min:Infinity,max:-Infinity,sum:0,minAge:null,maxAge:null};}
function add(a,v,age){assert(Number.isFinite(v));if(v<a.min){a.min=v;a.minAge=age;}if(v>a.max){a.max=v;a.maxAge=age;}a.n++;a.sum+=v;}
function finish(a){return {n:a.n,min:a.n?a.min:null,max:a.n?a.max:null,minAge:a.minAge,maxAge:a.maxAge,mean:a.n?a.sum/a.n:null};}
export async function research(repo,obs){
 await verifyBaseline(repo);const s=await sampler(repo);
 const out={base:'df74fe9340eb11ff10cd803f8b3b972c44eb26d5',history:'coupled-water-genesis-v1',horizon:HORIZON,
  caveat:'Independent fixed-snapshot experiments only (no summation over days); existing exposed water split, native pore retained stock stays unchanged as external background; area, depth, Δθ, k,Pc all assumed geometry/material; no field inference. Single-phase warm fluid.',
  scenarioInputs:scenarios,native:{},exampleAge:EXAMPLE,example:s(EXAMPLE).map(row=>({row,classification:classify(row),
   outcomes:Object.fromEntries(Object.entries(scenarios).map(([k,v])=>[k,nativeProbe(row,v)]))})),laboratory:laboratory(obs),sato:satoControls()};
 const agg={};for(const id of SITES)agg[id]={phaseCounts:{},sourceWater:stat(),sourceTemp:stat(),saltM:stat(),
   outputs:Object.fromEntries(Object.keys(scenarios).map(key=>[key,{unsupportedCount:0,admissibleCount:0,water:stat(),salt:stat(),fraction:stat(),front:stat(),
    sealedMax:stat(),waterClosure:stat(),saltClosure:stat()}]))};
 for(let day=0;day<=HORIZON;day++)for(const r of s(day)){
   const a=agg[r.site],phase=classify(r);a.phaseCounts[phase]=(a.phaseCounts[phase]??0)+1;
   if(phase!=='conditional-warm-exposed')continue;
   add(a.sourceWater,r.exposedWaterKg,day);add(a.sourceTemp,r.groundC,day);add(a.saltM,r.saltMolal,day);
   for(const [name,opt] of Object.entries(scenarios)){
    const x=nativeProbe(r,opt),v=a.outputs[name];
    if(!x.gate.supported){v.unsupportedCount++;continue;}v.admissibleCount++;
    add(v.water,x.transferWaterKg,day);add(v.salt,x.transferSaltKg,day);add(v.fraction,x.donorFraction,day);add(v.front,x.frontM,day);
    add(v.sealedMax,x.sealedStaticMaximumWaterKg,day);add(v.waterClosure,Math.abs(x.totalWaterResidualKg),day);add(v.saltClosure,Math.abs(x.totalSaltResidualKg),day);
   }
 }
 for(const id of SITES){const a=agg[id];for(const k of ['sourceWater','sourceTemp','saltM'])a[k]=finish(a[k]);
  for(const z of Object.values(a.outputs))for(const k of ['water','salt','fraction','front','sealedMax','waterClosure','saltClosure'])z[k]=finish(z[k]);
  out.native[id]=a;}
 return out;
}
if(process.argv[1]&&pathToFileURL(resolve(process.argv[1])).href===import.meta.url){
 const [repo,obsPath,outPath]=process.argv.slice(2);if(!(repo&&obsPath&&outPath))throw Error('node run.mjs <published IX checkout> <Tsai observations JSON> <out.json>');
 const sourceBytes=await readFile(obsPath);
 assert.equal(createHash('sha256').update(sourceBytes).digest('hex'),OBS_SHA256,'pinned observations JSON');
 const res=await research(repo,JSON.parse(sourceBytes));res.observationsSHA256=OBS_SHA256;
 await writeFile(outPath,JSON.stringify(res,null,2)+'\n');
 console.log('Q26 native scan complete',Object.fromEntries(Object.entries(res.native).map(([s,r])=>[s,r.phaseCounts])));
}
