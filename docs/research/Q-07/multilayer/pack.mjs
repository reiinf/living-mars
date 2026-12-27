// Build publication-sized, reproducible result. Raw inputs are not required at runtime.
import {readFileSync as read} from 'node:fs';import{createHash}from'node:crypto';import{dirname,resolve}from'node:path';import {fileURLToPath} from 'node:url';import {reference} from './replay.mjs';
const d=dirname(fileURLToPath(import.meta.url)),[fullP=resolve(d,'results.json'),refP=resolve(d,'convergence.json')]=process.argv.slice(2);
const buf=p=>read(p),sha=x=>createHash('sha256').update(x).digest('hex'),raw=buf(fullP),rr=buf(refP),a=JSON.parse(raw),b=JSON.parse(rr);
const r=(x,k=7)=>x==null?null:Number(x.toFixed(k));
if(!a.scenarios.some(x=>x.key==='higher-pore-D')||!b.scenarios.some(x=>x.key==='post-heat-225'))throw Error('Use full-length --full and --refine');
for(const [key,p] of Object.entries(a.sourceSHA256)){if(sha(read(resolve(d,key+'.mjs')))!==p||b.sourceSHA256[key]!==p)throw Error('stale raw file '+key);}
const primary=a.scenarios.filter(x=>x.key.startsWith('reference-'));
const timing=['surfaceMaxK','liquidPeakKg','hoursLiquid','firstLiquidEndAge','lastLiquidEndAge'];
const epoch=Date.parse('2026-12-25T17:18:24.945Z');
const rows=a.scenarios.map(s=>{
 const t=s.windows['0-2272'],y=s.windows['0-687'],late=s.windows['1585-2272'],o=s.audit;
 return [s.key,r(s.selected.liquidKgM2),r(t.firstLiquidEndAge),r(t.lastLiquidEndAge),r(t.liquidPeakKg),r(y.hoursLiquid),r(late.hoursLiquid),r(late.liquidPeakKg),r(late.surfaceMaxK),r(late.flux.sublimateKg),r(late.flux.depositIceKg),r(t.maxVaporDryPartialRatio),r(t.flux.maxPoreVaporDryRatio),r(t.peakPoreFill),o.maxWaterResidualKg,o.maxAbsoluteEnthalpyResidualPerStepJ,o.maxCumulativeEnthalpyResidualJ];
});
const profiles=Object.fromEntries(primary.map(s=>{
 const x=s.selected,ref=reference(s.site,Math.ceil(x.modelAge)),original=ref.world.sample(epoch+x.modelAge*86400000).hydrology.sites[ref.index];
 return [s.site,{modelAge:x.modelAge,depthM:r(s.depthM),referenceOldV6:{liquidKg:r(original.liquid),iceKg:r(original.ice),vaporKg:r(original.vapor),groundK:r(original.groundTempC+273.15)},
  localSolarHour:r(x.localSolarTimeH),airK:r(x.airK),dryPressurePa:r(x.pressurePa),candidateSkinK:r(x.skinK),headVaporKg:r(x.headVaporKgM2),canonicalHeatCapacityMJ:s.geometry.gamma/Math.sqrt(s.geometry.alpha)*s.depthM/1e6,
  layers:x.layers.map(v=>[v.fromM,v.toM,v.temperatureK,v.iceKgM2,v.brineWaterKgM2,v.poreVaporKgM2,v.saltKgM2,v.dissolvedSaltKgM2].map(n=>r(n,9)))}];
}));
const outputs={schema:1,revision:a.revision,snapshotUTC:a.asOfUTC,requestedModelAge:a.modelAgeAtAsOf,areaM2:1,thresholdKg:1e-6,
 note:'Offline scenario; dates of trace liquid are numerical crossing brackets, not a discovery. Open-water area is NOT CALCULATED. Rows give full precision residuals, rounded descriptive metrics. Age is physical model days of 86400 s.',
 reproduces:{sourceSHA256:a.sourceSHA256,completeRawSHA256:sha(raw),convergenceRawSHA256:sha(rr)},
 scenarios:{fields:['case','liquidAtSnapshotKg','firstTraceAge','lastTraceAge','wholePeakKg','hoursWetFirst687d','hoursWetLate1585_2272','maxLiquidKgLate','maxSkinKLate','repeatedIceToVaporKgLate','repeatedVaporToIceKgLate','maxHeadPvOverPdry','maxPorePvOverPdry','maxPoreFractionFilled','maxMassResidualKg','maxEnergyResidualPerStepJ','maxCumulativeEnergyResidualJ'],rows},
 refinement:{fields:['case','dtS','n','segmentDays',...timing,'skinKAt100Days','liquidAt100DaysKg'],rows:b.scenarios.map(s=>{const key=s.windows['0-160']?'0-160':'1585-2272',w=s.windows[key];return[s.key,s.dt,s.layerCount,key,...timing.map(k=>r(w[k])),r(s.checkpoints[100].skinK),r(s.checkpoints[100].liquidKgM2)];})},
 crossSections:{fields:['topM','bottomM','K','iceKg','brineH2OKg','poreVaporKg','saltKg','dissolvedSaltKg'],sites:profiles}};
console.log(JSON.stringify(outputs,null,0));
