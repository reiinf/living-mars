// Usage: node study.mjs [--quick|--full|--refine] > results.json
import {reference,run,REV,ids} from './replay.mjs';
import {createHash} from 'node:crypto';import {readFileSync} from 'node:fs';
const sha=p=>createHash('sha256').update(readFileSync(new URL(p,import.meta.url))).digest('hex');
const args=process.argv.slice(2),quick=args.includes('--quick'),fine=args.includes('--refine');
if(args.some(a=>!['--quick','--full','--refine'].includes(a)))throw Error('Use --quick, --full or --refine');
const N=quick?60:2272, defaultDt=450, CACHE=new Map;
const get=(id,end,noImpact)=>{const k=[id,end,noImpact].join('/');if(!CACHE.has(k))CACHE.set(k,reference(id,end,noImpact));return CACHE.get(k);};
const epoch=Date.parse('2026-12-25T17:18:24.945Z'),asOfUTC='2026-12-27T15:00:00Z',age=(Date.parse(asOfUTC)-epoch)/86400000*30;
const subset=(o,keys)=>Object.fromEntries(keys.map(k=>[k,o[k]]));
function slim(r,keep){
 const w=Object.fromEntries(Object.entries(r.windows).map(([k,a])=>[k,{...subset(a,['begin','end','hoursLiquid','hoursLiquidUnderIllumination','liquidPeakKg','liquidMinKg','firstLiquidEndAge','lastLiquidEndAge','wettestDepthM','surfaceMinK','surfaceMaxK','hoursSupersaturatedLiquid','skinFrostRiskHours','firstCO2FrostRisk','domainUnknownHours','minCO2MarginK','maxVaporDryPartialRatio','peakPoreFill']),
  flux:subset(a.flux,['swAbsJ','lwAbsDownJ','lwUpJ','sensibleJ','bottomJ','surfaceNetJ','meltKg','freezeKg','sublimateKg','depositIceKg','evaporateKg','condenseKg','headFromPoresKg','headToPoresKg','maxPoreVaporDryRatio']),
  original:subset(a.canonicalEnd,['T','airK','pressurePa','liquid','ice','vapor','geoHeatLeft'])}]));
 const cc=Object.fromEntries(Object.entries(r.checkpoints).map(([k,a])=>[k,subset(a,['skinK','waterKgM2','saltKgM2','iceKgM2','liquidKgM2','vaporKgM2','headVaporKgM2','depthBarycentreM','maxPoreFillFraction'])]));
 return {...subset(r,['site','noImpact','dt','depthM','layerCount','geometry','audit']),checkpoints:cc,windows:w,selected:r.selected?keep?r.selected:subset(r.selected,['modelAge','iceKgM2','liquidKgM2','vaporKgM2','skinK','localSolarTimeH','airK','pressurePa']):null};
}
function experiment(key,id,noImpact=false,options={},dt=defaultDt,end=N,keep=false){
 const ref=get(id,end,noImpact),r=run({ref,options,dt,end,observeAge:age,fullLayers:keep});return {key,...slim(r,keep)};
}
const out={revision:REV,sourceSHA256:{column:sha('./column.mjs'),replay:sha('./replay.mjs'),study:sha('./study.mjs')},basis:'offline one-square-metre bounded soil, no change to the canonical trajectory',asOfUTC,modelAgeAtAsOf:age,scenarios:[]};
if(!fine){
 for(const id of ids){out.scenarios.push(experiment('reference-'+id,id,false,{},450,N,true));out.scenarios.push(experiment('no-impact-'+id,id,true));}
 const options=[
 ['clear',{transmission:.82,skyEmissivity:.23}],['dusty',{transmission:.48,skyEmissivity:.52}],['opaque-LW',{transmission:.65,skyEmissivity:.85}],
 ['air-diurnal-envelope',{airSwingK:8}],['buried10cm',{burialM:.10}],['sealed',{permeability:0}],['lower-pore-D',{D600:2e-5}],['higher-pore-D',{D600:5e-4}]];
 for(const [key,p] of options)out.scenarios.push(experiment(key,'hellas',false,p));
}else{
 for(const [dt,refine] of [[900,1],[450,1],[225,1],[112.5,1],[450,2],[225,2],[112.5,2],[112.5,4]]){
  out.scenarios.push(experiment('time-and-grid-'+dt+'-'+refine,'hellas',false,{refine},dt,quick?60:160));}
 // Hold mesh fixed from genesis through exhaustion + 1 MY on three clocks.
 if(!quick)for(const dt of [900,450,225])out.scenarios.push(experiment('post-heat-'+dt,'hellas',false,{},dt,N));
}
console.log(JSON.stringify(out,null,1));
