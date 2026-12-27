import fs from 'node:fs'; import os from 'node:os';import path from 'node:path';import {pathToFileURL,fileURLToPath} from 'node:url';
import {DAY,YEAR,AREA,P0,T0,E,A0,refFlux,wetTarget,dryFit,rc,narrowTarget,legacyTarget,orbit,capacity,radiativeStep,inverseStep} from './energy.mjs';
const here=path.dirname(fileURLToPath(import.meta.url));
const app=path.resolve(path.join(here,'../../../..'));
export const repo=path.resolve(process.env.MARS_ROOT || process.env.LIVING_MARS_ROOT || path.join(app,'docs/research/frozen-v7'));

const sum=arr=>arr.reduce((s,v)=>s+v,0),mean=arr=>sum(arr)/arr.length,round=x=>Number(x.toFixed(7));
function sampleRow(s){return {d:s.day,p:s.pressure,pc:s.atmosphere.diagnostics.species.co2.partialMbar,T:s.temp+273.15,heat:s.geology.heat,deep:s.geology.gas,ice:s.hydrology.sites.map(x=>x.ice),liq:s.hydrology.sites.map(x=>x.liquid),gasLedger:s.atmosphere.diagnostics.totals}} 
function selected(rows){
  const indices=[0,44,65,75,100,266,365,687,1585,2250,2748];
  const positive=rows.filter(x=>x.heat===0),peak=rows.reduce((a,b)=>a.T>=b.T?a:b);
  return {peakDay:peak.d,peakC:round(peak.T-273.15),heatExhausted:positive.length?positive[0].d:null,hellasLiquidModelDays:rows.filter(r=>r.liq[1]>=1e-6).length,
    frames:indices.filter(i=>i<rows.length).map(i=>{const r=rows[i];return {day:i,c:round(r.T-273.15),p:round(r.p),pco2:round(r.pc),heat:round(r.heat),deep:round(r.deep),hellasLiquidKgM2:round(r.liq[1])}})};
}
// Install ONE expression replacement in an OS temporary, never in the repo.
// Import the real V7 modules in full so temperature-dependent gas, water and history feed back.
export async function fullReplays(n=2748){
 const spec=JSON.parse(fs.readFileSync(path.join(repo,'data/world.json')));
 if(spec.historyRevision!=='nacl-genesis-v1'||spec.chapters?.[0]?.engine!=='climate-v7'||spec.chapters.length!==1)throw Error('Requires V7 fixture; set MARS_ROOT to a 0.9.18 checkout.');
 const roots=[],record={};const old='const greenhouse=.017*(greenhouseCO2Mbar-CO2_REFERENCE_PARTIAL_MBAR)*k;';
 try{
 for(const name of ['v7','narrow','noExtra']){
  const dir=fs.mkdtempSync(path.join(os.tmpdir(),'livingmars-energy-'));roots.push(dir);
  fs.cpSync(path.join(repo,'src'),path.join(dir,'src'),{recursive:true});fs.writeFileSync(path.join(dir,'package.json'),'{"type":"module"}');
  const f=path.join(dir,'src','airclimate.js');let code=fs.readFileSync(f,'utf8');
  if(code.split(old).length!==2)throw Error('Changed temperature equation; separate audit required');
  if(name!=='v7'){code=code.replace(old,name==='narrow'?'const greenhouse=narrowTarget(greenhouseCO2Mbar)*k;':'const greenhouse=0;');
   if(name==='narrow'){fs.copyFileSync(path.join(here,'energy.mjs'),path.join(dir,'src','q10energy.mjs'));code="import {narrowTarget} from './q10energy.mjs';\n"+code;}
   fs.writeFileSync(f,code);
  }
  const {createWorld}=await import(pathToFileURL(path.join(dir,'src','world.js')).href);
  for(const control of (name==='narrow'?['impact','gasOnly','noImpact']:['impact'])){
   const conf=structuredClone(spec);if(control!=='impact')conf.chapters[0].heat=0;if(control==='noImpact')conf.chapters[0].volatiles=0;
   const w=createWorld(conf);record[name+'_'+control]=Array.from({length:n+1},(_,d)=>sampleRow(w.sample(w.epoch+d*DAY*1e3)));
  }
 }
 return record;
 }finally{for(const r of roots)fs.rmSync(r,{recursive:true,force:true});}
}
// Pressure trajectory is prescribed from V7 in this separate global energy experiment;
// no claim either the hypothetical heat in J or this temperature already exists in VII.
export function box(rows,options={}){
 let T=T0,maxResidual=0,supplied=0,min=Infinity,max=-Infinity,xAtPeak=null,maxFlux=0;
 const chosen=[],coast=[],opts={...options};delete opts.sourceJ;
 const Q=options.sourceJ??0,initial=rows[0].heat;
 for(let d=0;d<rows.length-1;d++){
  const a=rows[d],b=rows[d+1];
  // The fraction only chooses a delivery calendar; Q is an independent hypothetical stock.
  const dayFrac=initial>0?(a.heat-b.heat)/initial:0, inc=Q/AREA*dayFrac;
  const z=radiativeStep(T,a.p,b.p,(a.pc+b.pc)/2,d,{...opts,geothermalJm2:inc});
  T=z.T;maxResidual=Math.max(maxResidual,Math.abs(z.residual));supplied+=z.heat;maxFlux=Math.max(maxFlux,z.heat/DAY);
  if(T>max){max=T;xAtPeak=d+1}min=Math.min(min,T);
  if(d+1>=rows.length-YEAR)coast.push(T);
  if([1,44,65,75,100,266,365,687,1585,2250,2748].includes(d+1))chosen.push([d+1,round(T-273.15)]);
 }
 return {minC:round(min-273.15),maxC:round(max-273.15),peakDay:xAtPeak,lastOrbitMeanC:round(mean(coast)-273.15),lastOrbitRangeC:[round(Math.min(...coast)-273.15),round(Math.max(...coast)-273.15)],sampleDaysC:chosen,sourceDebtJm2:supplied,peakSourceWm2:maxFlux,maxResidualJm2:maxResidual};
}
export function seasonalControl({eccentric=true,gamma=250,steps=4}={}){
 const observed=[97.3,105.7,123.2,126.1],errors=[2.7,2.3,2.4,2.3],solarObserved=[96.8,103.8,130.5,122.4];
 let T=T0,avg=[[],[],[],[]],sw=[[],[],[],[]];const yr=YEAR;
 for(let d=0;d<Math.ceil(yr*4);d++){
  const q=radiativeStep(T,6.36,6.36,P0,d,{gamma,eccentric,steps,mode:'wet'});T=q.T;
  if(d+.5>3*yr && d+.5<=4*yr){let i=Math.floor(orbit(d+.5).ls/90);avg[i].push(q.lw/DAY);sw[i].push(q.sw/DAY);}
 }
 const olr=avg.map(a=>round(mean(a))), solar=sw.map(a=>round(mean(a))),rmse=x=>Math.sqrt(mean(x.map((v,i)=>(v-observed[i])**2)));
 return {observed,errors,solarObserved,olr,solar,annual:round(mean(avg.flat())),rmse:round(rmse(olr)),allSeasons1Sigma:olr.every((v,i)=>Math.abs(v-observed[i])<=errors[i]),matchedAnnualConstantRmse:round(rmse(observed.map(()=>refFlux)))};
}
export async function results(){
 const rows=await fullReplays();const r=rows.v7_impact, narrow=rows.narrow_impact;
 const compare=[P0,10,20,50,100,175].map(p=>({p,legacyK:round(legacyTarget(p)),narrowK:round(narrowTarget(p)),wetModelK:round(wetTarget(p)),withinDry:p>=6&&p<=100}));
 const rad={};for(const [id,rs,opts] of [
  ['warmCurve',r,{}],['dryNarrow',r,{mode:'narrow'}],['refNoExtraGH',r,{mode:'reference'}],['noImpulseOrGas',rows.narrow_noImpact,{}],
  ['homogeneousBlackbody',r,{mode:'blackbody'}],['naturalAlbedoSensitivityLow',r,{albedo:.22}],['naturalAlbedoSensitivityHigh',r,{albedo:.28}],
  ['circularSameAnnual',r,{eccentric:false}],['finiteAnalogue',r,{sourceJ:1.008e17}]]){
   rad[id]=box(rs,opts);
 }
 const signed=[],plus=[],peakAt=[];for(let i=0;i<r.length-1;i++){const f=inverseStep(r[i],r[i+1]); signed.push(f);plus.push(Math.max(0,f));if(f>60)peakAt.push(i);}
 const exhausted=r.find(x=>x.heat===0).d;
 return {baseline:'mars-01, VII, one genesis, 86400 s/step; offline, NOT a new history',pressureTarget:compare,
  fullReplays:Object.fromEntries(Object.entries(rows).map(([k,a])=>[k,selected(a)])),differences:{
  maxGasPressureMbar:Math.max(...narrow.map((v,i)=>Math.abs(v.p-r[i].p))),maxDeepGasMbarEq:Math.max(...narrow.map((v,i)=>Math.abs(v.deep-r[i].deep))),
  maxHeatUnits:Math.max(...narrow.map((v,i)=>Math.abs(v.heat-r[i].heat)))},seasonal:{eccentric:seasonalControl(),circular:seasonalControl({eccentric:false})},
  diagnosticEnergy:rad,inverseRequires:{scope:'surface-temperature equivalent conditional on assumed radiation and capacity, NOT geological stock measurement',peakSignedWm2:Math.max(...signed),minSignedWm2:Math.min(...signed),peakDay:signed.indexOf(Math.max(...signed)),meanSignedThroughExhaustionWm2:mean(signed.slice(0,exhausted)),
  netJThroughExhaustion:sum(signed.slice(0,exhausted))*DAY*AREA,totalPositiveJThroughExhaustion:sum(plus.slice(0,exhausted))*DAY*AREA}};
}
if(process.argv[1]&&path.resolve(process.argv[1])===fileURLToPath(import.meta.url))console.log(JSON.stringify(await results(),null,2));
