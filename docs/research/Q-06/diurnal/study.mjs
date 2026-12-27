/** Deterministic research outputs for the 0.9.13 canonical source at retrieval. */
import {canonical,run,parameters,integrateDay,init,insolation,K,SITES} from './diurnal.mjs';
const END=2272,NOW=44.867071875;
const {frames,meta}=canonical(END);
const empty=frames.find(d=>d.heat===0)?.day;
if(empty!==1585)throw Error('canonical trajectory changed: research needs revalidation');
const baseWindows=[[0,END],[44,45],[45,46],[0,687],[empty,empty+1],[empty,END],[2200,END]];
const digest=r=>({
 site:r.site,parameters:r.parameters,start:r.start,end:r.end,substeps:r.substeps,
 initial:r.initial,final:r.final,energyDeltaJ:r.energyDeltaJ,waterDeltaKg:r.waterDeltaKg,integratedClosureJ:r.integratedClosureJ,
 maximumDailyAnomalyJ:Math.max(...r.daily.map(d=>Math.abs(d.anomalyJ))),
 periods:r.periods,
 checkpoints:r.daily.filter(x=>[1,44,45,46,60,100,150,300,687,1585,1586,1650,1800,2000,2272].includes(x.day)),
 sampleNowNearest:r.trace[44]?.reduce((a,b)=>Math.abs(a.age-NOW)<Math.abs(b.age-NOW)?a:b,r.trace[44][0]),
 });
function doRun(index,options={},substeps=96,start=0,end=END,windows=baseWindows,traceDays=[44]){
 try{return digest(run({frames,index,start,end,options,substeps,windows,traceDays}));}
 catch(e){return {site:SITES[index].id,options,substeps,start,end,rejected:e.message};}
}
const results={meta:{...meta,ageAtStudy:NOW,ageAtStudyUTC:'2026-12-27T05:12:02.112Z',heatExhaustionDay:empty,end:END,
 earthDaySeconds:K.day,solarDaySeconds:K.sol,yearSeconds:K.year,meaning:'conditional same-net-energy replay; no world change'},
 dailyControls:[],depthCases:[],convergence:[],sensitivity:[],starts:[],contact:[],dryChecks:[],
 canonicalFrames:frames.filter(d=>[0,44,45,46,687,1585,1586,2272].includes(d.day))};
for(let i=0;i<3;i++){
 results.dailyControls.push(doRun(i,{layout:'whole'},1));
 for(const layout of ['buried','shallow'])results.depthCases.push(doRun(i,{layout}));
}
for(const substeps of [48,192])results.convergence.push(doRun(1,{layout:'shallow'},substeps));
// Refine the independent V6 exhaustion anchor. The 900s anchor check below
// reproduces the genesis replay of this whole post-source year.
for(const substeps of [384,768])results.convergence.push(doRun(1,{layout:'shallow'},substeps,empty,END,[[empty,END]],[]));
// Same genesis and finite stock; do not select a scenario to maximize liquid.
for(const options of [
 {gamma:150},{gamma:525},{transmission:.35},{transmission:.85},{sensible:0},{sensible:8},{alpha:3.2e-8},{alpha:5e-8},{solarScale:0}
])results.sensitivity.push(doRun(1,{layout:'shallow',...options},48));
results.sensitivity.push(doRun(1,{layout:'buried',burialFactor:3},48));
// Independent pressure-matched local replay from actual current and exhaustion
// V6 states, as comparison only. Not a reset of genesis runs or the world.
for(const start of [44,empty])for(const layout of ['buried','shallow']){
 const end=start===44?46:END;
 results.starts.push(doRun(1,{layout},96,start,end,[[start,end]],start===44?[44]:[]));
}
// Recompute the inherited contact boundary from the replay's OWN bulk sensible
// temperature, still not an atmosphere-coupled world. This is a falsification
// of the exact-budget constraint, not a second addition of baseline energy.
for(const layout of ['buried','shallow'])results.contact.push(doRun(1,{layout,budget:'contact'},96));
// Independent dry scale check at Jezero: published thermal inertias of two
// terrains. No calibration to the held-out delta-T values was performed.
// Extra single-factor trials diagnose why the baseline amplitude is too low.
// The combined bracketing trial is not a fitted model or an independent validation.
for(const [gamma,lambda,observedAmplitude] of [[230,94,87],[525,73,56]]){
 const geo={id:'valles',lat:18.44,lon:77.45};
 const sample=Array.from({length:687},(_,d)=>[d,insolation((d+.5)*K.day,geo.lat,geo.lon).ls*180/Math.PI]);
 const d=sample.reduce((a,b)=>Math.abs(a[1]-lambda)<Math.abs(b[1]-lambda)?a:b)[0],f={ice:0,liquid:0,vapor:0,groundTempC:-63,p:6.9,pco2:6.6,q:0,target:-63};
 for(const [variant,options,harmonic] of [
  ['baseline',{},false],
  ['first-harmonic heat capacity',{},true],
  ['Jezero TES albedo', {albedo:.147},false],
  ['zero sensible damping', {sensible:0},false],
  ['higher SW transmission', {transmission:.85},false],
  ['combined permissive bracket (NOT calibration)', {albedo:.147,sensible:0,transmission:.85},true]
 ]){
  let p=parameters(geo.id,{layout:'buried',gamma,...options});
  // Semi-infinite conduction at one frequency has admittance
  // Y=Gamma*sqrt(omega/2)*(1+i), so a dry lumped parallel RC uses
  // Cs=Gamma/sqrt(2*omega), G=Gamma*sqrt(omega/2). C total unchanged.
  if(harmonic){const Cnew=p.Cs/Math.sqrt(2);p={...p,Cs:Cnew,Cd:p.C-Cnew,Cwet:p.C-Cnew};}
  let s=init(p,f),z;
  for(let k=d-12;k<=d;k++){z=integrateDay(p,s,geo,k,f,f,192);s=z.state;}
  const a=z.metrics.maxSkin-z.metrics.minSkin;
  results.dryChecks.push({variant,gamma,Ls:sample[d][1],observedAmplitude,computedAmplitude:a,minC:z.metrics.minSkin,maxC:z.metrics.maxSkin,biasK:a-observedAmplitude,
    note:'dry conditional dry skin scale test at assigned mean -63 C; not a station hindcast'});
 }
}
console.log(JSON.stringify(results,null,2));
