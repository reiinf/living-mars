/** Q21 numerical comparison; no new weather, pressure, or forcing at any resolution. */
import fs from 'node:fs';
import {createHash} from 'node:crypto';
import {fileURLToPath} from 'node:url';
import {createWorld,DAY,SITES} from '../../frozen-v8/src/world.js';
import {createObservationClock} from '../../frozen-v8/src/observation-clock.js';
import {HYDROLOGY_SITES,stepHydrologyTimed,initialHydrology} from '../../../../src/hydrology.js';
import {openingColumn} from '../../../../src/hydroclimate.js';
import {createWorld as candidateWorld} from '../../../../src/world.js';
const get=s=>JSON.parse(fs.readFileSync(new URL(s,import.meta.url)));
const spec=get('../../frozen-v8/data/world.json'),policy=get('../../frozen-v8/data/observation-clock.json');
const AS_OF='2026-12-28T06:27:26.000Z',dt=[86400,43200,21600,10800,5400,2700],DAY_SEC=86400,PHASE=1e-6,WET=.025;
const keys=['ice','liquid','vapor','groundTempC'],flowKeys=['melt','freeze','evaporation','sublimation','deposition','condensation'];
const total=s=>s.ice+s.liquid+s.vapor;
const close=(a,b,tol,why)=>{if(Math.abs(a-b)>tol||!Number.isFinite(a)||!Number.isFinite(b))throw Error(`${why}: ${a} vs ${b}`);};
const epoch=Date.parse(spec.epoch),clock=createObservationClock(epoch,policy),lived=(clock.modelAtUtc(Date.parse(AS_OF))-epoch)/DAY,historyDays=Math.ceil(lived),horizon=36525,refineThrough=3000;
const zero=()=>Object.fromEntries(flowKeys.map(k=>[k,0]));
function summaryRow(s,p){return {ice:s.ice,liquid:s.liquid,vapor:s.vapor,T_C:s.groundTempC,saltKgM2:p.saltKgM2};}
function freshRecord(s,p){return {opening:summaryRow(s,p),maxWaterResidual:0,maxHeatStepResidualMJ:0,maxCumulativeHeatResidualMJ:0,maxFlowResidual:0,saltInvariant:true,minStock:0,
 heatNetMJ:0,heatInMJ:0,heatOutMJ:0,flowCumulative:zero(),firstLiquidDay:null,lastLiquidDay:null,maxLiquidKgM2:0,maxLiquidDay:0,firstWetDay:null,lastWetDay:null,maxCoverage:0,firstPhaseEndpoint:{},checkpoints:{}};}
function accumulator(a,b,g,T,P,d,i,day,p){
 const {state:z,flows:f,diagnostics:x}=b;
 const diffWater=Math.abs(total(z)-total(a));g.maxWaterResidual=Math.max(g.maxWaterResidual,diffWater,Math.abs(total(z)-p.iceKgM2));
 const heatError=Math.abs(x.boundaryHeatMJ-x.sensibleHeatMJ-x.latentHeatMJ);
 g.maxHeatStepResidualMJ=Math.max(g.maxHeatStepResidualMJ,heatError);g.heatNetMJ+=x.boundaryHeatMJ;g.heatInMJ+=Math.max(0,x.boundaryHeatMJ);g.heatOutMJ+=Math.max(0,-x.boundaryHeatMJ);
 g.maxCumulativeHeatResidualMJ=Math.max(g.maxCumulativeHeatResidualMJ,Math.abs(g.heatNetMJ-(p.heatCapacityMJ*(z.groundTempC-g.opening.T_C)+.334*z.liquid+2.834*z.vapor)));
 g.maxFlowResidual=Math.max(g.maxFlowResidual,...[
 z.ice-a.ice-f.freeze-f.deposition+f.melt+f.sublimation,
 z.liquid-a.liquid-f.melt-f.condensation+f.freeze+f.evaporation,
 z.vapor-a.vapor-f.sublimation-f.evaporation+f.deposition+f.condensation].map(Math.abs));
 if(![z.ice,z.liquid,z.vapor,...Object.values(f)].every(k=>Number.isFinite(k)&&k>=0))throw Error('negative or invalid stock/flow');
 if(x.saltTotal!==p.saltKgM2||x.saltDissolved<0||x.saltDissolved>p.saltKgM2)throw Error('salt budget');
 g.minStock=Math.min(g.minStock,z.ice,z.liquid,z.vapor);for(const k of flowKeys){g.flowCumulative[k]+=f[k];if(f[k]>PHASE&&g.firstPhaseEndpoint[k]===undefined)g.firstPhaseEndpoint[k]=day+(i+1)*d/DAY_SEC;}
}
const checkpoints=new Set([1,historyDays,90,120,365,687,1000,3000,5000,10000,horizon]);
function pair(){return {n:0,maxAbs:{liquid:0,vapor:0,groundTempC:0},maxAbsDay:{},sumAbs:{liquid:0,vapor:0,groundTempC:0}};}
function pushPair(m,x,y,day){m.n++;for(const k of Object.keys(m.sumAbs)){const e=Math.abs(x[k]-y[k]);if(e>m.maxAbs[k]){m.maxAbs[k]=e;m.maxAbsDay[k]=day;}m.sumAbs[k]+=e;}}
function finishPair(m){return {n:m.n,maxAbs:m.maxAbs,maxAbsDay:m.maxAbsDay,meanAbs:Object.fromEntries(Object.entries(m.sumAbs).map(([k,v])=>[k,v/m.n]))};}
export function run(){
 const w=createWorld(spec),init=w.sample(epoch),forcingHash=createHash('sha256');
 const s=Object.fromEntries(dt.map(d=>[d,SITES.map((g,i)=>openingColumn({...init.sites[i],complexity:0},g,0,init.temp))]));
 const logs=Object.fromEntries(dt.map(d=>[d,s[d].map((x,i)=>freshRecord(x,HYDROLOGY_SITES[SITES[i].id]))]));
 const pairMetrics=Object.fromEntries(dt.slice(0,-1).map(d=>[d,SITES.map(()=>({lived:pair(),stableRef:pair(),longPair:pair()}))]));
 let prev=w.sample(epoch);
 for(let day=0;day<horizon;day++){
  const next=w.sample(epoch+(day+1)*DAY),active=day<refineThrough?dt:dt.slice(0,4);
  const daily=prev.daily,forc=daily.regions.map(r=>[r.localTemp,r.localPressureMbar]);
  forcingHash.update(JSON.stringify([day,forc]));
  // Only forcing from the saved canonical source. The candidate has no influence on global climate; fair comparison.
  for(const d of active){
   for(let j=0;j<SITES.length;j++){
    const geo=SITES[j],p=HYDROLOGY_SITES[geo.id],f={siteId:geo.id,localTempC:forc[j][0],pressureMbar:forc[j][1],liquidus:'bodnar-1993'};
    let a=s[d][j],r;const g=logs[d][j];
    for(let i=0;i<DAY_SEC/d;i++){
      r=stepHydrologyTimed(a,f,d);accumulator(a,r,g,f.localTempC,f.pressureMbar,d,i,day,p);a=r.state;
    }
    s[d][j]=a;
    const t=day+1,wet=r.coverage>=WET,liquid=a.liquid>=PHASE;
    if(liquid){if(g.firstLiquidDay===null)g.firstLiquidDay=t;g.lastLiquidDay=t;}
    if(wet){if(g.firstWetDay===null)g.firstWetDay=t;g.lastWetDay=t;}
    if(a.liquid>g.maxLiquidKgM2){g.maxLiquidKgM2=a.liquid;g.maxLiquidDay=t;}
    g.maxCoverage=Math.max(g.maxCoverage,r.coverage);
    if(checkpoints.has(t)||t===refineThrough)g.checkpoints[t]=summaryRow(a,p);
    if(d===86400){for(const k of keys)close(a[k],next.hydrology.sites[j][k],1e-9,'baseline != frozen daily');}
   }
  }
  for(const d of active.slice(0,-1))for(let j=0;j<3;j++){
    const m=pairMetrics[d][j];
    if(day<historyDays)pushPair(m.lived,s[d][j],s[2700][j],day+1);
    if(day<refineThrough)pushPair(m.stableRef,s[d][j],s[2700][j],day+1);
    if(d>=21600){
      const fine=d/2;pushPair(m.longPair,s[d][j],s[fine][j],day+1);
    }
  }
  prev=next;
 }
 const exactAsof={};
 const time=clock.modelAtUtc(Date.parse(AS_OF)),canonical=w.sample(time);
 for(const d of dt){
  const z=candidateWorld(spec,{experimentalHydrologyStepSeconds:d}).sample(time);
  for(const key of ['pressure','temp','atmosphere','geology','oxygenMbar','age'])if(JSON.stringify(z[key])!==JSON.stringify(canonical[key]))throw Error('candidate changed '+key);
  exactAsof[d]=Object.fromEntries(SITES.map((g,i)=>[g.id,summaryRow(z.hydrology.sites[i],HYDROLOGY_SITES[g.id])]));
 }
 const compact=Object.fromEntries(dt.map(d=>[d,Object.fromEntries(SITES.map((geo,i)=>[geo.id,{...logs[d][i],computedThroughDay:d<10800?refineThrough:horizon}]))]));
 const comparisons=Object.fromEntries(dt.slice(0,-1).map(d=>[d,Object.fromEntries(SITES.map((geo,i)=>{
  const m=pairMetrics[d][i];return [geo.id,{livedVs45min:finishPair(m.lived),first3000Vs45min:finishPair(m.stableRef),...(m.longPair.n?{fullHorizonVsNextFiner:finishPair(m.longPair)}:{})}];
 }))]));
 return {scope:'optional VIII-pinned local numerical experiment; no new forcings/observations/life; initial reserves unchanged',asOfUtc:AS_OF,livedModelEarthDays:lived,livedCoverageCeil:historyDays,lastFinerReferenceDay:refineThrough,
  horizonEarthDays:horizon,stepSeconds:dt,dailyForcingSHA256:forcingHash.digest('hex'),durations:compact,comparisons,atAsOfPartialDay:exactAsof};
}
if(process.argv[1]===fileURLToPath(import.meta.url))process.stdout.write(JSON.stringify(run(),null,2)+'\n');
