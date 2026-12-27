// Sweep actual engine outputs from genesis. No copy of the target phase law.
// Global geological heat (model degrees) is not converted into local boundary MJ.
import assert from 'node:assert/strict';import {local} from './quantities.mjs';import {fractionAt} from './phase-law.mjs';
const names=['air','deep','bound','escaped'],kAdd=(acc,key,x,d)=>{if(Math.abs(x)>Math.abs(acc[key]?.signed??0))acc[key]={age:d,signed:x};};
export function sweep(m,n=36525,reference=null){
 if(!Number.isInteger(n)||n<1||n>36525)throw RangeError('1..36525');
 let a=m.rawAge(0),H0=a.hydrology.sites.map((s,i)=>local(s,m.sites[m.SITES[i].id]).H_MJm2),qSum=[0,0,0],qComp=[0,0,0],
   max={stepHeatMJ:0,totalHeatMJ:0,waterKg:0,dissolvedPartitionKg:0,speciesMbarEquivalent:0,geologicalLedger:0,eutecticViolationK:0,phaseMassFlow:0};
 const gw=a.atmosphere.state,keys=Object.keys(gw.air),gas0=Object.fromEntries(keys.map(k=>[k,names.reduce((t,r)=>t+gw[r][k],0)]));
 const envDelta={},captures={};let eventDiff=null,firstWetDifference=null;
 for(let d=1;d<=n;d++){
  const b=m.rawAge(d);assert(!b.sites.some(x=>x.life||x.settled));assert(Number.isFinite(b.temp)&&b.pressure>=0&&b.oxygenMbar>=0&&b.pressure>=b.oxygenMbar);
  const state=b.atmosphere.state;
  for(const k of keys){let sum=0;for(const r of names){const val=state[r][k];assert(Number.isFinite(val)&&val>=0);sum+=val}
   max.speciesMbarEquivalent=Math.max(max.speciesMbarEquivalent,Math.abs(sum-gas0[k]));}
  assert(b.geology.heat<=a.geology.heat+1e-8&&b.geology.gas<=a.geology.gas+1e-8&&b.geology.heat>=0&&b.geology.gas>=0);
  max.geologicalLedger=Math.max(max.geologicalLedger,Math.abs((a.geology.heat-b.geology.heat)-a.daily.heat),Math.abs((a.geology.gas-b.geology.gas)-a.daily.volatiles));
  for(let i=0;i<3;i++){
   const p=m.sites[m.SITES[i].id],s0=a.hydrology.sites[i],s=b.hydrology.sites[i],x=local(s,p),y=local(s0,p),C=p.heatCapacityMJ,
    q=C*(s.diagnostics.localTempC-s0.groundTempC)*(-Math.expm1(-.0864*p.conductanceWPerK/C)),
    f=s0.flows,dl=f.melt-f.freeze+f.condensation-f.evaporation,dv=f.sublimation-f.deposition+f.evaporation-f.condensation;
   // Compare independently with BOTH ΔH and completed step's ledger; only endpoint k+1 consumes k's integrated step.
   max.stepHeatMJ=Math.max(max.stepHeatMJ,Math.abs(x.H_MJm2-y.H_MJm2-q),Math.abs(q-s0.energy.boundaryHeatMJ));
   max.phaseMassFlow=Math.max(max.phaseMassFlow,Math.abs(s.liquid-s0.liquid-dl),Math.abs(s.vapor-s0.vapor-dv),Math.abs(s.ice-s0.ice+dl+dv));
   const u=q-qComp[i],t=qSum[i]+u;qComp[i]=(t-qSum[i])-u;qSum[i]=t;
   max.totalHeatMJ=Math.max(max.totalHeatMJ,Math.abs(x.H_MJm2-H0[i]-qSum[i]));
   max.waterKg=Math.max(max.waterKg,Math.abs(s.ice+s.liquid+s.vapor-p.iceKgM2));
   const saturation=m.spec.chapters[0].engine==='climate-v7'?fractionAt(21.2):.233;
   max.dissolvedPartitionKg=Math.max(max.dissolvedPartitionKg,Math.abs(x.saltKgM2.dissolved-Math.min(p.saltKgM2,s.liquid*saturation/(1-saturation))));
   if(s.liquid>1e-9&&s.ice>1e-9&&s.diagnostics.localPressureMbar>6.11657)max.eutecticViolationK=Math.max(max.eutecticViolationK,Math.abs(s.groundTempC-s.diagnostics.meltPointC));
  }
  if(reference){
   const ref=reference.rawAge(d);
   for(const [k,v] of Object.entries({T_C:b.temp-ref.temp,P_mbar:b.pressure-ref.pressure,pO2_mbar:b.oxygenMbar-ref.oxygenMbar,
     oxygenBound_mbarEq:state.bound.o2-ref.atmosphere.state.bound.o2,geologicalHeat:b.geology.heat-ref.geology.heat})){
    if(!envDelta[k])envDelta[k]={age:0,signed:0};kAdd(envDelta,k,v,d);}
   const wetDifference=b.hydrology.sites.some((s,i)=>Math.abs(s.coverage-ref.hydrology.sites[i].coverage)>1e-9);
   if(wetDifference&&firstWetDifference===null)firstWetDifference=d;
   if(eventDiff===null&&Math.abs(b.oxygenMbar-ref.oxygenMbar)>1e-13)eventDiff=d;
  }
  if([65,68,70,75,n].includes(d))captures[d]={T_C:b.temp,P_mbar:b.pressure,pO2_mbar:b.oxygenMbar,geologicalHeat:b.geology.heat,geologicalGas:b.geology.gas,
   water:b.hydrology.sites.map(s=>[s.liquid,s.diagnostics.exposedLiquidKgM2])};
  a=b;
 }
 for(const [key,value] of Object.entries(max))assert(value<1e-7,key+' '+value);
 return {testedSteps:n,daysBasis:'Earth model days, not sols',maxResiduals:max,captures,envDelta,firstWetDifferenceAge:firstWetDifference,firstPartialO2DifferenceAge:eventDiff};
}
