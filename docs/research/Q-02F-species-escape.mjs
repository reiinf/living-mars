// Q-02F controlled counterfactual and reproducible table, not a live-engine import.
import {fileURLToPath} from 'node:url';
import {resolve} from 'node:path';
import {v6Escape,ESCAPE_KG_PER_MBAR as KG,ESCAPE_GAS_MASS_U as M,
  ESCAPE_REFERENCE_PARAMETERS as REF} from '../../src/species-escape.js';
const toQ=86400/KG, u=REF.atomicMassUnitKg;
const keys=Object.keys(M), gasMap=f=>Object.fromEntries(keys.map(k=>[k,f(k)]));
const sum=o=>Object.values(o).reduce((a,b)=>a+b,0);
const O=M.o2/2, C=M.co2-2*O;
export const openFixture=Object.freeze({co2:135.79884636034404,n2:8.695235041344779,
  ar:2.6534046304305834,o2:3.876470812378431e-13,co:.2892025124918935,other:0});
export function elements(g){
  return {c:g.co2*C/M.co2+g.co*C/M.co,o:g.co2*(2*O/M.co2)+g.co*(O/M.co)+g.o2,
    n:g.n2,ar:g.ar,other:g.other};
}
/** Two hypothetical net reactions. Not an attribution of all modern hot O/C
 * to CO2, a measured product yield, or a full photochemical model. */
export function augmentedComparison(air,{rateMultiplier=1,windFluxWm2=REF.windFluxWm2,
    euvFluxWm2=REF.euvFluxWm2}={}){
  const direct=v6Escape(air,{rateMultiplier,windFluxWm2,euvFluxWm2});
  const cRate=4.68e23*u*C*rateMultiplier, oRate=4.3e25*u*O*rateMultiplier;
  const e=direct.diagnostics.energy.euv,extraBudget=Math.max(0,e.capKgS-e.actualKgS);
  // Observationally anchored direct channels first, then share remaining power/CO2.
  const ep=cRate+oRate>0?Math.min(1,extraBudget/(cRate+oRate)):1;
  const wantC=cRate*ep*toQ*(M.co2/C), wantO=oRate*ep*toQ*(M.co2/O);
  const desired=wantC+wantO,available=air.co2-direct.removed.co2;
  const take=Math.min(available,desired),qC=desired?take*wantC/desired:0,qO=take-qC;
  const toSpaceC=qC*(C/M.co2),toSpaceO=qO*(O/M.co2);
  const retained=gasMap(k=>k==='o2'?qC*(M.o2/M.co2):k==='co'?qO*(M.co/M.co2):0);
  const parentDebits={...direct.removed,co2:direct.removed.co2+take};
  const escapedElements=elements(direct.removed);
  escapedElements.c+=toSpaceC;escapedElements.o+=toSpaceO;
  const after=gasMap(k=>k==='co2'?Math.max(0,available-take):air[k]-direct.removed[k]+retained[k]);
  return {after,direct,retained,parentDebits,escapedElements,hotCKgS:toSpaceC/toQ,hotOKgS:toSpaceO/toQ,
    actualKgS:sum(escapedElements)/toQ,actualMbarEqPerDay:sum(escapedElements)};
}
export function tables(){
  const o=augmentedComparison(openFixture),base=o.direct.diagnostics;
  const cases={};
  for(const s of [.1,1,10,100,1000]){
    const v=augmentedComparison(openFixture,{rateMultiplier:s});
    cases[s]={resolvedKgS:v.direct.diagnostics.actualKgS,augmentedKgS:v.actualKgS,
      resolvedLossIn100MarsYearsMbar:v.direct.diagnostics.actualMbarEqPerDay*687*100,
      augmentedLossIn100MarsYearsMbar:v.actualMbarEqPerDay*687*100};
  }
  const pressure=sum(openFixture),years={};
  for(const t of [1,10,100,1000]){const n=687*t;years[t]={
    v5RemainingMbar:pressure*(1-.00045)**n,
    resolvedEscapedMbar:base.actualMbarEqPerDay*n,augmentedEscapedMbar:o.actualMbarEqPerDay*n};}
  const v5PotentialCheck=[6.36,pressure,170].map(P=>{
    const v5KgS=.00045*P/toQ;
    return {startPressureMbar:P,v5KgS,v5RequiredW:v5KgS*REF.energyPerEscapingKgJ};
  });
  const controlColumns={};
  for(const P of [.1,6.36,50,147.44,170,1000]){
    const q=gasMap(k=>openFixture[k]*P/pressure);controlColumns[P]=v6Escape(q).diagnostics.actualKgS;
  }
  return {kgPerGlobalMbar:KG,pressure,actualKgS:base.actualKgS,actualMbarEqPerDay:base.actualMbarEqPerDay,
    byChannelKgS:base.channelKgS,byGasMbarEq:o.direct.removed,energy:base.energy,extraOC:{
      cKgS:o.hotCKgS,oKgS:o.hotOKgS,totalIncludingResolvedKgS:o.actualKgS,
      fractionOfThatExampleExcluded:(o.hotCKgS+o.hotOKgS)/o.actualKgS,
      retainedCoMbarEq:o.retained.co,retainedO2MbarEq:o.retained.o2},
    additionalKnownSputteredAtomsKgS:{o:4e23*u*O,c:1.3e23*u*C},
    marsBolometricInterceptedW:Math.PI*REF.radiusM**2*586.2,v5PotentialCheck,
    jeansLambdaAt200K:Object.fromEntries(Object.entries({H:1.008,He:4.003,O,CO2:M.co2,N2:M.n2,Ar:M.ar,O2:M.o2,CO:M.co})
      .map(([name,m])=>[name,REF.energyPerEscapingKgJ*u*m/(1.380649e-23*200)])),controlColumns,cases,sourceOffYears:years};
}
if(process.argv[1]&&resolve(process.argv[1])===fileURLToPath(import.meta.url))console.log(JSON.stringify(tables(),null,2));
