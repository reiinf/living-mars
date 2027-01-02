#!/usr/bin/env node
// Q331: conditional dimensional attribution of the existing IX trajectory.
// Dry atmosphere only, not a real energy balance; no adjustment of canonical code.
import fs from 'node:fs'; import path from 'node:path'; import {pathToFileURL,fileURLToPath} from 'node:url';
import {createHash} from 'node:crypto'; import assert from 'node:assert/strict';
const base=path.resolve(process.argv[2]||process.cwd()),here=path.dirname(fileURLToPath(import.meta.url));
const sha=b=>createHash('sha256').update(b).digest('hex'),read=p=>fs.readFileSync(path.join(base,p)),load=p=>JSON.parse(read(p));
assert.equal(sha(fs.readFileSync(path.join(here,'PROTOCOL.md'))),'b40674f2c589533bfaee3d57faff4a079e3cf3b2b9ad63e0683e7c44f60c94d7');
const srcb=fs.readFileSync(path.join(here,'sources/SOURCES.json'));assert.equal(sha(srcb),'50ee9603a703c4c67452e6b11151f8d1155812531909ff53dbb193d74f9a3202');
const source=JSON.parse(srcb),prior=load('docs/research/Q-330/results.json');
const index=load('data/checkpoints/index.json'),pins={};
for(const [p,h] of [...index.engineFiles,['data/world.json',index.worldSha256],['data/observation-clock.json',index.clockSha256]]) {
  assert.equal(sha(read(p)),h);assert.equal(prior.inputPins[p],h);pins[p]=h;
}
const {createWorld,DAY,SITES}=await import(pathToFileURL(path.join(base,'src/world.js')));
const {createObservationClock}=await import(pathToFileURL(path.join(base,'src/observation-clock.js')));
const {ATMOSPHERE_SPECIES}=await import(pathToFileURL(path.join(base,'src/atmosphere.js')));
const {HYDROLOGY_SITES}=await import(pathToFileURL(path.join(base,'src/hydrology.js')));
const spec=load('data/world.json'),clock=load('data/observation-clock.json'),w=createWorld(spec),time=createObservationClock(w.epoch,clock);
assert.equal(spec.chapters[0].engine,'climate-v9');assert.equal(spec.chapters.length,1);
const UTC='2027-01-02T12:20:00.000Z',modelMs=time.modelAtUtc(Date.parse(UTC)),current=w.sample(modelMs),openingAge=Math.floor(current.age);
assert.equal(openingAge,233);
const R=8.31446261815324,G=3.71,dt=86400,keys=['co2','n2','ar','o2','co'],labels={co2:'CO2',n2:'N2',ar:'Ar',o2:'O2',co:'CO'};
const rows=source.gas_thermochemistry.entries,knot={},M={},ri={};
const sum=a=>a.reduce((x,y)=>x+y,0);function near(a,b,t,label){assert(Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=t,`${label}: ${a} vs ${b}`);}
for(const k of keys){
 const t=rows[labels[k]];M[k]=ATMOSPHERE_SPECIES[k].molarMass*1e-3;assert.equal(t.molar_mass_g_mol,ATMOSPHERE_SPECIES[k].molarMass);
 ri[k]=R/M[k];knot[k]=[[200,t.cp_200],...(Object.hasOwn(t,'cp_250')?[[250,t.cp_250]]:[]),[298.15,t.cp_29815],[300,t.cp_300]].map(([T,cp])=>[T,cp/M[k]]);
 assert(knot[k].every(([T,c])=>Number.isFinite(c)&&c>ri[k]));
}
function cp(k,T){
 assert(T>=200&&T<=300,'NIST table domain refusal');
 const a=knot[k];let j=a.findIndex(([t])=>t>=T);if(j===0)return a[0][1];
 const [[t0,c0],[t1,c1]]=a.slice(j-1,j+1);return c0+(c1-c0)*(T-t0)/(t1-t0);
}
function hIntegral(k,a,b){
 if(b<a)return -hIntegral(k,b,a);
 assert(a>=200&&b<=300,'NIST table domain refusal');if(a===b)return 0;
 const sub=[a,...knot[k].map(p=>p[0]).filter(t=>t>a&&t<b),b];
 return sum(sub.slice(1).map((t,j)=>(t-sub[j])*(cp(k,t)+cp(k,sub[j]))/2));
}
const JANAFcheck=keys.map(k=>{
 const rr=rows[labels[k]],out=[];
 for(const T of knot[k].map(r=>r[0])) {
  const tv=rr.delta_h_J_mol_vs_29815[String(T)];
  if(tv!==undefined)out.push({T,tabulated_J_mol:tv,integralLinearCp_J_mol:hIntegral(k,298.15,T)*M[k],difference_J_mol:hIntegral(k,298.15,T)*M[k]-tv});
 }
 return {species:k,cpMassKnots:knot[k],R_specific_J_kg_K:ri[k],enthalpyCheck:out};
});
function mass(frame){
 const a=frame.gasState.air;assert.equal(a.other,0,'Unknown heat capacity for nonzero other (fail closed)');
 const m=Object.fromEntries(keys.map(k=>[k,a[k]*100/G]));near(sum(Object.values(m)),frame.pressure*100/G,1e-8,'pressure weight mass');
 return m;
}
function getS(n){const f=w.checkpoint(n).frame,T=f.temp+273.15,m=mass(f);
 assert(T>=200&&T<=300,'temperature outside predeclared source range');return{f,T,m};}
function atcap(s){return sum(keys.map(k=>s.m[k]*cp(k,s.T)));}
function gasGauge(m,T,ref){return sum(keys.map(k=>m[k]*hIntegral(k,ref,T)));}
function dot(m,v){return sum(keys.map(k=>m[k]*v[k]));}
function massR(s){return dot(s.m,ri);}
const frames=Array.from({length:235},(_,i)=>getS(i));
const phaseInputs=Array.from({length:234},(_,i)=>w.sample(w.epoch+i*DAY));
const initial=frames[0],last=frames[233],kScale0=atcap(initial)/dt;
const cmp={...prior.actualIX};near(current.age,cmp.modelAge,1e-12,'Q330 pinned age');near(current.temp,cmp.temperatureC,1e-12,'Q330 pinned global T');near(current.pressure,cmp.pressureMbar,1e-12,'Q330 pinned pressure');
near(current.atmosphere.diagnostics.species.co2.partialMbar,cmp.CO2PartialMbar,1e-12,'Q330 pinned CO2 partial');
let maxMassResidual=0,maxSpeciesLedgerEq=0,maxTermResidual=0,maxGaugeResidual=0,maxHeatResidual=0,maxGaugeChangeResidual=0;
function step(a,b,s){
 const n=a.f.day;assert.equal(b.f.day,n+1);
 const tt=b.T-a.T,d=Object.fromEntries(keys.map(k=>[k,b.m[k]-a.m[k]]));
 const temps={heatSupply:s.daily.heat,greenhouse:s.daily.greenhouse,cooling:s.daily.cooling,net:s.daily.temperature};
 near(temps.net,tt,1e-12,'temperature stored endpoints');near(temps.heatSupply+temps.greenhouse+temps.cooling,temps.net,1e-12,'temperature source terms');
 const th=sum(keys.map(k=>b.m[k]*hIntegral(k,a.T,b.T)));
 const cpSec=tt===0?atcap(b):th/tt,cvSec=cpSec-massR(b);assert(cvSec>0);
 const result={openingAge:n,closingAge:n+1,sourceOpeningTempK:a.T,sourceClosingTempK:b.T,openingPressureMbar:a.f.pressure,closingPressureMbar:b.f.pressure,
  openingHeatDegreeEq:a.f.geology.heat,closingHeatDegreeEq:b.f.geology.heat,wholeStepTemperatureTerms_K:temps,
  openingSpeciesMass_kg_m2:a.m,closingSpeciesMass_kg_m2:b.m,totalOpeningMass_kg_m2:sum(Object.values(a.m)),totalClosingMass_kg_m2:sum(Object.values(b.m)),
  perSpeciesAirMassChange_kg_m2:d,netMassChange_kg_m2:sum(Object.values(d)),
  fixedPostGasMassSecantCp_area_J_m2_K:cpSec,fixedPostGasMassSecantCv_area_J_m2_K:cvSec,
  preStepCp_area_J_m2_K:atcap(a),preStepCpPowerScale_W_m2_per_K_daily:atcap(a)/dt,
  fixedPostGasCpPowerScale_W_m2_per_K_daily:cpSec/dt,preStepCpRatioVsGenesis:atcap(a)/atcap(initial)};
 let caps=[0,0];for(const k of keys){caps[0]+=b.m[k]*Math.min(...knot[k].map(z=>z[1]));caps[1]+=b.m[k]*Math.max(...knot[k].map(z=>z[1]));}
 assert(cpSec>=caps[0]-1e-6&&cpSec<=caps[1]+1e-6);result.fixedPostMassTableEndpointCpRange_J_m2_K=caps;
 const terms={};for(const [q,v] of Object.entries(temps))terms[q]={cp_J_m2:cpSec*v,cp_W_m2:cpSec*v/dt,cv_J_m2:cvSec*v,cv_W_m2:cvSec*v/dt,cpScaleEndpointRange_W_m2:[Math.min(v*caps[0],v*caps[1])/dt,Math.max(v*caps[0],v*caps[1])/dt]};
 const termsError=Math.abs(terms.heatSupply.cp_J_m2+terms.greenhouse.cp_J_m2+terms.cooling.cp_J_m2-th);maxTermResidual=Math.max(maxTermResidual,termsError);near(terms.net.cp_J_m2,th,1e-5,'fixed mass thermal secant');
 result.fixedMassProjection=terms;
 // Gauge shift on an open storage decomposition; NOT enthalpy of actual inflow.
 const gauge=[];
 for(const ref of [200,250]){
   const H0=gasGauge(a.m,a.T,ref),H1=gasGauge(b.m,b.T,ref),massTerm=sum(keys.map(k=>d[k]*hIntegral(k,ref,a.T)));
   const er=Math.abs(H1-H0-th-massTerm);near(er,0,1e-5,'open-storage decomposition');maxGaugeResidual=Math.max(maxGaugeResidual,er);
   gauge.push({reference_K:ref,openingStorage_J_m2:H0,closingStorage_J_m2:H1,deltaConditionalStorage_J_m2:H1-H0,fixedPostGasThermalTerm_J_m2:th,massChangeAtOpeningTTerm_J_m2:massTerm,massTerm_DailyEquivalentW_m2:massTerm/dt,decompositionResidual_J_m2:er});
 }
 const predictedShift=-sum(keys.map(k=>d[k]*hIntegral(k,200,250)));
 const shiftError=Math.abs(gauge[1].massChangeAtOpeningTTerm_J_m2-gauge[0].massChangeAtOpeningTTerm_J_m2-predictedShift);
 near(shiftError,0,1e-6,'reference-shift identity');maxGaugeChangeResidual=Math.max(maxGaugeChangeResidual,shiftError);
 result.conditionalGauge=gauge;result.changeOfMassTermForReferenceShift_J_m2=predictedShift;
 const fa=a.f.gasState,fb=b.f.gasState;
 const movements=s.atmosphere.flows;let stepResidual=0;
 for(const k of [...keys,'other']){
   const airDelta=fb.air[k]-fa.air[k],fromFlows=movements.degassed[k]-movements.bound[k]-movements.escaped[k];
   stepResidual=Math.max(stepResidual,Math.abs(airDelta-fromFlows));
   const bank=(r)=>r.air[k]+r.deep[k]+r.escaped[k]+r.bound[k];
   maxSpeciesLedgerEq=Math.max(maxSpeciesLedgerEq,Math.abs(bank(fb)-bank(fa)));
 }
 result.canonicalAirWeightFluxResidual_mbarEq=stepResidual;
 near(stepResidual,0,1e-9,'air weight reservoirs');maxMassResidual=Math.max(maxMassResidual,stepResidual);
 const moved=Object.fromEntries(['degassed','bound','escaped'].map(r=>[r,sum(Object.values(movements[r]))*100/G]));
 result.canonicalGasMovement_kg_m2=moved;
 near(sum(Object.values(d)),moved.degassed-moved.bound-moved.escaped,1e-7,'gas mass balance');
 const hErr=Math.abs(a.f.geology.heat-b.f.geology.heat-temps.heatSupply);near(hErr,0,1e-9,'dimensionless heat stock deduction');maxHeatResidual=Math.max(maxHeatResidual,hErr);
 return result;
}
const all=phaseInputs.map((r,j)=>step(frames[j],frames[j+1],r));assert(maxSpeciesLedgerEq<1e-9);
const anchors=[0,32,100,150,178,224,233].map(n=>all[n]),completed=all.slice(0,233),used=sum(completed.map(r=>r.wholeStepTemperatureTerms_K.heatSupply)),remaining=last.f.geology.heat,start=initial.f.geology.heat;
near(start-remaining,used,1e-9,'completed heatDegreeEq total');
const perStepConditionalHeat=sum(completed.map(r=>r.fixedMassProjection.heatSupply.cp_J_m2)),
 preMassProjection=used*atcap(initial),endMassProjection=used*atcap(last);
const currentState={utc:UTC,modelAge:current.age,sourceTemperatureK:current.temp+273.15,sourcePressureMbar:current.pressure,remainingHeatDegreeEq:current.geology.heat,derivedDryMass_kg_m2:current.pressure*100/G};
near(currentState.remainingHeatDegreeEq,last.f.geology.heat-(current.age-233)*all[233].wholeStepTemperatureTerms_K.heatSupply,1e-9,'selected fractional heat stock');
const heatStockProjection={dimensionInCode:'K-equivalent bookkeeping, NOT temperature of material, not joules',
 initialHeatDegreeEq:start,completedAge:233,spentCompleteHeatDegreeEq:used,remainingAtAge233:remaining,selectedMomentRemainingHeatDegreeEq:currentState.remainingHeatDegreeEq,
 conditionalSumOfVaryingEndMassAtmosphereOnly_J_m2:perStepConditionalHeat,conditionalSameUsedKTimesGenesisAtmosphereCp_J_m2:preMassProjection,conditionalSameUsedKTimesAge233AtmosphereCp_J_m2:endMassProjection,
 conditionalRatioFinalCapacityToInitial:atcap(last)/atcap(initial),ratioVaryingProxyToGenesisConstant:perStepConditionalHeat/preMassProjection,ratioFinalConstantProxyToVarying:endMassProjection/perStepConditionalHeat,notPhysicalReservoirBounds:true};
const localClosure=phaseInputs[233].hydrology.sites.map((v,j)=>{
 const s0=last.f.sites[j].column,s1=frames[234].f.sites[j].column,p=HYDROLOGY_SITES[SITES[j].id],e=v.energy;
 const sens=p.heatCapacityMJ*(s1.groundTempC-s0.groundTempC),latent=.334*(s1.liquid-s0.liquid)+2.834*(s1.vapor-s0.vapor);
 near(e.sensibleHeatMJ,sens,1e-9,'local sensible per conditional m²');near(e.latentHeatMJ,latent,1e-9,'local latent');near(e.boundaryHeatMJ,e.sensibleHeatMJ+e.latentHeatMJ,1e-9,'local energy closure');
 return {site:SITES[j].id,scope:'one scenario 1 m² column full day 233→234; no area mapping or atmospheric debit',scenarioHeatCapacity_MJ_m2_K:p.heatCapacityMJ,scenarioConductance_W_m2_K:p.conductanceWPerK,reportedWholeStepBoundary_MJ_m2:e.boundaryHeatMJ,reportedWholeStepSensible_MJ_m2:e.sensibleHeatMJ,reportedWholeStepLatent_MJ_m2:e.latentHeatMJ,
        equivalentBoundaryMeanW_m2:e.boundaryHeatMJ*1e6/dt,closureResidualMJ_m2:e.boundaryHeatMJ-sens-latent};
});
console.log(JSON.stringify({protocolSha256:sha(fs.readFileSync(path.join(here,'PROTOCOL.md'))),sourceCommit:'0e909b19bc73cefc08643bd7a13baac7bd5144ca',inputPins:{...pins,thermalSourcesJson:sha(srcb)},publicAnchorFromQ330:{edition:prior.publicationProof.edition,sourceCommit:prior.publicationProof.sourceCommit,generatedUtc:UTC,modelAge:current.age,matchedFields:4,scope:'Retained Q330 proved these released bytes; this computation replays canonical model, not fetching/revalidating release again.'},
  sourceCp:JANAFcheck,selectedMoment:currentState,historicalWholeStepProjections:anchors,reservoirProjection:heatStockProjection,dimensionedLocalWaterClosure:localClosure,
  controls:{completedDays:completed.length,airStepWeightResidualMax_mbarEq:maxMassResidual,allReservoirSpeciesMassResidualMax_mbarEq:maxSpeciesLedgerEq,fixedMassTemperatureTermSumMaxResidual_J_m2:maxTermResidual,referenceDependentStockIdentityMaxResidual_J_m2:maxGaugeResidual,gaugeShiftIdentityMaxResidual_J_m2:maxGaugeChangeResidual,heatDegreeEqDeductionResidualMax:maxHeatResidual},
  decision:'Cannot identify a physical underground source or radiative loss from K accounting. Evaluate a finite donor-energy/contact and conservative shared atmosphere/ground/phase ledger with actual physical source geometry/data; no heat coefficient adjustment or new physical scenario.'},null,2));
