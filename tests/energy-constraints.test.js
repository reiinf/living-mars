import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createWorld,DAY} from '../src/world.js';
import {stepHydrology,initialHydrology} from '../src/hydrology.js';
import {MARS_AREA_M2,STEFAN_BOLTZMANN} from '../src/energy.js';
import {energyConstraintsDiagnostic,imposedSurfaceStep,thermalPenetration,declaredSensibleSource,
  uniformRadiationContext,auditWaterHeat} from '../src/energy-constraints.js';
const close=(a,b,tol=1e-8)=>assert(Math.abs(a-b)<=tol,`${a} vs ${b}; tolerance=${tol}`);
const read=file=>JSON.parse(readFileSync(new URL(file,import.meta.url)));
const freezeDeep=obj=>{Object.freeze(obj);for(const v of Object.values(obj))if(v&&typeof v==='object'&&!Object.isFrozen(v))freezeDeep(v);return obj;};
const source=Object.freeze({bulkVolumeM3:1.1e7,bulkDensityKgM3:1000,specificHeatJkgK:630,temperatureDropK:200,
 deliveredFraction:1,footprintM2:221e6,releaseSeconds:86400});
const radiative=Object.freeze({uniformSurfaceK:273.15,absorptivityRange:{min:0,max:1},irradiationWm2:586.2,bondAlbedoRange:{min:.23,max:.26}});

test('maintained temperature step: analytic heat uptake, finite integral at t=0, signs and sqrt-time scaling',()=>{
 const g=180,d=1,t=86400;
 const x=imposedSurfaceStep({thermalInertia:g,deltaK:d,seconds:t});
 close(x.effectiveStepCapacityJm2K,2*g*Math.sqrt(t/Math.PI));close(x.conductedJm2,x.effectiveStepCapacityJm2K);
 close(x.meanConductiveWm2*t,x.conductedJm2);
 const longer=imposedSurfaceStep({thermalInertia:g,deltaK:d,seconds:4*t});
 close(longer.conductedJm2,2*x.conductedJm2);close(longer.meanConductiveWm2,x.meanConductiveWm2/2);
 close(imposedSurfaceStep({thermalInertia:g,deltaK:-d,seconds:t}).conductedJm2,-x.conductedJm2);
 assert.equal(imposedSurfaceStep({thermalInertia:g,deltaK:d,seconds:0}).conductedJm2,0);
 assert.equal(imposedSurfaceStep({thermalInertia:g,deltaK:d,seconds:0}).meanConductiveWm2,null);
 assert.equal(imposedSurfaceStep({thermalInertia:g,deltaK:0,seconds:t}).conductedJm2,0);
});
test('diurnal thermal penetration has separate harmonic definition and timescale; not bulk deep-rock thickness',()=>{
 const v={conductivityWmK:.039,volumetricCapacityJm3K:1100*630,periodSeconds:88775};
 const p=thermalPenetration(v);
 close(p.thermalDiffusivityM2s,v.conductivityWmK/v.volumetricCapacityJm3K);
 close(p.eFoldingDepthM,Math.sqrt(p.thermalDiffusivityM2s*v.periodSeconds/Math.PI));
 close(p.layerCapacityJm2K,p.eFoldingDepthM*v.volumetricCapacityJm3K);
 close(p.thermalInertia,Math.sqrt(v.conductivityWmK*v.volumetricCapacityJm3K));
 close(thermalPenetration({...v,periodSeconds:4*v.periodSeconds}).eFoldingDepthM,2*p.eFoldingDepthM);
 // For the same period steps and harmonic layers are not the same notion of thermal storage.
 close(imposedSurfaceStep({thermalInertia:p.thermalInertia,deltaK:1,seconds:v.periodSeconds}).effectiveStepCapacityJm2K,2*p.layerCapacityJm2K);
});
test('material volume does not set delivery or footprint; source closes in J, W/m² and seconds',()=>{
 const result=declaredSensibleSource(source);
 close(result.massKg,1.1e10);close(result.sensibleHeatJ,1.386e15,1);
 for(const fraction of [0,.001,.1,.5,1]){
  const r=declaredSensibleSource({...source,deliveredFraction:fraction});
  close(r.deliveredJ+r.notDeliveredJ,r.sensibleHeatJ,1);
  close(r.meanFootprintJm2*source.footprintM2,r.deliveredJ,1);
  close(r.meanSphereJm2*MARS_AREA_M2,r.deliveredJ,1);
  close(r.meanFootprintWm2*source.releaseSeconds,r.meanFootprintJm2);
  close(r.meanSphereWm2,r.meanFootprintWm2*r.footprintFraction,1e-10);
  close(r.deliveredJ,result.sensibleHeatJ*fraction,1);
 }
 const half=declaredSensibleSource({...source,footprintM2:source.footprintM2/2,releaseSeconds:2*source.releaseSeconds});
 close(half.meanFootprintWm2,result.meanFootprintWm2);close(half.meanSphereWm2,result.meanSphereWm2/2);
 assert.equal(declaredSensibleSource({...source,bulkVolumeM3:0}).deliveredJ,0);
 assert.equal(declaredSensibleSource({...source,temperatureDropK:0}).deliveredJ,0);
});
test('uniform temperature radiative comparator never substitutes a historical observed budget',()=>{
 const q=uniformRadiationContext(radiative);
 close(q.blackSurfaceWm2,STEFAN_BOLTZMANN*273.15**4);
 close(q.outgoingWm2.max,q.blackSurfaceWm2);close(q.outgoingWm2.min,q.blackSurfaceWm2/2);
 close(q.historicalOlrWm2.min,109.3);close(q.historicalOlrWm2.max,114.1);
 close(q.relativeToHistoricalOlrWm2.min,q.outgoingWm2.min-114.1);
 close(q.relativeToHistoricalOlrWm2.max,q.outgoingWm2.max-109.3);
 close(q.conditionalNetToaWm2.min,q.absorbedRangeWm2.min-q.outgoingWm2.max);
 close(q.conditionalNetToaWm2.max,q.absorbedRangeWm2.max-q.outgoingWm2.min);
 assert(q.conditionalNetToaWm2.max<0,'under this uniform/grey idealization, not a local melt prohibition');
 assert.equal(q.actualWorldOlrWm2,null);assert.equal(q.actualWorldNetToaWm2,null);
 const zero=uniformRadiationContext({...radiative,uniformSurfaceK:0,irradiationWm2:0});
 assert.equal(zero.conditionalNetToaWm2.max,0);assert.equal(zero.relativeToHistoricalOlrWm2.max,-109.3);
});
test('audit all six latent pathways, independently from net lumped heat and source attribution',()=>{
 const f={melt:1,freeze:.25,evaporation:.25,condensation:.125,sublimation:.5,deposition:.25};
 const absorbed=334000+2500000*.25+2834000*.5;
 const released=334000*.25+2500000*.125+2834000*.25;
 const latent=absorbed-released,sensible=80000;
 const c={energy:{boundaryHeatMJ:(latent+sensible)/1e6,sensibleHeatMJ:sensible/1e6,latentHeatMJ:latent/1e6},flows:f};
 const a=auditWaterHeat(freezeDeep(c),'hellas');
 close(a.phaseAbsorbedJm2,absorbed);close(a.phaseReleasedJm2,released);
 close(a.latentNetJm2,latent);close(a.heatJm2.deposition,-708500);
 close(a.closureJm2,0);close(a.latentClosureJm2,0);assert.equal(a.sourceAttributionToGeologyJm2,null);
 const corrupt=auditWaterHeat({...c,energy:{...c.energy,latentHeatMJ:0}},'hellas');
 close(corrupt.latentClosureJm2,-latent,1e-8);
 const wrong=auditWaterHeat({...c,flows:{...f,freeze:0}},'hellas');
 assert(wrong.closureJm2<0&&wrong.latentClosureJm2<0,'report lies detected, not forced closed');
});
test('real archived local hydrology accounting: before/after I-V activation, fractional frame; no future stocks or energy feedback',()=>{
 const w=createWorld(read('./pre-energy-world.json'));
 for(const day of [0,.5,1-1/DAY]) assert.equal(energyConstraintsDiagnostic(w.sample(w.epoch+DAY*day)).hydrology,null);
 let melting=false,freezing=false,sublimation=false;
 for(const day of [1,1.25,1.9,8,33,43,43.25,43.99,60,95,160,230,365,1000,1500]){
  const t=w.epoch+DAY*day,s=w.sample(t),before=structuredClone(s),q=energyConstraintsDiagnostic(freezeDeep(s));
  assert.equal(q.scope,'read-only-constraints');assert.equal(q.hydrology.seconds,86400);
  assert(q.analogue.analogueShareOfStep1K.max<.02);assert(q.analogue.analogueShareOfStep1K.min>0);
  assert.equal(q.analogue.actualReservoirJ,null);assert.equal(q.regolith.actualWorldHeatCapacityJm2K,null);
  assert.equal(q.hydrology.globalCouplingJ,null);assert.equal(q.hydrology.co2PhaseHeatJm2,null);
  q.hydrology.sites.forEach((v,i)=>{
   const h=s.hydrology.sites[i];
   close(v.boundaryJm2,h.energy.boundaryHeatMJ*1e6);close(v.latentNetJm2,h.energy.latentHeatMJ*1e6,2e-6);
   close(v.closureJm2,0,1e-6);close(v.latentClosureJm2,0,2e-6);
   assert(v.phaseAbsorbedJm2>=0&&v.phaseReleasedJm2>=0);
   melting||=h.flows.melt>0; freezing||=h.flows.freeze>0; sublimation||=h.flows.sublimation>0;
  });
  assert.deepEqual(s,before);assert.deepEqual(w.sample(t),before);
  // Whole-day reports are identical at arbitrary fractions; these are not instant observations.
  assert.deepEqual(q.hydrology,energyConstraintsDiagnostic(w.sample(w.epoch+Math.floor(day)*DAY)).hydrology);
 }
 assert(sublimation && melting, 'actual model covered both ice loss paths');
});
test('independent phase report for zero flux, freezing, sublimation and evaporation scenarios',()=>{
 const initial=initialHydrology('hellas',undefined,-10);
 const cases=[
  [initial,{siteId:'hellas',localTempC:-10,pressureMbar:6}],
  [{ice:0,liquid:1,vapor:0,groundTempC:-20},{siteId:'hellas',localTempC:-70,pressureMbar:10}],
  [{ice:0,liquid:1,vapor:0,groundTempC:15},{siteId:'hellas',localTempC:30,pressureMbar:7}],
  [{ice:0,liquid:0,vapor:1,groundTempC:-20},{siteId:'hellas',localTempC:-40,pressureMbar:12}],
  [{ice:0,liquid:0,vapor:0,groundTempC:-20},{siteId:'hellas',localTempC:-20,pressureMbar:6}]
 ];
 let release=false,absorb=false;
 for(const [old,p] of cases){
  const step=stepHydrology(old,p),a=auditWaterHeat({energy:step.diagnostics,flows:step.flows},p.siteId);
  close(a.closureJm2,0,2e-6);close(a.latentClosureJm2,0,2e-6);release||=a.phaseReleasedJm2>0;absorb||=a.phaseAbsorbedJm2>0;
 }
 assert(release&&absorb);
});
test('invalid input and out-of-domain intervals cannot become physical-looking estimates',()=>{
 assert.throws(()=>imposedSurfaceStep({thermalInertia:0,deltaK:1,seconds:10}));
 assert.throws(()=>thermalPenetration({conductivityWmK:.04,volumetricCapacityJm3K:0,periodSeconds:10}));
 assert.throws(()=>declaredSensibleSource({...source,deliveredFraction:null}));
 assert.throws(()=>declaredSensibleSource({...source,deliveredFraction:1.1}));
 assert.throws(()=>declaredSensibleSource({...source,footprintM2:0}));
 assert.throws(()=>declaredSensibleSource({...source,footprintM2:MARS_AREA_M2*2}));
 assert.throws(()=>declaredSensibleSource({...source,releaseSeconds:0}));
 assert.throws(()=>uniformRadiationContext({...radiative,absorptivityRange:{min:1,max:0}}));
 assert.throws(()=>uniformRadiationContext({...radiative,bondAlbedoRange:{min:-.1,max:.5}}));
 assert.throws(()=>auditWaterHeat({energy:{},flows:{}},'valles'));
 assert.throws(()=>energyConstraintsDiagnostic({daily:{},day:1,hydrology:{sites:[]}}));
});
