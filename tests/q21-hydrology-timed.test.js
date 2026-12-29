import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {initialHydrology,stepHydrology,stepHydrologyTimed,vaporExchangeFractionForSeconds,HYDROLOGY_SITES} from '../src/hydrology.js';
import {createWorld,SITES,DAY} from '../src/world.js';
import {createWorld as frozenWorld} from '../docs/research/frozen-v8/src/world.js';
import {localWaterStep,observeWater,validateHydrologyStepSeconds} from '../src/hydroclimate.js';
const spec=JSON.parse(fs.readFileSync(new URL('../docs/research/frozen-v8/data/world.json',import.meta.url)));
const dt=[86400,43200,21600,10800],mass=s=>s.ice+s.liquid+s.vapor;
const close=(a,b,tol=2e-10)=>assert.ok(Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=tol,`${a} vs ${b}`);
const pOf=(id,p={})=>({...HYDROLOGY_SITES[id],...p});
const forces=(id,T,P)=>({siteId:id,localTempC:T,pressureMbar:P,liquidus:'bodnar-1993'});
function audit(a,b,f,p){
 const {state:z,flows:x,diagnostics:y}=b;
 for(const n of [z.ice,z.liquid,z.vapor,...Object.values(x)])assert.ok(Number.isFinite(n)&&n>=0);
 close(mass(a),mass(z));
 close(z.ice-a.ice,x.freeze+x.deposition-x.melt-x.sublimation);
 close(z.liquid-a.liquid,x.melt+x.condensation-x.freeze-x.evaporation);
 close(z.vapor-a.vapor,x.sublimation+x.evaporation-x.deposition-x.condensation);
 close(y.boundaryHeatMJ,y.sensibleHeatMJ+y.latentHeatMJ);
 close(y.boundaryHeatMJ,p.heatCapacityMJ*(z.groundTempC-a.groundTempC)+.334*(z.liquid-a.liquid)+2.834*(z.vapor-a.vapor));
 close(y.latentHeatMJ,.334*(x.melt-x.freeze)+2.5*(x.evaporation-x.condensation)+2.834*(x.sublimation-x.deposition));
 assert.equal(y.saltTotal,p.saltKgM2);assert.ok(y.saltDissolved>=0&&y.saltDissolved<=p.saltKgM2);
 assert.ok(y.vaporPartialMbar>=0&&y.vaporPartialMbar<=f.pressureMbar);
 return z;
}
test('exact 24h branch and validated seconds, neutral frozen-target semigroup',()=>{
 for(const id of Object.keys(HYDROLOGY_SITES))for(const T of [-95,-20,0,45]){
  const a=initialHydrology(id,undefined,-37),f=forces(id,T,1.5);
  assert.deepEqual(stepHydrology(a,f),stepHydrologyTimed(a,f,86400));
 }
 for(const v of [0,1e-8,.22,.3,.36,.95,1]){
  assert.equal(vaporExchangeFractionForSeconds(v,0),0);
  assert.equal(vaporExchangeFractionForSeconds(v,86400),v);
  for(const s of dt){
   const f=vaporExchangeFractionForSeconds(v,s);
   close(1-(1-f)**(86400/s),v,1e-14);
  }
 }
 for(const n of [0,-5,Infinity,NaN,86401]){
  assert.throws(()=>stepHydrologyTimed(initialHydrology('valles'),forces('valles',0,10),n));
  assert.throws(()=>vaporExchangeFractionForSeconds(.3,n===0?-1:n));
 }
 for(const n of [3,0,1001,86401])assert.throws(()=>validateHydrologyStepSeconds(n));
 for(const n of dt)assert.equal(validateHydrologyStepSeconds(n),n);
});
test('no phase: exact thermal decay independent of steps, not energy multiplied by 8',()=>{
 const p={iceKgM2:0,saltKgM2:0},id='hellas',a=initialHydrology(id,p,-70),f=forces(id,-30,20),cfg=pOf(id,p);
 const exact=f.localTempC+(a.groundTempC-f.localTempC)*Math.exp(-cfg.conductanceWPerK*.0864/cfg.heatCapacityMJ);
 for(const d of dt){
  let s=a,q=0;
  for(let i=0;i<86400/d;i++){
   const r=stepHydrologyTimed(s,f,d,p);s=audit(s,r,f,cfg);q+=r.diagnostics.boundaryHeatMJ;
  }
  close(exact,s.groundTempC,1e-12);close(q,cfg.heatCapacityMJ*(exact-a.groundTempC),1e-12);close(mass(s),0);
 }
});
test('pure ice/water latent plateau converges to exact conduction integral (no vapor)',()=>{
 const id='valles',p={saltKgM2:0,vaporExchangeFraction:0,heatCapacityMJ:.5,conductanceWPerK:2},a=initialHydrology(id,p,0),f=forces(id,5,20);
 const C=pOf(id,p),exact=C.conductanceWPerK*5*.0864/.334;
 let previousError=Infinity;
 for(const d of dt){
  let s=a;
  for(let i=0;i<86400/d;i++)s=audit(s,stepHydrologyTimed(s,f,d,p),f,C);
  const error=Math.abs(s.liquid-exact);
  assert.ok(error<previousError);previousError=error;close(s.groundTempC,0,1e-9);
 }
 // 3h exponent ≈ .0432; the splitting error is one-sided and first order.
 assert.ok(previousError/exact<.022);
});
test('closed/zero exchange, six phase branches and extreme fast branch conserve once per elapsed time',()=>{
 const id='valles';
 for(const secs of dt){
  const cfg=pOf(id),out=new Set();
  let s=initialHydrology(id,undefined,-55);
  for(const [t,P,n] of [[-45,20,3],[8,60,70],[45,1,25],[-70,60,60],[15,60,40],[-50,60,80]]){
   const f=forces(id,t,P);
   for(let i=0;i<n*86400/secs;i++){
    const r=stepHydrologyTimed(s,f,secs);s=audit(s,r,f,cfg);
    for(const [k,v] of Object.entries(r.flows))if(v>1e-10)out.add(k);
   }
  }
  assert.deepEqual([...out].sort(),['condensation','deposition','evaporation','freeze','melt','sublimation']);
  close(mass(s),cfg.iceKgM2);
 }
 let a={ice:8,liquid:0,vapor:0,groundTempC:5};
 let f=forces(id,50,.1),p={vaporExchangeFraction:0,conductanceWPerK:0,saltKgM2:0};
 for(const d of dt){
  const b=stepHydrologyTimed(a,f,d,p);assert.equal(b.flows.sublimation,0);assert.equal(b.flows.evaporation,0);
  audit(a,b,f,pOf(id,p));
 }
});
test('real candidate: daily forcing held constant, substep ledgers summed, endpoint count unchanged',()=>{
 const geo=SITES[0],opening={water:0,life:0,complexity:0,settled:false,column:{ice:8,liquid:0,vapor:0,groundTempC:-1,liquidEndpoints:5}};
 const x=localWaterStep(opening,geo,100,1,15,40,44,'bodnar-1993',10800);
 assert.equal(x.substeps.length,9);assert.equal(x.column.liquidEndpoints,6);
 const f=forces(geo.id,x.local,x.localPressureMbar);
 let s=x.opening,flowSum=Object.fromEntries(Object.keys(x.flows).map(k=>[k,0])),q=0;
 for(let i=0;i<8;i++){const y=stepHydrologyTimed(s,f,10800);s=y.state;q+=y.diagnostics.boundaryHeatMJ;for(const k of Object.keys(flowSum))flowSum[k]+=y.flows[k];}
 close(x.column.ice,s.ice);close(x.column.liquid,s.liquid);close(x.column.vapor,s.vapor);close(x.diagnostics.boundaryHeatMJ,q);assert.deepEqual(flowSum,x.flows);
 const quarter=observeWater(x,geo,2/8,100,5,40,44,'bodnar-1993');
 for(const k of ['ice','liquid','vapor','groundTempC'])close(quarter[k],x.substeps[2][k]);
 assert.equal(quarter.readiness.liquidEndpoints,5);
 assert.equal(quarter.experimentalBoundary.temperatureC,x.local);
});
test('default world byte-equivalent to frozen VIII; subdaily candidate leaves atmosphere and input budgets identical',()=>{
 const base=frozenWorld(spec),w=createWorld(spec),a=createWorld(spec,{experimentalHydrologyStepSeconds:10800}),b=createWorld(spec,{experimentalHydrologyStepSeconds:86400});
 const policy=[0,.125,1,30.125,43,65,77,77.125,300,1500,8000];
 for(const d of policy){
  const time=base.epoch+d*DAY,old=base.sample(time),n=w.sample(time),na=a.sample(time),nb=b.sample(time);
  assert.deepEqual(n,old);
  const {hydrologyTiming,...otherDaily}=nb.daily;assert.deepEqual({...nb,daily:otherDaily},old);
  assert.equal(na.daily.hydrologyTiming.seconds,10800);
  for(const k of ['atmosphere','geology','temp','pressure','oxygenMbar','oxygenPct','age','living'])assert.deepEqual(na[k],old[k],k);
  for(let i=0;i<SITES.length;i++){
   const h=na.hydrology.sites[i],cfg=HYDROLOGY_SITES[SITES[i].id];close(mass(h),cfg.iceKgM2,2e-8);
   assert.equal(h.diagnostics.saltTotal,cfg.saltKgM2);assert.equal(na.sites[i].life,0);
   close(h.energy.boundaryHeatMJ,h.energy.sensibleHeatMJ+h.energy.latentHeatMJ,2e-9);
  }
 }
 const old={...spec,historyRevision:undefined,chapters:[{...spec.chapters[0],engine:'climate-v4'}]};
 assert.throws(()=>createWorld(old,{experimentalHydrologyStepSeconds:10800}));
  assert.throws(()=>createWorld(spec,{experimentalHydrologyStepSeconds:10800,checkpoint:{engine:'climate-v8'}}));
});
