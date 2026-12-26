import test from 'node:test';
import assert from 'node:assert/strict';
import {initialHydrology, stepHydrology, diagnoseHydrology, HYDROLOGY_SITES} from '../src/hydrology.js';

const mass=s=>s.ice+s.liquid+s.vapor;
const close=(a,b,tol=2e-10)=>assert.ok(Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=tol,`${a} vs ${b}, tolerance ${tol}`);
const force=(localTempC,pressureMbar,siteId='valles')=>({siteId,localTempC,pressureMbar});
function solve(t,p,overrides={},days=200){
  let s=initialHydrology('valles',overrides,-42),r;
  for(let i=0;i<days;i++){r=stepHydrology(s,force(t,p),overrides);s=r.state;}
  return r;
}
function audit(a,{state:b,flows:f,diagnostics:x,coverage},p){
  for(const [k,q] of Object.entries(f))assert.ok(Number.isFinite(q)&&q>=0,k);
  assert.ok([b.ice,b.liquid,b.vapor].every(q=>Number.isFinite(q)&&q>=0));
  close(b.ice-a.ice, f.freeze+f.deposition-f.melt-f.sublimation);
  close(b.liquid-a.liquid, f.melt+f.condensation-f.freeze-f.evaporation);
  close(b.vapor-a.vapor, f.sublimation+f.evaporation-f.deposition-f.condensation);
  close(mass(a),mass(b));close(x.boundaryHeatMJ,x.sensibleHeatMJ+x.latentHeatMJ);
  close(x.sensibleHeatMJ,p.heatCapacityMJ*(b.groundTempC-a.groundTempC));
  close(x.latentHeatMJ,.334*(f.melt-f.freeze)+2.5*(f.evaporation-f.condensation)+2.834*(f.sublimation-f.deposition));
  assert.ok(x.saltDissolved>=0&&x.saltDissolved<=p.saltKgM2);
  assert.ok(x.waterActivity===null||(x.waterActivity>0&&x.waterActivity<=1));
  assert.ok(x.vaporPartialMbar>=0&&x.vaporPartialMbar<=x.localPressureMbar);
  close(x.poreRetainedKgM2+x.exposedLiquidKgM2,b.liquid);
  close(coverage,x.coverage);
  assert.ok(coverage>=0&&coverage<=p.maxWetFraction);
}
test('migration inventories describe three one-square-metre columns, not new water flux',()=>{
  assert.deepEqual(Object.keys(HYDROLOGY_SITES),['valles','hellas','olympus']);
  for(const [id,p] of Object.entries(HYDROLOGY_SITES)){
    assert.deepEqual(initialHydrology(id,undefined,-37),{ice:p.iceKgM2,liquid:0,vapor:0,groundTempC:-37});
    assert.ok(Object.isFrozen(p));
  }
  assert.throws(()=>initialHydrology('polar'));assert.throws(()=>initialHydrology('valles',{iceKgM2:-1}));
  assert.throws(()=>initialHydrology('valles',{unknown:10}));assert.throws(()=>initialHydrology('valles',{},NaN));
  assert.throws(()=>stepHydrology(initialHydrology('valles'),force(5,Infinity)));
});
test('dry sterile control: no ice, water or vapor appears from warmth or pressure',()=>{
  for(const [t,p] of [[-60,6],[12,160],[50,0]]){
    const r=solve(t,p,{iceKgM2:0});
    assert.equal(mass(r.state),0);assert.ok(Object.values(r.flows).every(v=>v===0));
    assert.equal(r.diagnostics.waterActivity,null);assert.equal(r.diagnostics.saltDissolved,0);
    assert.equal(r.coverage,0);assert.match(r.diagnostics.reason,/нет запаса/);
  }
});
test('latent heat has a cost: capped partial fusion on a 0°C plateau; insulated control',()=>{
  const opt={saltKgM2:0,vaporExchangeFraction:0,conductanceWPerK:0,heatCapacityMJ:.5};
  const s=Object.freeze({ice:8,liquid:0,vapor:0,groundTempC:1});
  const r=stepHydrology(s,force(50,30),opt);close(r.flows.melt,.5/.334);
  close(r.state.groundTempC,0);close(r.diagnostics.boundaryHeatMJ,0);
  close(r.diagnostics.sensibleHeatMJ,-.5);close(r.diagnostics.latentHeatMJ,.5);
  const c=stepHydrology({...s,groundTempC:-25},force(50,30),opt);
  close(c.flows.melt,0);close(c.state.groundTempC,-25);
});
test('undersaturated cold column sublimes, supersaturated cold column deposits, without liquid',()=>{
  const s=initialHydrology('valles',undefined,-55),dry=stepHydrology(s,force(-55,20));
  assert.ok(dry.flows.sublimation>0&&dry.state.liquid===0&&dry.coverage===0);
  const wet=stepHydrology({...s,ice:s.ice-1,vapor:1},force(-55,20));
  assert.ok(wet.flows.deposition>0&&wet.state.liquid===0);
  assert.ok(wet.state.groundTempC > dry.state.groundTempC);
  audit(s,dry,HYDROLOGY_SITES.valles);
});
test('same temperature and depth, different finite salt stock: partial brine vs ice',()=>{
  const pure=solve(-10,25,{saltKgM2:0}),mixed=solve(-10,25),trace=solve(-10,25,{saltKgM2:.012});
  close(pure.state.liquid,0);assert.ok(mixed.state.liquid>.8&&mixed.state.liquid<1);
  assert.ok(trace.state.liquid < mixed.state.liquid*.11&&trace.state.liquid>mixed.state.liquid*.09);
  assert.ok(mixed.state.ice>0);close(mixed.diagnostics.saltDissolved,.12);
  assert.ok(mixed.diagnostics.waterActivity<1);assert.equal(mixed.coverage,0);
  assert.ok(mixed.diagnostics.poreRetainedKgM2>0);assert.match(mixed.diagnostics.reason,/порах/);
  assert.equal(solve(-27,35).state.liquid,0);
});
test('low ambient pressure precludes exposed pure water; saline liquid need not require pure triple pressure',()=>{
  const thin=solve(5,4,{saltKgM2:0}),thick=solve(5,35,{saltKgM2:0});
  assert.equal(thin.state.liquid,0);assert.equal(thin.coverage,0);
  assert.ok(thick.state.liquid>4&&thick.coverage>0);
  const coldBrine=solve(-12,4),coldPure=solve(-12,4,{saltKgM2:0});
  assert.ok(coldBrine.state.liquid>.1);assert.equal(coldPure.state.liquid,0);
  const drySalt=solve(50,1);assert.equal(drySalt.diagnostics.saltDissolved,0);assert.equal(drySalt.diagnostics.saltTotal,.12);
});
test('warm then cold closes the whole-water cycle: frost/ice recover mass previously vaporized',()=>{
  let s=initialHydrology('olympus'),r;
  for(let i=0;i<100;i++){r=stepHydrology(s,force(35,1,'olympus'));s=r.state;}
  assert.ok(s.vapor>1.99);assert.equal(s.liquid,0);
  let deposit=0;
  for(let i=0;i<200;i++){r=stepHydrology(s,force(-70,40,'olympus'));deposit+=r.flows.deposition;audit(s,r,HYDROLOGY_SITES.olympus);s=r.state;}
  assert.ok(deposit>0);assert.ok(s.ice>1.99);close(mass(s),2);
});
test('100 Earth years of changing forcing: conservation, element/enthalpy/phase ledgers, responsive regimes',()=>{
  for(const [siteId,p] of Object.entries(HYDROLOGY_SITES)){
    let a=initialHydrology(siteId),rng=173;
    const seen=new Set();
    for(let d=0;d<36525;d++){
      rng=(Math.imul(rng,1664525)+1013904223)>>>0;
      const temp=-25+45*Math.sin(d*.017)+4*(rng/4294967296-.5);
      const pressure=.3+33*(1+Math.sin(d*.00891));
      const r=stepHydrology(a,force(temp,pressure,siteId));
      for(const [k,v] of Object.entries(r.flows))if(v>1e-7)seen.add(k);
      audit(a,r,p);close(mass(r.state),p.iceKgM2,2e-9);a=r.state;
    }
    assert.deepEqual([...seen].sort(),['condensation','deposition','evaporation','freeze','melt','sublimation']);
  }
});
test('zero latent heat at the exact phase boundary does not stop undersaturated ice sublimating',()=>{
  for(const [saltKgM2,t] of [[0,0],[.12,-21.1]]){
    const c={saltKgM2},a=initialHydrology('valles',c,t);
    const r=stepHydrology(a,force(t,12),c);
    assert.ok(r.flows.sublimation>0);assert.equal(r.state.liquid,0);assert.ok(r.state.groundTempC<t);
    audit(a,r,{...HYDROLOGY_SITES.valles,...c});
  }
});

test('sampling diagnostics derive from present stocks, never from next transition',()=>{
  const opt={saltKgM2:.12},forcing=force(35,25);
  const a=Object.freeze(initialHydrology('valles',opt,0)),r=stepHydrology(a,forcing,opt);
  assert.ok(r.state.liquid>0);
  const d=diagnoseHydrology(a,forcing,opt);
  assert.equal(d.groundTempC,0); assert.equal(d.availableLiquidFraction,0);
  assert.equal(d.waterActivity,null);assert.equal(d.saltDissolved,0);
  assert.equal(d.poreRetainedKgM2,0);assert.equal(d.exposedLiquidKgM2,0);
  assert.equal(d.boundaryHeatMJ,undefined);
  assert.deepEqual(a,{ice:8,liquid:0,vapor:0,groundTempC:0});
  const {sensibleHeatMJ,latentHeatMJ,boundaryHeatMJ,...endpoint}=r.diagnostics;
  assert.deepEqual(diagnoseHydrology(r.state,forcing,opt),endpoint);
  assert.equal(diagnoseHydrology({ice:0,liquid:0,vapor:0,groundTempC:10},forcing,opt).waterActivity,null);
});

test('unstable interpolated liquid remains counted in surface geometry, not automatically removed',()=>{
  const state={ice:1,liquid:6,vapor:1,groundTempC:-3},forcing=force(-3,25);
  const cold=diagnoseHydrology(state,forcing);
  const warm=diagnoseHydrology({...state,groundTempC:3},{...forcing,localTempC:3});
  const depressurised=diagnoseHydrology({...state,groundTempC:3},force(3,.01));
  assert.equal(cold.bulkCanRetainLiquid,false);assert.equal(warm.bulkCanRetainLiquid,true);
  assert.equal(depressurised.bulkCanRetainLiquid,false);
  for(const d of [cold,warm,depressurised]){
    close(d.poreRetainedKgM2,1);close(d.exposedLiquidKgM2,5);
    close(d.coverage,5/HYDROLOGY_SITES.valles.filmDepthKgM2);
  }
  assert.match(cold.reason,/Жидкость присутствует/);assert.match(depressurised.reason,/Жидкость присутствует/);
});
