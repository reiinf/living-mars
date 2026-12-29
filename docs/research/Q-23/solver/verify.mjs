import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {stepHydrologyCoupled as cc} from '../../../../src/hydrology-coupled.js';
import {createCoupledWaterReplay} from '../../../../src/hydrology-coupled-replay.js';
import {createWorld,DAY} from '../../../../src/world.js';
import {createWorld as frozen} from '../../frozen-v8/src/world.js';
const spec=JSON.parse(fs.readFileSync(new URL('../../frozen-v8/data/world.json',import.meta.url)));
const force=(A,P,siteId='olympus')=>({siteId,localTempC:A,pressureMbar:P,liquidus:'bodnar-1993'});
const abs=(a,b,tol=1e-10)=>assert.ok(Number.isFinite(a)&&Math.abs(a-b)<=tol,`${a} vs ${b}, tolerance ${tol}`);
const F={ice:8,liquid:0,vapor:0,groundTempC:0};
test('pure frozen, melted and eutectic limits; no added mass',()=>{
 const E=force(12,100,'valles'),o={vaporExchangeFraction:0,saltKgM2:0},s=cc(F,E,86400,o),Q=1.5e-6*12*86400;
 abs(s.diagnostics.boundaryHeatMJ,Q);abs(s.state.liquid,Q/.334);abs(s.state.groundTempC,0);
 const t=-55,a={...F,groundTempC:-70};abs(cc(a,force(t,40,'valles'),86400,o).state.groundTempC,t+(-70-t)*Math.exp(-1.5e-6*86400/.6));
 const salt=cc({...F,groundTempC:-21.2},force(-20.9,100,'hellas'),86400,{vaporExchangeFraction:0});
 abs(salt.state.liquid,1.25e-6*.3*86400/.334);abs(salt.state.groundTempC,-21.2);abs(salt.state.ice+salt.state.liquid+salt.state.vapor,8);
});
test('cold-equilibrium, finite mass and absent reservoir controls',()=>{
 const a={ice:0,liquid:0,vapor:0,groundTempC:-50};
 const f=force(-25,20),r=cc(a,f,86400);abs(r.state.liquid+r.state.vapor+r.state.ice,0);assert.ok(r.state.groundTempC>-50);
 const ad=cc({...F,ice:.0001,groundTempC:-30},force(-30,100),86400,{conductanceWPerK:0,saltKgM2:0});
 abs(ad.state.vapor,.0001*.36);abs(ad.diagnostics.boundaryHeatMJ,0);
 const fx=force(-63,10,'valles'),once=cc({...F,groundTempC:-63},fx,86400,{conductanceWPerK:0,vaporExchangeFraction:0});abs(once.state.ice,8);abs(once.state.groundTempC,-63);
});
test('finite brine donor has exact exponential residual, not premature dry phase',()=>{
 for(const salt of [0,.025]){
  const T=salt?-21.2:0;
  // P and dry initial vapor leave target donor-limited across this test.
  const a={ice:1.92,liquid:.07,vapor:salt?0:.01,groundTempC:T};
  const f=force(T,salt?5:20),o={saltKgM2:salt,conductanceWPerK:0},obs=cc(a,f,86400,o);
  const mol=.07*Math.exp((2.834/.334)*Math.log1p(-.36));
  abs(obs.state.liquid,mol);abs(obs.state.vapor,a.vapor+(.07-mol)*.334/2.834);abs(obs.state.groundTempC,T);
  abs(obs.flows.evaporation,obs.state.vapor-a.vapor);abs(obs.diagnostics.boundaryHeatMJ,0);
 }
});
test('reject instantaneous vapor branch at start, during heating and at normally reachable native stage',()=>{
 const o={iceKgM2:.1,saltKgM2:0};for(const [T,A] of [[0,14],[7,-30]])
  assert.throws(()=>cc({ice:0,liquid:.1,vapor:0,groundTempC:T},force(A,8),86400,o),/instantaneous/);
 assert.throws(()=>cc({...F,groundTempC:-30},force(-30,.2),86400,{saltKgM2:0}),/instantaneous/);
 assert.throws(()=>cc(F,force(12,2),86400,{vaporExchangeFraction:0,saltKgM2:0}),/pressure ceiling/);
 assert.throws(()=>cc(F,force(-50,30),86400,{vaporExchangeFraction:1}),/instantaneous/);
 assert.throws(()=>cc(F,{...force(-50,30),liquidus:'v6-linear'},86400),/binary/);
 assert.throws(()=>cc(F,force(0,20),0),/dt/);
});
test('canonical production observations, including old archives and note list, stay byte-identical to frozen VIII',()=>{
 const a=createWorld(spec),b=frozen(spec);
 for(const d of [0,.1,41.25,69.9,98.762171875,102,283.03,1289,1375,3000])
  assert.deepEqual(a.sample(a.epoch+d*DAY),b.sample(b.epoch+d*DAY));
});
test('opt-in replay: retrospective genesis, deterministic partial day, no leak from future or global/canonical writing',()=>{
 const a=createCoupledWaterReplay(spec),b=createCoupledWaterReplay(spec),as=98.762171875;
 const first=a.sampleAge(as);a.sampleAge(201);assert.deepEqual(a.sampleAge(as),first);
 assert.deepEqual(b.sampleAge(as),first);assert.deepEqual(a.sampleAge(0),b.sampleAge(0));
 assert.ok(!('checkpoint' in a)&&!('notes' in first)&&!('stage' in first));
 first.sites.hellas.liquid=-100;assert.ok(a.sampleAge(as).sites.hellas.liquid>0);
 assert.throws(()=>a.sampleAge(-1));assert.throws(()=>a.sampleAge(36526));
 assert.throws(()=>createCoupledWaterReplay({...spec,chapters:[...spec.chapters,spec.chapters[0]]}));
});
