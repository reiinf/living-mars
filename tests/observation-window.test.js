import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {DAY,createWorld} from '../src/world.js';
import {createObservationClock,MAX_MODEL_AGE_MS} from '../src/observation-clock.js';
import {createIntervalObserver,elapsedWindow,TRANSFERS} from '../src/observation-window.js';
const json=name=>JSON.parse(fs.readFileSync(new URL('../data/'+name,import.meta.url)));
const w=createWorld(JSON.parse(fs.readFileSync(new URL('./pre-energy-world.json',import.meta.url)))),e=w.epoch,c=createObservationClock(e,json('observation-clock.json'));
const make=(initialRate,changes=[])=>createObservationClock(e,{id:'test-clock',schema:1,initialRate,changes});
const age=d=>e+d*DAY,rd=(read,d,cl=c)=>read(age(d),cl.firstUtc(age(d)));
const eq=(a,b,tol=2e-10)=>assert(Math.abs(a-b)<tol,`${a} vs ${b}`);
test('last REAL 24h, clipped to genesis, zero elapsed is not an unknowable future change',()=>{
 const read=createIntervalObserver(w,c);assert.equal(read(e,e-1),null);
 const zero=read(e,e);assert.deepEqual(zero.global,{temp:0,pressure:0,oxygen:0});assert.equal(zero.water,undefined);
 const r=read(age(19),e+12*3600000);
 assert.equal(r.end,age(15));assert.equal(r.start,e);assert.equal(r.realMs,DAY/2);assert.equal(r.modelMs,15*DAY);
 const whole=rd(read,40.25);assert.equal(whole.realMs,DAY);assert.equal(whole.modelMs,30*DAY);
 assert.equal(whole.end,age(40.25));assert.equal(whole.start,age(10.25));assert.equal(whole.clipped,false);
 eq(whole.global.temp,w.sample(whole.end).temp-w.sample(whole.start).temp);
});
test('exact archived instant, UTC display first millisecond, no round-trip error at ×30 and rate transition',()=>{
 const ms=age(38)+1,q=elapsedWindow(c,ms,c.firstUtc(ms)+200);assert.equal(q.end,ms);assert.equal(q.start,ms-30*DAY);
 assert.equal(q.utcEnd,c.firstUtc(ms));assert.equal(q.utcStart,c.firstUtc(q.start));assert.notEqual(ms,c.modelAtUtc(q.utcEnd));
 const clock=make(2,[{utc:new Date(age(2)).toISOString(),rate:7}]);
 const end=clock.modelAtUtc(age(2.5))+3,span=elapsedWindow(clock,end,age(3));
 assert.equal(span.end,end);eq(span.start-e,3*DAY+3/7*2,0.00015);eq(span.modelMs,4.5*DAY+3-3/7*2,0.00015);
 assert.equal(span.utcEnd-span.utcStart,DAY);
});
test('method boundary: no counterfeit day-one stocks or end-of-step leakage at exact opening',()=>{
 const read=createIntervalObserver(w,c),early=rd(read,.7),at=rd(read,1),later=rd(read,2.4);
 for(const r of [early,at]){assert.equal(r.gas,null);assert.equal(r.water,null);assert.equal(r.global.oxygen,0);}
 assert.equal(later.gas.from,age(1));assert.equal(later.water.from,age(1));assert.equal(later.early.modelMs,DAY);
 const x=w.sample(age(1)),y=w.sample(age(2.4));eq(later.gas.partial.ar,y.atmosphere.diagnostics.species.ar.partialMbar-x.atmosphere.diagnostics.species.ar.partialMbar);
 eq(later.early.gasAdded+later.gas.supplied-later.gas.bound-later.gas.escaped,later.global.pressure);
 assert.equal(later.water.fullSteps,1);
});
test('temperature terms close, each gas partial is from its own snapshot, atmospheric mass accounts close separately',()=>{
 const read=createIntervalObserver(w,c),r=rd(read,169.725),a=w.sample(r.start),b=w.sample(r.end);
 eq(r.global.temp,r.heat.source+r.heat.greenhouse+r.heat.relaxation);
 eq(r.gas.supplied-r.gas.escaped-r.gas.bound,r.global.pressure);
 eq(r.gas.oxygenBound+r.gas.oxygenEscaped,a.atmosphere.state.air.o2-b.atmosphere.state.air.o2);
 for(const id of Object.keys(r.gas.partial))eq(r.gas.partial[id],b.atmosphere.diagnostics.species[id].partialMbar-a.atmosphere.diagnostics.species[id].partialMbar);
 eq(r.global.oxygen,r.gas.partial.o2);assert.notEqual(r.gas.partial.o2,-r.gas.oxygenBound-r.gas.oxygenEscaped);
});
test('local extrema can be inside the window; closed snapshots with opposing phase flows balance for each 1 m² column',()=>{
 const read=createIntervalObserver(w,c),r=rd(read,72),p=r.water.columns[0].phases.liquid;
 assert.equal(r.water.fullSteps,30);assert.equal(p.maxAt,age(71));assert(p.max>p.end&&p.max>p.start);
 for(const {phases:p,flows:f} of r.water.columns){
  eq(p.ice.end-p.ice.start,-f.melt+f.freeze-f.sublimation+f.deposition);
  eq(p.liquid.end-p.liquid.start,f.melt-f.freeze-f.evaporation+f.condensation);
  eq(p.vapor.end-p.vapor.start,f.sublimation-f.deposition+f.evaporation-f.condensation);
  eq(p.ice.end+p.liquid.end+p.vapor.end,p.ice.start+p.liquid.start+p.vapor.start);
 }
 const fast=make(64),check=rd(createIntervalObserver(w,fast),206,fast).water.columns[2].phases.liquid;
 assert.equal(check.start,0);assert.equal(check.end,0);assert(check.max>.10); // transient not on endpoints
});
test('gross phase ledger excludes both fractional edges, including any melt after the cursor',()=>{
 const read=createIntervalObserver(w,c),x=rd(read,64.5);assert.equal(x.water.fullSteps,29);
 for(let i=0;i<3;i++)for(const k of TRANSFERS){
  let sum=0;for(let d=35;d<=63;d++)sum+=w.sample(age(d)).hydrology.sites[i].flows[k];
  eq(x.water.columns[i].flows[k],sum);
 }
 const r=rd(read,1.9);assert.equal(r.water.fullSteps,0);assert(r.water.columns[1].phases.vapor.end>0);
});
test('1000-day archive read work scales with window not world age, even on successive scrub; no future calls, collapsing avoids boundary scan',()=>{
 const calls=[],world={epoch:e,sample(t){calls.push(t);return w.sample(t);}},read=createIntervalObserver(world,c);
 w.sample(age(1000));const t=age(1000)+45;read(t,c.firstUtc(t));assert(calls.length<=32);assert(calls.every(m=>m>=t-30*DAY&&m<=t));
 calls.length=0;read(t+1,c.firstUtc(t+1));assert(calls.length<=2,'integral boundaries are cached');
 const t2=age(630.34);calls.length=0;read(t2,c.firstUtc(t2),{detail:false,selectedSnapshot:w.sample(t2)});assert.equal(calls.length,1);
});
test('presentation guards pre-epoch, clock rollback and now past the finite horizon',()=>{
 const end=e+MAX_MODEL_AGE_MS,cap=c.firstUtc(end),window=elapsedWindow(c,end,cap+3*DAY,{live:true});
 assert.equal(window.utcEnd,cap+3*DAY);assert.equal(window.utcStart,cap+2*DAY);assert.equal(window.modelMs,0);
 const pinned=elapsedWindow(c,end,cap),revisited=elapsedWindow(c,end,cap+3*DAY);
 assert.deepEqual(revisited,pinned);assert.equal(pinned.utcEnd,cap);assert.equal(pinned.modelMs,30*DAY);
 const back=elapsedWindow(c,age(2000),age(1.25));assert.equal(back.end,age(37.5));assert.equal(back.start,age(7.5));
});
