import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createWorld,DAY} from '../src/world.js';
import {scenarioPreview} from '../src/laboratory.js';
import {compareObservations} from '../src/comparison.js';

// Frozen first two chapters, not an expectation that all later worlds share this schedule.
const fixture=JSON.parse(readFileSync(new URL('./pre-energy-world.json',import.meta.url),'utf8'));
const V=Date.parse('2026-12-26T17:18:24.945Z');
const near=(a,b,eps=1e-12)=>assert.ok(Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=eps,a+' vs '+b);
const sum=x=>Object.values(x).reduce((a,b)=>a+b,0);

test('closing a day changes the rate window, not the instantaneous state or the elapsed gas flux',()=>{
 const w=createWorld(fixture), opening=w.sample(w.epoch), pre=w.sample(V-1), at=w.sample(V), post=w.sample(V+1), next=w.sample(V+DAY);
 assert.equal(V,w.epoch+DAY);assert.equal(pre.daily.day,0);assert.equal(pre.daily.engine,'climate-v1');
 assert.equal(at.daily.day,1);assert.equal(at.daily.engine,'climate-v5');assert.deepEqual(post.daily,at.daily);
 for(const [field,rate] of [['pressure','pressure'],['temp','temperature'],['oxygenMbar','oxygenMbar'],['oxygenPct','oxygenPct']]){
  near(pre.daily[rate],at[field]-opening[field]);near(at.daily[rate],next[field]-at[field]);
  assert.notEqual(pre.daily[rate],at.daily[rate]);near(pre[field],at[field],2e-8);near(post[field],at[field],2e-8);
 }
 assert.equal(at.oxygenMbar,.008268);near(at.oxygenPct,100*at.oxygenMbar/at.pressure);
 assert.equal(pre.atmosphere,undefined);assert.equal(pre.hydrology,undefined);
 assert.ok(scenarioPreview(pre,{ms:V-1}));assert.equal(scenarioPreview(at,{ms:V}),null);
 const {state,flows}=at.atmosphere;
 assert.equal(sum(state.escaped),0);assert.equal(sum(state.bound),0);
 for(const [flow,pool] of [['escaped','escaped'],['bound','bound']]){
  assert(sum(flows[flow])>0);near(sum(next.atmosphere.state[pool])-sum(state[pool]),sum(flows[flow]));
  near(sum(post.atmosphere.state[pool]),sum(flows[flow])/DAY,1e-16);
 }
 for(const s of [pre,at,post]){assert.equal(s.wet,0);assert.equal(s.living,0);}
 assert.deepEqual(at.hydrology.sites.map(x=>[x.ice,x.liquid,x.vapor]),[[8,0,0],[24,0,0],[2,0,0]]);
 assert(post.hydrology.sites.every(x=>x.liquid===0&&x.vapor>0));assert.equal(next.living,0);
});

test('first sampled 7 mbar and first available closed-step journal entry are distinct instants',()=>{
 const w=createWorld(fixture);w.sample(V+2*DAY); // prefetch in reverse order must not leak the report
 let low=w.epoch,high=V;while(high-low>1){const mid=low+Math.floor((high-low)/2);if(w.sample(mid).pressure>=7)high=mid;else low=mid;}
 assert.equal(new Date(high).toISOString(),'2026-12-26T05:54:05.037Z');
 assert(w.sample(low).pressure<7&&w.sample(high).pressure>=7);assert(high<V-11*3_600_000);
 for(const ms of [w.epoch,low,high,V-1])assert(!w.sample(ms).notes.some(n=>n.key==='pressure7'));
 for(const ms of [V,V+1,V+DAY]) assert.deepEqual(w.sample(ms).notes.filter(n=>n.key==='pressure7').map(n=>n.day),[1]);
});

test('two milliseconds across the accounting handoff do not turn incomparable records into zero deltas',()=>{
 const w=createWorld(fixture),a=w.sample(V-1),b=w.sample(V+1);
 for(let region=0;region<3;region++){
  const c=compareObservations(a,V-1,b,V+1,region);assert.equal(c.elapsedMs,2);
  assert(c.gas.length>=4&&c.gas.every(x=>x.delta===null&&x.status==='incomparable'));
  assert(c.water.length>=5&&c.water.every(x=>x.delta===null));
  for(const field of ['wet','life']){const r=c.core.find(x=>x.id===field);assert.equal(r.a.n,0);assert.equal(r.b.n,0);assert.equal(r.delta,null);}
  for(const field of ['temp','pressure','oxygen-partial','oxygen-share','gas','heat']){const r=c.core.find(x=>x.id===field);assert.equal(r.status,'comparable');assert.equal(r.delta,r.b.n-r.a.n);}
 }
});
