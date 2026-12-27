import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {createWorld,DAY} from '../src/world.js';
import {causeView} from '../src/causes.js';
const spec=JSON.parse(fs.readFileSync(new URL('../docs/research/frozen-v7/data/world.json',import.meta.url)));
const dom=()=>{const nodes=new Map();return {getElementById(id){if(!nodes.has(id))nodes.set(id,{textContent:'',dataset:{},parentElement:{dataset:{}},setAttribute(){}});return nodes.get(id);}}};
const fmt=(x,n)=>x.toLocaleString('ru-RU',{minimumFractionDigits:n,maximumFractionDigits:n}).replace('-','−');
test('cause conditions are the selected local diagnostics, not the next closing endpoint',()=>{
 const w=createWorld(spec),d=dom();
 for(const age of [0,.75,43,44.123456,44.824671875,64,64.5,65,68.123,1585]){
  const h=w.sample(w.epoch+age*DAY),copy=structuredClone(h);
  for(const i of [0,1,2]){
   causeView(h,i,d);const c=h.hydrology.sites[i].diagnostics;
   assert.equal(d.getElementById('regional-condition').textContent,'В выбранный момент у колонки ≈ '+fmt(c.localPressureMbar,2)+' мбар · среда '+fmt(c.localTempC,1)+' °C.');
   assert.match(d.getElementById('causal-step-label').textContent,new RegExp('шаг дня '+(h.day+1)+' .*не накопленный итог'));
   assert.equal(d.getElementById('flow-water').dataset.active,String(h.wet>0));
   assert.equal(d.getElementById('flow-life').dataset.active,'false');
   assert.match(d.getElementById('gas-ledger').textContent,/На полный шаг: .*осталось на снимке/);
  }
  assert.deepEqual(h,copy);
 }
 // The old whole-step gain is already positive at the opening of day 70 (VII).
 // This is a true distinction, not a test of a case where both are zero.
 const s=w.sample(w.epoch+69*DAY);assert.equal(s.wet,0);assert(s.daily.waterPp>0);
 causeView(s,1,d);assert.equal(d.getElementById('flow-water').dataset.active,'false');
 assert.equal(d.getElementById('rate-water').dataset.sign,'pos');
});
test('historical chapter without a local column does not invent an instantaneous pressure or T',()=>{
 const old=JSON.parse(fs.readFileSync(new URL('./pre-hydrology-world.json',import.meta.url))),w=createWorld(old),d=dom(),s=w.sample(w.epoch+.5*DAY);
 assert(!s.hydrology);causeView(s,1,d);
 assert.equal(d.getElementById('regional-condition').textContent,'На снимке по планете '+fmt(s.pressure,2)+' мбар · T района на шаге '+fmt(s.daily.regions[1].localTemp,1)+' °C.');
});
