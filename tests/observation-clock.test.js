import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createObservationClock,MAX_MODEL_AGE_MS} from '../src/observation-clock.js';
import {DAY,createWorld} from '../src/world.js';
import {createTimeline} from '../src/timeline.js';
import {createKnownJournal} from '../src/journal-navigation.js';
import {solarAt,SOL_MS} from '../src/solar.js';
import {ESTIMATE_AVAILABLE_FROM,scenarioPreview} from '../src/laboratory.js';
const load=f=>JSON.parse(readFileSync(new URL('../data/'+f,import.meta.url)));
const spec=JSON.parse(readFileSync(new URL('./pre-energy-world.json',import.meta.url))),published=load('observation-clock.json'),w=createWorld(spec),epoch=w.epoch,c=createObservationClock(epoch,published);
const policy=(rate,changes=[])=>({schema:1,id:'test',initialRate:rate,changes});
test('published world clock: shared 30× since original UTC, no second world epoch',()=>{
 assert.equal(published.id,'mars-01/clock-3');assert.deepEqual(published.changes,[]);assert.equal(published.initialRate,30);assert.equal(c.modelAtUtc(epoch),epoch);
 for(const d of [0,1,7,28,44,68,365])assert.equal((c.modelAtUtc(epoch+d*DAY)-epoch)/DAY,d*30);
 for(const n of [-1,0,1,4321,DAY/2,DAY,7*DAY,365*DAY]){
  const m=c.modelAtUtc(epoch+n);assert.equal(c.firstUtc(m),epoch+n);assert.equal(c.asOfUtc(m),epoch+n);
 }
 assert.equal(c.modelAtUtc(epoch+50*365*DAY),epoch+MAX_MODEL_AGE_MS);
});
test('first real millisecond at a discrete event never drops or backdates a model day',()=>{
 const d=epoch+DAY,t=c.firstUtc(d);assert.equal(new Date(t).toISOString(),'2026-12-25T18:06:24.945Z');
 assert(c.modelAtUtc(t-1)<d);assert(c.modelAtUtc(t)>=d);assert.equal(c.asOfUtc(d),t);
 const timeline=createTimeline(epoch);timeline.jumpDay(1,c.modelAtUtc(t));
 const exact=timeline.view(c.modelAtUtc(t));assert.equal(exact.ms,d);
 assert.equal(w.sample(exact.ms).age,1);assert.equal(w.sample(exact.ms).hydrology.sites[1].vapor,0);
 const log=createKnownJournal(w);assert(!log(c.modelAtUtc(t-1)).some(e=>e.key==='pressure7'));
 assert(log(c.modelAtUtc(t)).some(e=>e.when===d&&e.key==='pressure7'));
 assert.deepEqual(log(c.modelAtUtc(epoch-1)),[]);
});
test('same canonical model sample after rewinds; wet and life are never invented by the clock',()=>{
 const a=w.sample(epoch+49*DAY),b=w.sample(c.modelAtUtc(epoch+49*DAY/30));assert.deepEqual(a,b);
 assert(a.hydrology.sites[1].liquid>.9&&a.hydrology.sites[1].liquid<1);assert.equal(a.wet,0);assert.equal(a.living,0);
 assert(b.notes.some(n=>n.key==='column-liquid-1'));assert(!b.notes.some(n=>n.key==='wet-1'));
 const wet=w.sample(epoch+68*DAY);assert(wet.notes.some(n=>n.key==='wet-1'&&n.day===68));assert.equal(wet.living,0);
 const early=w.sample(c.modelAtUtc(epoch+.01*DAY));assert.equal(early.day,0);assert(early.notes.every(x=>x.day===0));
});
test('calendar, publication cutoff and the model use three different things; solar clock is model elapsed',()=>{
 const early=createWorld(JSON.parse(readFileSync(new URL('./pre-energy-world.json',import.meta.url)))).sample(epoch+.7*DAY);assert(early.daily.engine==='climate-v1');
 assert.equal(scenarioPreview(early,{ms:epoch+.7*DAY,utcMs:c.asOfUtc(epoch+.7*DAY)}),null);
 assert.equal(scenarioPreview(early,{ms:epoch+.7*DAY,utcMs:ESTIMATE_AVAILABLE_FROM-1}),null);
 assert(scenarioPreview(early,{ms:epoch+.7*DAY,utcMs:ESTIMATE_AVAILABLE_FROM})); // identity-clock publication contract
 const real=epoch+SOL_MS,sim=c.modelAtUtc(real);
 assert.equal(solarAt(epoch,sim).sol,31);assert.equal(solarAt(epoch,real).sol,2);
});
test('timelapse and model speed independent; right endpoint, exact capture, next/previous, no future exposure',()=>{
 const now=epoch+2*DAY+321,t=createTimeline(epoch),end=c.modelAtUtc(now);
 t.live(end);const live=t.view(end);assert.equal(live.day,60);
 t.seekSeconds(Math.floor(live.total/1000),Math.floor(live.total/1000),end);assert.equal(t.view(end).ms,end);
 t.jumpDay(5,end);const a=t.view(end).ms;t.setSpeed(4,end,0);assert.equal(t.view(end).ms,a);
 t.play(end,0);t.pause(end,10);assert.notEqual(t.view(end).ms,a);t.seek(a,end);assert.equal(t.view(end).ms,a);
 t.jumpDay(500,end);assert.equal(t.view(end).ms,end);t.live(c.modelAtUtc(now-1000));assert.equal(t.view(c.modelAtUtc(now-1000)).ms,end-30000);
});
test('a later published rate switch adds a continuous segment and preserves every earlier UTC fixture',()=>{
 const t=epoch+2*DAY+321,iso=new Date(t).toISOString();
 const initial=createObservationClock(epoch,policy(1)),future=createObservationClock(epoch,policy(1,[{utc:iso,rate:7}]));
 for(const n of [-10,0,10,DAY,2*DAY+320,2*DAY+321])assert.equal(initial.modelAtUtc(epoch+n),future.modelAtUtc(epoch+n));
 assert.equal(future.modelAtUtc(t+1)-future.modelAtUtc(t),7);
 const later=createObservationClock(epoch,policy(1,[{utc:iso,rate:7},{utc:new Date(t+10000).toISOString(),rate:3}]));
 for(const n of [-1,0,1,9999,10000,10001,12345]){const m=later.modelAtUtc(t+n);assert.equal(later.firstUtc(m),t+n);assert.equal(later.asOfUtc(m),t+n);}
 assert.equal(later.modelAtUtc(t+10001)-later.modelAtUtc(t+10000),3);
});
test('deterministic discrete inverse brackets for day/hour selectors and off-grid arbitrary archive milliseconds',()=>{
 for(const r of [1,3,7,10,20,30,50,64]){const x=createObservationClock(epoch,policy(r));for(let i=0;i<1024;i++){
   const m=epoch+i*81479,first=x.firstUtc(m),last=x.asOfUtc(m);
   assert(x.modelAtUtc(first)>=m&&x.modelAtUtc(first-1)<m);
   assert(x.modelAtUtc(last)<=m&&x.modelAtUtc(last+1)>m);assert(first-last<=1);
 }}
});
test('reject invalid, duplicated or ambiguous rate policy, no silent fallback',()=>{
 for(const r of [0,-1,.5,7.1,65,Number.NaN])assert.throws(()=>createObservationClock(epoch,policy(r)));
 const iso=new Date(epoch+1).toISOString();for(const changes of [[{utc:iso,rate:7},{utc:iso,rate:10}],[{utc:'2026-12-27',rate:3}],[{utc:iso,rate:0}],[{utc:new Date(epoch).toISOString(),rate:7}]])assert.throws(()=>createObservationClock(epoch,policy(1,changes)));
 assert.throws(()=>c.modelAtUtc(NaN));assert.throws(()=>c.firstUtc(Infinity));
});

test('retroactive choice: original epoch, remapped UTC, unchanged trajectory, explicit first and last boundaries',()=>{
 const old=createObservationClock(epoch,policy(7)),date=t=>new Date(t).toISOString();
 const now=Date.parse('2026-12-27T01:25:00Z');
 assert.equal(w.sample(c.modelAtUtc(now)).day,40);assert.notEqual(c.modelAtUtc(now),old.modelAtUtc(now));
 assert.equal(date(c.firstUtc(epoch+44*DAY)),'2026-12-27T04:30:24.945Z');
 assert.equal(date(c.firstUtc(epoch+68*DAY)),'2026-12-27T23:42:24.945Z');
 const last=epoch+MAX_MODEL_AGE_MS,cap=c.firstUtc(last);
 assert.equal(date(cap),'2030-04-26T05:18:24.945Z');assert.equal(c.modelAtUtc(cap-1),last-30);assert.equal(c.modelAtUtc(cap+DAY),last);
 // At a common exactly representable model coordinate, both rate schedules
 // select identical physical stocks, regardless of earlier/later observation UTC.
 for(const day of [0,1,44,68,179,1288,1585,1723,36524]){
  const sample=epoch+Math.floor(day*DAY/210)*210;
  const x=w.sample(old.modelAtUtc(old.firstUtc(sample))),y=w.sample(c.modelAtUtc(c.firstUtc(sample)));
  assert.deepEqual(x,y);
 }
});
