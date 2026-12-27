import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createWorld,DAY} from '../src/world.js';
import {journalForSnapshot,createKnownJournal,journalPositions} from '../src/journal-navigation.js';
const spec=JSON.parse(readFileSync(new URL('./pre-energy-world.json',import.meta.url)));
const world=createWorld(spec),epoch=world.epoch,cut=epoch+DAY;
const entries=ms=>journalForSnapshot(world.sample(ms),epoch,ms);
test('The pressure threshold is a closing-step observation, never backdated to the interpolated crossing',()=>{
 const within=Date.parse('2026-12-26T05:55:00Z');
 assert(world.sample(within).pressure>7);
 assert.deepEqual(entries(within).map(e=>e.key),['genesis']);
 for(const ms of [cut,cut+1,cut+47*DAY]){
  const frame=world.sample(ms),before=structuredClone(frame.notes);
  const event=journalForSnapshot(frame,epoch,ms).find(e=>e.key==='pressure7'),raw=before.find(e=>e.key==='pressure7');
  assert.equal(event.when,cut);assert.equal(event.day,raw.day);assert.equal(event.title,raw.title);
  assert.match(event.text,/К концу расчётных суток подтвердилось/);
  assert.match(raw.text,/впервые пересекло/);assert.deepEqual(frame.notes,before);
 }
});
test('Accounting marker is separate, effective at the actual selected ms, not published in the past',()=>{
 assert(!entries(cut-1).some(e=>e.kind==='method'));
 for(const ms of [cut,cut+1,cut+25*DAY]){
  const list=entries(ms);assert(list.every(x=>x.when<=ms));
  const m=list.filter(x=>x.kind==='method');assert.equal(m.length,1);assert.equal(m[0].when,cut);
  assert.match(m[0].text,/не внезапный приток/);
  assert(!world.sample(ms).notes.some(x=>x.key===m[0].key));
  assert.deepEqual(list.filter(x=>x.when===cut).map(x=>x.kind),['world','method']);
 }
 // A retained resolved sample accidentally passed alongside an earlier cursor cannot leak either entry.
 assert.deepEqual(journalForSnapshot(world.sample(cut+DAY),epoch,cut-1).map(x=>x.key),['genesis']);
});
test('An older unrevised world has no species-ledger milestone, no matter how late the clock',()=>{
 const legacy={...spec,chapters:spec.chapters.slice(0,1)},old=createWorld(legacy),now=epoch+20*DAY;
 assert(!journalForSnapshot(old.sample(now),epoch,now).some(e=>e.kind==='method'));
});

const ids=entries=>entries.map(e=>e.key);
const at=(ms,mode='archive',playing=false)=>({ms,mode,playing});
test('The full recorded history depends on the real day, not the slider; never publish actual-future entries',()=>{
 const log=createKnownJournal(world),first=world.sample(epoch),advanced=world.sample(cut+50*DAY);
 assert.deepEqual(ids(log(epoch-1,advanced)),[]);
 assert.deepEqual(ids(log(epoch,advanced)),['genesis']);
 assert.deepEqual(ids(log(cut-1,advanced)),['genesis']);
 const full=log(cut,first);assert.deepEqual(ids(full),['pressure7','method-species-ledger','genesis']);
 assert.strictEqual(log(cut+1,first),full);assert.strictEqual(log(cut+DAY-1,advanced),full);
 assert.deepEqual(journalPositions(full,at(epoch),'genesis'),['later','later','selected']);
 assert.deepEqual(journalPositions(full,at(cut-1)),['later','later','past']);
 assert.deepEqual(journalPositions(full,at(cut+1,'live')),['past','past','past']);
 assert.deepEqual(ids(log(cut-1,advanced)),['genesis']);
 assert.deepEqual(ids(log(Number.NaN,first)),[]);
});
test('One exact active entry if a physical observation and an accounting change share a timestamp',()=>{
 const full=createKnownJournal(world)(cut+10);
 assert.deepEqual(journalPositions(full,at(cut)),['selected','same','past']);
 assert.deepEqual(journalPositions(full,at(cut),'method-species-ledger'),['same','selected','past']);
 assert.deepEqual(journalPositions(full,at(cut),'genesis'),['selected','same','past']);
 assert.deepEqual(journalPositions(full,at(cut,'archive',true)),['same','same','past']);
 assert.deepEqual(journalPositions(full,at(cut,'live')),['past','past','past']);
 assert.deepEqual(journalPositions(full,at(cut+.01)),['past','past','past']);
});
test('Cached head can use today’s selected sample; scrubbing and playback never run extra daily sampling',()=>{
 const sampled=[],log=createKnownJournal({epoch,sample(ms){sampled.push(ms);return world.sample(ms);}});
 const first=world.sample(epoch),second=world.sample(cut);
 const initial=log(cut-1,first);assert.deepEqual(sampled,[]);
 assert.strictEqual(log(epoch+1,first),initial);
 const newest=log(cut+1,first);assert.deepEqual(sampled,[cut+1]);
 for(const source of [first,second,first,undefined])assert.strictEqual(log(cut+1000,source),newest);
 assert.deepEqual(sampled,[cut+1]);assert.deepEqual(ids(log(cut+DAY)),ids(entries(cut+DAY)));
 assert.deepEqual(sampled,[cut+1,cut+DAY]);
});
test('The ledger is not guessed from a release date or another world; cutoff and original records survive a rewind',()=>{
 const changed={...spec,chapters:[spec.chapters[0],{...spec.chapters[1],fromDay:5}]},alt=createWorld(changed),log=createKnownJournal(alt);
 const knownAfter=epoch+6*DAY,head=alt.sample(knownAfter),snapshot=structuredClone(head.notes);
 assert(!log(epoch+4*DAY,head).some(e=>e.key==='method-species-ledger'));
 assert.equal(log(knownAfter,alt.sample(epoch)).find(e=>e.kind==='method').when,epoch+5*DAY);
 assert.deepEqual(head.notes,snapshot);const idsNow=ids(log(knownAfter));
 assert.equal(new Set(idsNow).size,idsNow.length);
 assert.deepEqual(ids(log(epoch+1)),['genesis']);assert.deepEqual(ids(log(knownAfter)),idsNow);
});
