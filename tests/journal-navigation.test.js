import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createWorld,DAY} from '../src/world.js';
import {journalForSnapshot} from '../src/journal-navigation.js';
const spec=JSON.parse(readFileSync(new URL('../data/world.json',import.meta.url)));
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
