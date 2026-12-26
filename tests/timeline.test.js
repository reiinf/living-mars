import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {DAY,createWorld} from '../src/world.js';
import {createTimeline,ARCHIVE_PLAY_MS} from '../src/timeline.js';
const epoch=Date.parse('2026-12-25T17:18:24.945Z');
test('archive cursor never exceeds real current time, including on the very first day',()=>{
 const t=createTimeline(epoch),now=epoch+DAY*.043;
 assert.equal(t.view(now).mode,'live');assert.equal(t.view(now).age,now-epoch);
 t.seek(epoch+DAY*21,now);assert.equal(t.view(now).ms,now);assert.equal(t.view(now).mode,'archive');
 t.seek(epoch-DAY,now);assert.equal(t.view(now).ms,epoch);
 t.stepDay(1,now,0);assert.equal(t.view(now).ms,now);t.stepDay(-1,now,0);assert.equal(t.view(now).ms,epoch);
 t.live(now+50);assert.equal(t.view(now+100).ms,now+100);
});
test('daily snapshots, prev/next and arbitrary scrub are bounded by elapsed world',()=>{
 const t=createTimeline(epoch),now=epoch+DAY*21.35;
 t.jumpDay(20,now);assert.equal(t.view(now).day,20);assert.equal(t.view(now).ms,epoch+DAY*20);
 t.stepDay(-1,now,0);assert.equal(t.view(now).day,19);t.stepDay(1,now,0);assert.equal(t.view(now).day,20);
 t.jumpDay(22,now);assert.equal(t.view(now).ms,now);
 t.stepDay(-1,now,0);assert.equal(t.view(now).ms,epoch+DAY*21);
});
test('seconds slider right edge and Now select the exact same instant, including a stale displayed maximum',()=>{
 const t=createTimeline(epoch),now=Date.parse('2026-12-26T04:42:17.000Z');
 const displayedMax=Math.floor((now-epoch)/1000);
 assert.notEqual(epoch+displayedMax*1000,now);
 t.seekSeconds(displayedMax,displayedMax,now);assert.equal(t.view(now).ms,now);assert.equal(t.view(now).mode,'archive');
 const world=createWorld(JSON.parse(fs.readFileSync(new URL('../data/world.json',import.meta.url)))),sample=world.sample(t.view(now).ms);
 t.live(now);assert.deepEqual(world.sample(t.view(now).ms),sample);
 t.seekSeconds(displayedMax,displayedMax,now+1500);assert.equal(t.view(now+1500).ms,now+1500);
 t.seekSeconds(displayedMax-1,displayedMax,now);assert.equal(t.view(now).ms,epoch+(displayedMax-1)*1000);
 t.seekSeconds(0,displayedMax,now);assert.equal(t.view(now).ms,epoch);
 t.seekSeconds(-100,displayedMax,now);assert.equal(t.view(now).ms,epoch);
 t.seekSeconds(displayedMax+100,displayedMax,now);assert.equal(t.view(now).ms,now);
});
test('timelapse starts at genesis, pauses, changes playback speed and returns to live',()=>{
 const t=createTimeline(epoch),now=epoch+DAY*21;
 t.play(now,0);assert.equal(t.view(now,0).ms,epoch);assert(t.view(now,0).playing);
 const at=t.view(now,ARCHIVE_PLAY_MS/4);assert.equal(at.day,5);
 t.pause(now,ARCHIVE_PLAY_MS/4);assert.equal(t.view(now,100000).ms,at.ms);
 t.setSpeed(2,now,100000);t.play(now,100000);assert.equal(t.view(now,100000).ms,at.ms);
 const end=t.view(now,100000+ARCHIVE_PLAY_MS);assert.equal(end.mode,'live');assert.equal(end.ms,now);assert.equal(end.playing,false);
});
test('moving an observer through 21 days does not mutate live snapshots or reveal later entries',()=>{
 const w=createWorld(JSON.parse(fs.readFileSync(new URL('../data/world.json',import.meta.url)))),t=createTimeline(epoch),now=epoch+DAY*90.4,live=w.sample(now);
 t.jumpDay(20,now);const a=w.sample(t.view(now).ms);assert(a.notes.every(e=>e.day<=20));assert(a.notes.length<live.notes.length);
 t.play(now,100);for(let p=100;p<2000;p+=100)w.sample(t.view(now,p).ms);
 t.live(now);assert.deepEqual(w.sample(t.view(now).ms),live);
});
