import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import path from 'node:path';
import os from 'node:os';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {performance} from 'node:perf_hooks';
import {sha,identity,daysFor,build,stage,previous,discoverEngineFiles} from '../scripts/produce-checkpoints.mjs';
const ROOT=path.resolve(fileURLToPath(new URL('../',import.meta.url))),x=await identity(ROOT);
const UTC=(day)=>new Date(x.clock.firstUtc(x.epoch+day*86400000)).toISOString();
const work=fs.mkdtempSync(path.join(os.tmpdir(),'q21-producer-tests-'));
const at=(name)=>path.join(work,name), doBuild=(cache,d,opts={})=>build({root:ROOT,cache:at(cache),asOf:UTC(d),...opts});
const readIndex=(cache)=>fs.readFileSync(path.join(at(cache),'index.json'));
const cp=(s,cache)=>JSON.parse(fs.readFileSync(path.join(at(cache),s.href)));
const full=x.createWorld(x.spec); // same engine genesis replay, checked separately against untouched 480cb8a below
const BASE=process.env.Q21_BASELINE_ROOT;
test.after(()=>fs.rmSync(work,{recursive:true,force:true}));
test('transitive physics identity includes clock; known dependency digest',()=>{
 assert.deepEqual(discoverEngineFiles(ROOT),x.binding.engineFiles.map(e=>e[0]));assert.equal(x.binding.engineFiles.length,14);
 for(const [,sha256] of x.binding.engineFiles)assert.match(sha256,/^[a-f0-9]{64}$/);
 assert.match(x.binding.mathSha256,/^[a-f0-9]{64}$/);
 assert.deepEqual(daysFor(0),[0]);assert.deepEqual(daysFor(256),[0,128,256]);assert.deepEqual(daysFor(257),[0,128,256,257]);
 assert.equal(daysFor(36525).length,287);assert.throws(()=>daysFor(36526));
});
test('cold 1000 day build, incremental tip catch up, same-time bytes and no prefix rewrite',async()=>{
 const a=await doBuild('seq',1000),ab=readIndex('seq');assert.equal(a.steps,1000);assert.equal(a.index.lastCompletedDay,1000);
 assert.equal(a.index.shards.length,9);assert.equal(a.index.shards.at(-1).day,1000);
 const b=await doBuild('seq',1000);assert.equal(b.computed,0);assert.equal(b.steps,0);assert.deepEqual(ab,readIndex('seq'));
 let prefix=a.index.shards.filter(x=>x.day%128===0);
 const c=await doBuild('seq',1005);assert.equal(c.steps,5);assert.equal(c.computed,1);
 assert.deepEqual(c.index.shards.slice(0,prefix.length),prefix);
 const d=await doBuild('seq',1050);assert.equal(d.steps,45);assert.equal(d.computed,2);
 const fresh=await doBuild('fresh1050',1050);assert.deepEqual(d.index,fresh.index);
 for(const s of d.index.shards)assert.deepEqual(cp(s,'seq'),full.checkpoint(s.day));
 assert.ok(fs.existsSync(path.join(at('seq'),a.index.shards.at(-1).href))); // an old immutable URL not overwritten
 const staged=await stage({root:ROOT,cache:at('seq'),out:at('deployment')});
 assert.equal(staged.files,1+d.index.shards.length);
 assert.equal(fs.readdirSync(path.join(at('deployment'),'shards')).length,d.index.shards.length);
 assert.equal(fs.existsSync(path.join(at('deployment'),a.index.shards.at(-1).href)),false); // pruned publish tree; consumer miss fallback
 assert.deepEqual(readIndex('seq'),readIndex('deployment'));
 console.log('1000 day cold metrics',JSON.stringify({elapsedMs:a.elapsedMs,files:a.index.shards.length+1,bytes:a.bytes,append5Ms:c.elapsedMs,appended5Steps:c.steps}));
});
test('stop before manifest commit; preserve last verified manifest and all its shards',async()=>{
 const a=await doBuild('failure',128),old=readIndex('failure');
 await assert.rejects(doBuild('failure',257,{beforeCommit:()=>{throw Error('interrupt')}}),/interrupt/);
 assert.deepEqual(readIndex('failure'),old);
 assert.equal(previous(at('failure'),x).index.lastCompletedDay,128);
 assert.equal(fs.existsSync(path.join(at('failure'),'.producer-lock')),false);
 for(const s of a.index.shards)assert.equal(sha(fs.readFileSync(path.join(at('failure'),s.href))),s.sha256);
 const c=await doBuild('failure',257);assert.equal(c.steps,129);assert.equal(c.index.lastCompletedDay,257);
});
test('concurrency lock and rollback guard',async()=>{
 await doBuild('shared',129);const snapshot=readIndex('shared');
 const lock=path.join(at('shared'),'.producer-lock');fs.mkdirSync(lock);
 await assert.rejects(doBuild('shared',130),/exists/i);assert.deepEqual(readIndex('shared'),snapshot);fs.rmdirSync(lock);
 await assert.rejects(doBuild('shared',128),/stale generation/);assert.deepEqual(readIndex('shared'),snapshot);
 const both=await Promise.allSettled([doBuild('shared',130),doBuild('shared',131)]);
 assert.ok(both.some(v=>v.status==='fulfilled'));for(const v of both.filter(v=>v.status==='rejected'))assert.match(String(v.reason),/EEXIST|stale generation/);
 // A busy writer returns an explicit lock error; the scheduler retries from last verified state.
 assert.equal((await doBuild('shared',131)).index.lastCompletedDay,131);assert.equal(previous(at('shared'),x).index.lastCompletedDay,131);
});
test('cache corruption, malformed descriptor/identity, missing shard: full rebuild not false zero',async()=>{
 const a=await doBuild('corrupt',257),expected=a.index,desc=expected.shards[1];
 fs.writeFileSync(path.join(at('corrupt'),desc.href),Buffer.from('bad','utf8'));
 const b=await doBuild('corrupt',257);assert.equal(b.steps,257);assert.deepEqual(b.index,expected);
 const malformed=structuredClone(expected);malformed.shards[1].href='../../world.json';
 fs.writeFileSync(path.join(at('corrupt'),'index.json'),JSON.stringify(malformed));assert.throws(()=>previous(at('corrupt'),x),/descriptor/);
 assert.deepEqual((await doBuild('corrupt',257)).index,expected);
 fs.unlinkSync(path.join(at('corrupt'),desc.href));assert.deepEqual((await doBuild('corrupt',257)).index,expected);
 // Even valid-looking stale world identity cannot be repurposed.
 malformed.shards[1]=expected.shards[1];malformed.clockSha256='0'.repeat(64);fs.writeFileSync(path.join(at('corrupt'),'index.json'),JSON.stringify(malformed));
 assert.deepEqual((await doBuild('corrupt',257)).index,expected);
});
test('no future selectable checkpoint, exact floor at tick boundary and cap',async()=>{
 const boundary=Date.parse(UTC(128));
 const a=await build({root:ROOT,cache:at('before'),asOf:new Date(boundary-1).toISOString()});
 assert.equal(a.index.lastCompletedDay,127);assert.equal(a.index.shards.at(-1).day,127);
 const b=await doBuild('before',128);assert.equal(b.index.lastCompletedDay,128);assert.deepEqual(b.index.shards.map(s=>s.day),[0,128]);
 const c=await doBuild('cap',36526);assert.equal(c.index.lastCompletedDay,36525);assert.equal(c.steps,36525);
 const d=await doBuild('cap',40000);assert.equal(d.computed,0);assert.equal(d.steps,0);assert.equal(d.index.lastCompletedDay,36525);
 assert.equal(c.index.shards.length,287);
 const t=performance.now();
 for(const age of [0,127.5,128,1000,12345.25,36525]){
   const ms=x.epoch+age*86400000,desc=c.index.shards.filter(s=>s.day<=age).at(-1);
   const from=x.createWorld(x.spec,{checkpoint:cp(desc,'cap')});
   assert.deepEqual(from.sample(ms),full.sample(ms));
 }
 console.log('36525 day cold CI metrics',JSON.stringify({elapsedMs:c.elapsedMs,files:c.index.shards.length+1,bytes:c.bytes,comparisonMs:performance.now()-t}));
});
test('baseline exact observations after restore at old/reverse/tail fractional moments', {skip:!BASE}, async()=>{
 const old=await import(pathToFileURL(path.resolve(BASE,'src/world.js')).href);const oldSpec=JSON.parse(fs.readFileSync(path.join(ROOT,'docs/research/frozen-v8/data/world.json'))),baseline=old.createWorld(oldSpec),current=x.createWorld(oldSpec);
 for(const age of [36525,0,1000.00001,127.9999,10000.25,1000,93.75,36524.9,129,7000.77]){
   const date=x.epoch+age*86400000,baseDay=Math.floor(age/128)*128;
   const restore=x.createWorld(oldSpec,{checkpoint:current.checkpoint(baseDay)});
   assert.deepEqual(restore.sample(date),baseline.sample(date),`age ${age}`); // all journal, atmosphere, hydrology, daily terms
 }
});
