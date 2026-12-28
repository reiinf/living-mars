import test from 'node:test';
import assert from 'node:assert/strict';
import path from 'node:path';import os from 'node:os';import fs from 'node:fs';
import {fileURLToPath} from 'node:url';
import {identity,build,stage,sha} from '../../../../scripts/produce-checkpoints.mjs';
const root=path.resolve(fileURLToPath(new URL('../../../../',import.meta.url))),x=await identity(root);
const exe=process.env.Q21_TEST_CHROMIUM;
const utc=d=>new Date(x.clock.firstUtc(x.epoch+d*86400000)).toISOString();
test('actual Chromium generator independent runs, incremental resume, damage/fallback and cap', {skip:!exe},async()=>{
 const temp=fs.mkdtempSync(path.join(os.tmpdir(),'q21-chromium-t-')),p=n=>path.join(temp,n);
 try{
  const go=(cache,d,opts={})=>build({root,cache:p(cache),asOf:utc(d),browserExecutable:exe,...opts});
  const a=await go('live',1000),b=await go('live',1027),c=await go('cold',1027);
  assert.equal(a.steps,1000);assert.equal(b.steps,27);assert.deepEqual(b.index,c.index);
  assert.equal(a.index.shards.length,9);assert.equal(a.index.shards.at(-1).day,1000);
  assert.deepEqual((await go('live',1027)).index,b.index);
  // Same used runtime exact, not claiming generic equality to Node/other browsers.
  for(const s of b.index.shards)assert.equal(sha(fs.readFileSync(path.join(p('live'),s.href))),s.sha256);
  const cbytes=fs.readFileSync(path.join(p('live'),'index.json'));
  await assert.rejects(go('live',1030,{beforeCommit:()=>{throw Error('interrupted')}}),/interrupted/);
  assert.deepEqual(fs.readFileSync(path.join(p('live'),'index.json')),cbytes);
  await assert.rejects(go('live',1026),/stale generation/);
  const broken=b.index.shards[2];fs.writeFileSync(path.join(p('live'),broken.href),'not exact');
  assert.deepEqual((await go('live',1027)).index,b.index);
  await stage({root,cache:p('live'),out:p('site'),browserExecutable:exe});
  assert.equal(fs.readdirSync(path.join(p('site'),'shards')).length,b.index.shards.length);
  const max=await go('max',36525),resume=await go('max',36526);
  assert.equal(max.steps,36525);assert.equal(max.index.shards.length,287);assert.equal(resume.steps,0);
  assert.equal(max.index.lastCompletedDay,36525);
  console.log('Chromium metrics',JSON.stringify({runtime:a.runtime,mathSha256:a.index.mathSha256,producer1000Ms:a.elapsedMs,producer1000Bytes:a.bytes,append27Ms:b.elapsedMs,producerCapMs:max.elapsedMs,producerCapBytes:max.bytes}));
 }finally{fs.rmSync(temp,{recursive:true,force:true})}
});
