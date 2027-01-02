import fs from 'node:fs/promises';
import path from 'node:path';
import os from 'node:os';
import assert from 'node:assert/strict';
import {fileURLToPath} from 'node:url';
import {createRequire} from 'node:module';
import {execFileSync} from 'node:child_process';
import {restorePublished,buildFromPublished} from './restore.mjs';
import {verifyContinuation} from './continuation-smoke.mjs';
import {identity,build,sha} from '../../../scripts/produce-checkpoints.mjs';
import {publicBase,runtime} from '../../../.github/checkpoints/policy.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),root=path.resolve(here,'../../..');
const fixture=path.join(here,'fixture');
const old=JSON.parse(await fs.readFile(path.join(fixture,'index.json'),'utf8'));
const priorPin='78d6fa0cc354e7c56fb57e6954b943a0ac55d8733e1a1c4db49e2332b365523e';
assert.equal(sha(await fs.readFile(path.join(fixture,'index.json'))),priorPin);
const tmp=await fs.mkdtemp(path.join(os.tmpdir(),'q285-verification-'));
const exe=process.env.MARS_CHECKPOINT_CHROMIUM;
assert.equal(process.versions.node,runtime.node);
assert.equal(createRequire(import.meta.url)('playwright/package.json').version,runtime.playwright);
assert.equal(execFileSync(exe,['--version'],{encoding:'utf8'}).trim(),'Google Chrome for Testing '+runtime.chrome);
const x=await identity(root);
const at=day=>new Date(x.clock.firstUtc(x.epoch+day*86400000)).toISOString();
const now=Date.parse(at(259));
let checks=0; const eq=(a,b)=>{assert.deepEqual(a,b);checks++};
const ok=(a,msg)=>{assert(a,msg);checks++};
let calls=[];
const off=(mutate)=>async (url,opts)=>{
 assert(url.startsWith(publicBase));assert.equal(opts.redirect,'error');
 const rel=url.slice(publicBase.length);calls.push(rel);
 let a;
 try{a=await fs.readFile(path.join(fixture,rel))}catch{return new Response(null,{status:404})}
 const m=await mutate?.(rel,a);
 return m instanceof Response?m:new Response(m??a,{headers:{'content-type':'application/json'}});
};
const badIndex=fn=>off((rel,a)=>{if(rel!=='index.json')return a;const j=JSON.parse(a);fn(j);return Buffer.from(JSON.stringify(j))});
const exists=async p=>{try{await fs.access(p);return true}catch{return false}};
try {
 const scenarios=[
 ['missing',off((rel,b)=>rel==='index.json'?new Response(null,{status:404}):b),'cold'],
 ['bad-json',off((rel,b)=>rel==='index.json'?Buffer.from('[bad'):b),'cold'],
 ['world-change',badIndex(j=>j.worldSha256='0'.repeat(64)),'cold'],
 ['clock-change',badIndex(j=>j.clockSha256='0'.repeat(64)),'cold'],
 ['engine-change',badIndex(j=>j.engineSha256='0'.repeat(64)),'cold'],
 ['math-change',badIndex(j=>j.mathSha256='0'.repeat(64)),'cold'],
 ['genesis-change',badIndex(j=>{j.shards[0].sha256='1'.repeat(64);j.shards[0].href='shards/0-'+j.shards[0].sha256+'.json'}),'cold'],
 ['browser-change',badIndex(j=>j.producerRuntime='Chromium 1'),'cold'],
 ['unsafe-path',badIndex(j=>j.shards[1].href='../outside'),'cold'],
 ['missing-shard',off((rel,b)=>rel===old.shards[1].href?new Response(null,{status:404}):b),'cold'],
 ['corrupt-shard',off((rel,b)=>rel===old.shards[1].href?Buffer.concat([b,Buffer.from('x')]):b),'cold'],
 ['future-manifest',badIndex(j=>j.generatedUtc=at(260)),'reject'],
 ['transient-index',off((rel,b)=>rel==='index.json'?new Response(null,{status:503}):b),'reject'],
 ['transient-shard',off((rel,b)=>rel===old.shards[1].href?new Response(null,{status:503}):b),'reject'],
 ['overlarge-index',off((rel,b)=>rel==='index.json'?Buffer.alloc(131073):b),'reject'],
 ['overlarge-shard',off((rel,b)=>rel===old.shards[1].href?Buffer.alloc(65537):b),'reject'],
 ];
 for(const [name,fetcher,expected] of scenarios){
  const cache=path.join(tmp,name);let status;
  try{status=(await restorePublished({root,cache,now,fetcher,trustedManifestSha:priorPin})).status}catch(e){status='reject'}
  eq(status,expected);eq(await exists(cache),false);
 }
 for(const [name,pin,expected] of [['no-pin',undefined,'cold'],['bad-pin','oops','reject'],['wrong-pin','0'.repeat(64),'reject']]){
  const cache=path.join(tmp,name);let status;try{status=(await restorePublished({root,cache,now,fetcher:off(),trustedManifestSha:pin})).status}catch(e){status='reject'}
  eq(status,expected);eq(await exists(cache),false);
 }
 const warm=await buildFromPublished({root,cache:path.join(tmp,'cache'),out:path.join(tmp,'next'),asOf:at(259),browserExecutable:exe,fetcher:off(),trustedManifestSha:priorPin});
 eq(warm.restored.status,'warm');eq(warm.restored.day,208);eq(warm.result.steps,51);
 eq(warm.result.reused,2);eq(warm.result.computed,2);eq(warm.result.resetReason,null);
 const smoke1=await verifyContinuation({root,previousDir:fixture,nextDir:path.join(tmp,'next'),now,browserExecutable:exe,trustedManifestSha:priorPin});
 eq(smoke1,{reused:2,appended:2,steps:51,from:208,to:259});
 const cold=await build({root,cache:path.join(tmp,'cold'),asOf:at(259),browserExecutable:exe});
 eq(cold.steps,259);eq(cold.reused,0);eq(cold.index,warm.result.index);
 for(const d of cold.index.shards){
  const a=await fs.readFile(path.join(tmp,'cold',d.href)), b=await fs.readFile(path.join(tmp,'next',d.href));
  ok(a.equals(b),'full replay differs');eq(sha(b),d.sha256);
 }
 for(const d of old.shards.filter(s=>s.day===0||s.day===128)) {
  const b=await fs.readFile(path.join(tmp,'next',d.href));eq(sha(b),d.sha256);
 }
 // New same-identity follow-up from the already staged successor, without reading genesis again.
 const nextFetcher=async url=>{
  const rel=url.slice(publicBase.length);
  try{return new Response(await fs.readFile(path.join(tmp,'next',rel)))}catch{return new Response(null,{status:404})}
 };
 const nextPin=sha(await fs.readFile(path.join(tmp,'next','index.json')));
 const next=await buildFromPublished({root,cache:path.join(tmp,'cache2'),out:path.join(tmp,'next2'),asOf:at(289),browserExecutable:exe,fetcher:nextFetcher,trustedManifestSha:nextPin});
 eq(next.result.steps,30);eq(next.result.reused,3);eq(next.result.computed,1);
 const smoke2=await verifyContinuation({root,previousDir:path.join(tmp,'next'),nextDir:path.join(tmp,'next2'),now:Date.parse(at(289)),browserExecutable:exe,trustedManifestSha:nextPin});
 eq(smoke2,{reused:3,appended:1,steps:30,from:259,to:289});
 const replay=await build({root,cache:path.join(tmp,'cold2'),asOf:at(289),browserExecutable:exe});
 eq(replay.index,next.result.index);
 for(const d of replay.index.shards)ok((await fs.readFile(path.join(tmp,'cold2',d.href))).equals(await fs.readFile(path.join(tmp,'next2',d.href))));
 const report={checks,base:old.lastCompletedDay,baseManifestSha:sha(await fs.readFile(path.join(fixture,'index.json'))),runtime,negativeCases:[...scenarios.map(x=>[x[0],x[2]]),['no-pin','cold'],['bad-pin','reject'],['wrong-pin','reject']],warmSmoke:[smoke1,smoke2],sameIdentityRuns:[
 {to:259,warmSteps:warm.result.steps,coldSteps:cold.steps,computed:warm.result.computed,reused:warm.result.reused,warmMs:warm.result.elapsedMs,coldMs:cold.elapsedMs,verifiedExactShards:cold.index.shards.map(s=>s.day),manifestSha:sha(await fs.readFile(path.join(tmp,'next','index.json')))},
 {to:289,warmSteps:next.result.steps,coldSteps:replay.steps,computed:next.result.computed,reused:next.result.reused,warmMs:next.result.elapsedMs,coldMs:replay.elapsedMs,verifiedExactShards:replay.index.shards.map(s=>s.day),manifestSha:sha(await fs.readFile(path.join(tmp,'next2','index.json')))}
 ]};
 console.log(JSON.stringify(report,null,2));await fs.writeFile(path.join(here,'results.json'),JSON.stringify(report,null,2)+'\n');
}finally{await fs.rm(tmp,{recursive:true,force:true})}
