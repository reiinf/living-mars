/** First production-shaped cold computation from canonical genesis.
 * Local/verify-only. No shadow archive, no Actions publication, no fixture UTC. */
import fs from 'node:fs/promises';import path from 'node:path';import assert from 'node:assert/strict';import {execFileSync} from 'node:child_process';
import {sha,build as rawBuild,stage as rawStage} from '../../../scripts/produce-checkpoints.mjs';
import {reference,verifyIndex,runtime} from '../../../.github/checkpoints/policy.mjs';
import {replayDaily} from '../Q-287/daily.mjs';
import {inspectRaw} from '../Q-302/raw-bridge.mjs';
import {binding,build as presentationBuild,stage as presentationStage,loadPrevious,schedule,DAY} from '../Q-196/producer.mjs';
const PIN=process.env.Q318_SOURCE_COMMIT??'c3888bd6f06ceee62a2d12841b4d6a76094f13f8',MIN=60000,RESERVE=6*3600000;
const [rootArg,outArg]=process.argv.slice(2),root=path.resolve(rootArg),out=path.resolve(outArg),exe=process.env.MARS_CHECKPOINT_CHROMIUM;
const git=(...args)=>execFileSync('git',['-C',root,...args],{encoding:'utf8'}).trim(),buf=x=>Buffer.from(JSON.stringify(x)+'\n');
assert(/^[a-f0-9]{40}$/.test(PIN));assert.equal(git('rev-parse','HEAD'),PIN);git('diff','--exit-code','HEAD','--','src','data','scripts','.github','docs/research/Q-196','docs/research/Q-287','docs/research/Q-302');
assert.equal(process.versions.node,runtime.node);assert(exe&&path.isAbsolute(exe));assert.equal(execFileSync(exe,['--version'],{encoding:'utf8'}).trim(),'Google Chrome for Testing '+runtime.chrome);
assert(out!==root&&!out.startsWith(root+path.sep));await fs.mkdir(out);const now=Math.floor(Date.now()/MIN)*MIN,asOf=new Date(now).toISOString(),plan=schedule(now,RESERVE);
const {x,source}=await reference(root,now),target=Math.floor((x.clock.modelAtUtc(now)-x.epoch)/DAY);assert(target>=0&&target<=2000,'review cold-build cap');
const raw=path.join(out,'raw'),sparse=path.join(out,'raw-sparse'),cache=path.join(out,'raw-cache');await fs.mkdir(path.join(raw,'shards'),{recursive:true});
const r=await rawBuild({root,cache,asOf,forceFull:true,browserExecutable:exe});assert.equal(r.index.lastCompletedDay,target);assert.equal(r.steps,target);verifyIndex(r.index,x,source,now);
const ind=await replayDaily({root,now,exe,out:raw,prior:null,first:0,last:target,sparse:new Map(r.index.shards.map(s=>[s.day,s]))});assert.equal(ind.steps,target);assert.equal(ind.files.length,target+1);
await rawStage({root,cache,out:sparse,browserExecutable:exe});
const ib=await fs.readFile(path.join(sparse,'index.json'));assert.deepEqual(JSON.parse(ib),r.index);await fs.writeFile(path.join(raw,'index.json'),ib,{flag:'wx'});
for(const s of r.index.shards){assert.deepEqual(s,ind.files[s.day]);assert((await fs.readFile(path.join(sparse,s.href))).equals(await fs.readFile(path.join(raw,s.href))))}
// Match the real currently visible canonical sparse checkpoint ancestry as an
// additional independent public-reference test, never a seed. Fail closed.
const base='https://reiinf.github.io/living-mars/data/checkpoints/';
async function publicBytes(url,cap){ const re=await fetch(url,{redirect:'error',cache:'no-store',signal:AbortSignal.timeout(15000)});assert(re.ok);const chunks=[];let n=0;for await(const c of re.body){n+=c.length;assert(n<=cap);chunks.push(c)}return Buffer.concat(chunks)}
const observed=await publicBytes(base+'index.json',131072),publicIndex=JSON.parse(observed);verifyIndex(publicIndex,x,source,now);
for(const s of publicIndex.shards){assert(s.day<=target);const b=await publicBytes(base+s.href,65536);assert.equal(b.length,s.bytes);assert.equal(sha(b),s.sha256);assert.deepEqual(ind.files[s.day],s);assert(b.equals(await fs.readFile(path.join(raw,s.href))))}
const proof={schema:'q318-local-cold-proof-v1',sourceCommit:PIN,scope:'local verify-only, not authenticated production Actions receipt',generatedUtc:asOf,lastCompletedDay:target,manifestSha256:sha(ib),producerSteps:r.steps,independentSteps:ind.steps,observedPublicIndexSHA:sha(observed),observedPublicDay:publicIndex.lastCompletedDay,observedPublicShards:publicIndex.shards,history:ind.files};
const pb=buf(proof);await fs.writeFile(path.join(raw,'proof.json'),pb,{flag:'wx'});await inspectRaw({dir:raw,proofFile:'proof.json',indexPin:proof.manifestSha256,proofPin:sha(pb),x,source,now});
const pcache=path.join(out,'presentation-cache'),snapshot=path.join(out,'presentation');
const p=await presentationBuild({root,cache:pcache,asOf,historyUtcMs:DAY,reserveUtcMs:RESERVE,cadenceUtcMs:MIN,publishedCheckpointDir:sparse,browserExecutable:exe});
assert.equal(p.stats.priorError,null);assert.equal(p.stats.publishedSeedStatus,'compatible');assert.equal(p.manifest.schedule.fixtureOverride,false);assert.equal(p.manifest.schedule.plannedEndUtc,plan.plannedEndUtc);
const staged=await presentationStage({root,cache:pcache,out:snapshot,browserExecutable:exe});
const q=await binding(root,exe);let current,future=0,daily=0;try{
 const v=loadPrevious(snapshot,q);current=v.byModel.get(q.clock.modelAtUtc(now));assert(current&&current.utcMs===now);assert.equal(v.m.coverage.endUtcMs,Date.parse(plan.plannedEndUtc));
 const archive=new Set(v.byTier.get('archive').map(z=>z.modelMs));for(let d=0;d<=target;d++){assert(archive.has(q.epoch+d*DAY));daily++}for(const z of v.byModel.values())if(z.utcMs>now)future++;assert(future>0);
 // Cold Q196 is independently compared with fresh genesis at every elapsed integer day.
 const oracle=await q.runtime.genesis();await q.runtime.reset(oracle);for(let d=0;d<=target;d+=16){const times=Array.from({length:Math.min(16,target-d+1)},(_,i)=>q.epoch+(d+i)*DAY),samples=await q.runtime.sampleBatch(times);for(let i=0;i<times.length;i++)assert.deepEqual(samples[i],v.byModel.get(times[i]).s)}
}finally{await q.runtime.close()}
const receipt={schema:'q318-cold-producer-receipt-v1',status:'PASS',sourceCommit:PIN,mode:'real-UTC-cold-local-verify-only',plan:{now,asOf,...plan},raw:{day:target,steps:r.steps,independentSteps:ind.steps,indexSha256:sha(ib),proofSha256:sha(pb),observedPublicIndexSHA:sha(observed)},presentation:{manifestSha256:staged.manifestSHA,currentModelMs:current.modelMs,currentUtcMs:current.utcMs,permanentDailyRows:daily,internalFutureRows:future,coverage:staged.coverage,frames:p.stats.frames,genesisDailyComparisons:daily}};
await fs.writeFile(path.join(out,'receipt.json'),buf(receipt),{flag:'wx'});console.log(JSON.stringify(receipt,null,2));
