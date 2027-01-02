/** Inactive generic real-UTC server producer, using externally authenticated
 * ZIP pins, independently pinned retained presentation and locked canonical
 * runtime. No public checkpoint fetch, upload or live-site mutation. */
import fs from 'node:fs/promises';import path from 'node:path';import assert from 'node:assert/strict';import {execFileSync} from 'node:child_process';import {fileURLToPath,pathToFileURL} from 'node:url';import {sha,build as rawBuild,stage as rawStage} from '../../../scripts/produce-checkpoints.mjs';import {reference,runtime} from '../../../.github/checkpoints/policy.mjs';import {replayDaily} from '../Q-287/daily.mjs';import {inspectRaw} from '../Q-302/raw-bridge.mjs';import {binding,build as presentationBuild,stage as presentationStage,loadPrevious,schedule,DAY} from '../Q-196/producer.mjs';
const ROOT=fileURLToPath(new URL('../../../',import.meta.url)),HEX=/^[a-f0-9]{64}$/,REV=/^[a-f0-9]{40}$/,MIN=60000,RESERVE=6*3600000,MAX_DAYS=2000;
const json=x=>Buffer.from(JSON.stringify(x)+'\n'),same=(a,b)=>JSON.stringify(a)===JSON.stringify(b),iso=n=>new Date(n).toISOString();
function utc(s){const n=Date.parse(s);assert(Number.isSafeInteger(n)&&iso(n)===s,'canonical UTC');return n}
async function read(p,pin,max){assert(HEX.test(pin),'external hash required');const st=await fs.lstat(p);assert(st.isFile()&&!st.isSymbolicLink()&&st.nlink===1&&st.size>0&&st.size<=max);const b=await fs.readFile(p);assert.equal(b.length,st.size);assert.equal(sha(b),pin,'digest mismatch '+path.basename(p));return b}
function git(root,...args){return execFileSync('git',['-C',root,...args],{encoding:'utf8',stdio:['ignore','pipe','pipe']}).trim()}
function source(root,expected){assert(REV.test(expected));assert.equal(git(root,'rev-parse','HEAD'),expected);git(root,'diff','--exit-code','HEAD','--','src','data','scripts/produce-checkpoints.mjs','.github','docs/research/Q-196','docs/research/Q-287','docs/research/Q-294','docs/research/Q-302')}
export function generation(now){assert(Number.isSafeInteger(now));const n=Math.floor(now/MIN)*MIN;return{asOf:iso(n),now:n,...schedule(n,RESERVE)}}
function safeExternal(root,p){const a=path.resolve(p);assert(a!==root&&!a.startsWith(root+path.sep),'separate candidate/output directory');return a}
export async function inspectActual({root,work,trust,trustPin,seedZip,appendZip,now}){
 // trust file is a caller-provided, independently authenticated descriptor.
 // It is explicitly not computed from the downloaded archive alongside it.
 const evidence=JSON.parse(await read(trust,trustPin,64*1024));
 assert.equal(evidence.schema,'q309-authenticated-input-v1');assert.equal(evidence.repository,'reiinf/living-mars');assert(Number.isSafeInteger(evidence.repositoryId)&&Number.isSafeInteger(evidence.workflowId));assert(REV.test(evidence.baseSha)&&HEX.test(evidence.trustDigest));assert(/^mars-shadow\/q294-[a-z0-9-]+$/.test(evidence.branch));assert.equal(evidence.branch,'mars-shadow/q294-'+evidence.series);
 const {x,source:src}=await reference(root,now),items=[];
 for(const [role,z] of [['seed',seedZip],['append',appendZip]]){
  const e=evidence[role];assert(Number.isSafeInteger(e.runId)&&e.runId>0&&Number.isSafeInteger(e.artifactId)&&e.artifactId>0&&REV.test(e.headSha));assert.equal(e.conclusion,'success');assert.equal(e.event,'push');assert.equal(e.runAttempt,1);
  assert(utc(e.startedUtc)<=utc(e.generatedUtc)&&utc(e.generatedUtc)<=utc(e.artifactCreatedUtc)&&utc(e.artifactCreatedUtc)<=utc(e.completedUtc)&&utc(e.completedUtc)<=now&&now<utc(e.expiresUtc),'future/uncompleted trusted artifact');
  const bytes=await read(z,e.zipSha256,4*1024*1024);assert.equal(bytes.length,e.zipBytes);const dir=path.join(work,role);execFileSync('python3',['-B',path.join(root,'docs/research/Q-294/shadow-archive.py'),z,dir],{stdio:['ignore','pipe','pipe']});
  const v=await inspectRaw({dir,proofFile:'proof.json',indexPin:e.manifestSha256,proofPin:e.proofSha256,x,source:src,now});
  const p=v.p;assert.equal(p.schema,'living-mars-checkpoint-shadow-v1');for(const k of ['repository','repositoryId','workflowId','branch','series','baseSha','trustDigest','compatEpoch'])assert.equal(p[k],evidence[k]);for(const k of ['runId','headSha','runAttempt','event','generatedUtc'])assert.equal(p[k],e[k]);assert.equal(Date.parse(p.startedUtc),utc(e.startedUtc));assert.equal(p.lastCompletedDay,e.day);assert.equal(p.workflowPath,'.github/workflows/checkpoint-proof-shadow.yml');assert(v.cps.size<=MAX_DAYS+1);
  items.push({dir,meta:e,...v});
 }
 const [seed,latest]=items;assert.equal(seed.p.mode,'cold-full-daily');assert.equal(seed.p.parent,null);assert.equal(latest.p.mode,'warm-suffix-daily');assert(latest.p.runId!==seed.p.runId&&utc(seed.meta.completedUtc)<utc(latest.meta.startedUtc)&&latest.m.lastCompletedDay>=seed.m.lastCompletedDay);
 assert.deepEqual(latest.p.parent,{runId:seed.meta.runId,artifactId:seed.meta.artifactId,artifactDigest:'sha256:'+seed.meta.zipSha256,manifestSha256:seed.meta.manifestSha256,day:seed.meta.day});
 for(const d of seed.p.history){assert.deepEqual(latest.p.history[d.day],d);assert((await fs.readFile(path.join(seed.dir,d.href))).equals(await fs.readFile(path.join(latest.dir,d.href))))}
 return {evidence,latest,seed,trustPin};
}
async function extendRaw({root,work,latest,now,exe}){
 const {x,source:src}=await reference(root,now),target=Math.floor((x.clock.modelAtUtc(now)-x.epoch)/DAY);assert(target>=latest.m.lastCompletedDay&&target<=MAX_DAYS,'raw target bound or future proof');
 // Bound daily recovery work to prevent surprise budget overruns; stale proofs
 // need owner-reviewed recovery, never use arbitrary future checkpoint.
 assert(target-latest.m.lastCompletedDay<=60,'elapsed raw suffix budget exceeded');
 const cache=path.join(work,'raw-cache'),raw=path.join(work,'raw'),sparse=path.join(work,'raw-sparse');await fs.mkdir(path.join(cache,'shards'),{recursive:true});await fs.mkdir(path.join(raw,'shards'),{recursive:true});await fs.copyFile(path.join(latest.dir,'index.json'),path.join(cache,'index.json'),1);
 for(const d of latest.m.shards)await fs.copyFile(path.join(latest.dir,d.href),path.join(cache,d.href),1);
 for(const d of latest.p.history)await fs.copyFile(path.join(latest.dir,d.href),path.join(raw,d.href),1);
 const result=await rawBuild({root,cache,asOf:iso(now),browserExecutable:exe});assert.equal(result.resetReason,null);assert.equal(result.startedFrom,target===latest.m.lastCompletedDay?null:latest.m.lastCompletedDay);assert.equal(result.steps,target-latest.m.lastCompletedDay);assert.equal(result.index.lastCompletedDay,target);
 const suffix=await replayDaily({root,now,exe,out:raw,prior:latest.cps.get(latest.m.lastCompletedDay),first:latest.m.lastCompletedDay+1,last:target,sparse:new Map(result.index.shards.map(s=>[s.day,s]))});assert.equal(suffix.steps,result.steps);const history=[...latest.p.history,...suffix.files];await rawStage({root,cache,out:sparse,browserExecutable:exe});
 const ib=await fs.readFile(path.join(sparse,'index.json'));await fs.writeFile(path.join(raw,'index.json'),ib,{flag:'wx'});
 for(const s of result.index.shards){assert.deepEqual(s,history[s.day]);assert((await fs.readFile(path.join(sparse,s.href))).equals(await fs.readFile(path.join(raw,s.href))))}
 const p={schema:'q309-local-raw-extension-v1',parentArtifact:latest.meta,sourceCommit:git(root,'rev-parse','HEAD'),generatedUtc:iso(now),lastCompletedDay:target,manifestSha256:sha(ib),producerSteps:result.steps,independentSteps:suffix.steps,history};
 const pb=json(p);await fs.writeFile(path.join(raw,'local-raw-proof.json'),pb,{flag:'wx'});const v=await inspectRaw({dir:raw,proofFile:'local-raw-proof.json',indexPin:p.manifestSha256,proofPin:sha(pb),x,source:src,now});
 for(const d of latest.p.history){assert.deepEqual(v.p.history[d.day],d);assert((await fs.readFile(path.join(latest.dir,d.href))).equals(await fs.readFile(path.join(raw,d.href))))}
 return {...v,dir:raw,sparse,receipt:p,proofSha256:sha(pb),indexSha256:sha(ib)};
}
async function copyPrevious({root,work,previous,priorPin,exe,raw,now}){
 // Manifest pin supplied independently (trusted previous producer receipt,
 // never the mutable site's manifest hash calculated by this caller).
 assert(HEX.test(priorPin));await read(path.join(previous,'manifest.json'),priorPin,768*1024);
 const x=await binding(root,exe);try{
 const old=loadPrevious(previous,x);await x.runtime.validate(old.cps);assert(old.generated<=now,'future previous edition');
 const tip=old.cps.at(-1),d=raw.m.lastCompletedDay,anchor=raw.cps.get(Math.min(tip.day,d));assert(anchor);assert(tip.day-Math.min(tip.day,d)<=60,'retained forecast bridge budget exceeded');
 await x.runtime.reset(anchor);const p=await x.runtime.checkpoint(tip.day);assert(same(p,tip),'retained forecast tip disagrees with durable raw ancestry');
 // Verify exact checkpoint sample vs prior archive at retained endpoint,
 // rather than treating raw frame as complete display sample.
 const cursor=old.byModel.get(x.epoch+tip.day*DAY);assert(cursor);const [s]=await x.runtime.sampleBatch([cursor.modelMs]);assert(same(s,cursor.s),'retained exact tip display mismatch');
 const dest=path.join(work,'presentation-cache');await fs.mkdir(path.join(dest,'chunks'),{recursive:true});await fs.mkdir(path.join(dest,'checkpoints'),{recursive:true});
 // Copy only referenced exact objects; reject path aliases/symlinks and
 // revalidate all copied content, not arbitrary stale cache files.
 for(const item of new Map([...old.m.tiers.flatMap(t=>t.chunks),...old.m.checkpoints].map(o=>[o.href,o])).values()){
  const b=await read(path.join(previous,item.href),item.sha256,768*1024);assert.equal(b.length,item.bytes);await fs.writeFile(path.join(dest,item.href),b,{flag:'wx'});
 }
 await fs.writeFile(path.join(dest,'manifest.json'),await read(path.join(previous,'manifest.json'),priorPin,768*1024),{flag:'wx'});const copied=loadPrevious(dest,x);assert(same(copied.m,old.m));
 return {old,cache:dest,tipDay:tip.day,rawToPriorTipSteps:tip.day-anchor.day};
 }finally{await x.runtime.close()}
}
export async function produce({root=ROOT,out,sourceCommit,trust,trustPin,seedZip,appendZip,previous,priorPin,clock=Date.now,controlledUtc,exe}){
 root=path.resolve(root);source(root,sourceCommit);assert.equal(process.versions.node,runtime.node);assert(exe&&path.isAbsolute(exe));assert.equal(execFileSync(exe,['--version'],{encoding:'utf8'}).trim(),'Google Chrome for Testing '+runtime.chrome);
 const wall=controlledUtc===undefined?clock():utc(controlledUtc);const plan=generation(wall),now=plan.now;
 out=safeExternal(root,out);previous=safeExternal(root,previous);const parent=path.dirname(out);await fs.mkdir(parent,{recursive:true});try{await fs.lstat(out);throw Error('output exists')}catch(e){if(e.code!=='ENOENT')throw e}
 const work=await fs.mkdtemp(path.join(parent,'.q309-'));try{
  const actual=await inspectActual({root,work,trust,trustPin,seedZip,appendZip,now});const raw=await extendRaw({root,work,latest:actual.latest,now,exe});
  const prior=await copyPrevious({root,work,previous,priorPin,exe,raw,now});
  const result=await presentationBuild({root,cache:prior.cache,asOf:plan.asOf,historyUtcMs:DAY,reserveUtcMs:RESERVE,cadenceUtcMs:MIN,publishedCheckpointDir:raw.sparse,browserExecutable:exe});
  assert.equal(result.stats.priorError,null);assert.equal(result.stats.publishedSeedStatus,'compatible');assert.equal(result.manifest.schedule.fixtureOverride,false);assert.equal(result.manifest.schedule.plannedEndUtc,plan.plannedEndUtc);
  // Current-first contract: current minute is an exact published cursor; no
  // interpolation or extra physical calculation in the browser. Forecast
  // records are internal and must still be gated by the reader's UTC cutoff.
  const snapshotDir=path.join(work,'presentation');const staged=await presentationStage({root,cache:prior.cache,out:snapshotDir,browserExecutable:exe});
  const x=await binding(root,exe);let comparisons=0,permanent=0,future=0,cursor;try{
   const next=loadPrevious(snapshotDir,x);cursor=next.byModel.get(x.clock.modelAtUtc(now));assert(cursor&&cursor.utcMs===now,'exact current cursor absent');assert.equal(next.m.coverage.endUtcMs,utc(plan.plannedEndUtc));
   for(const [t,r] of next.byModel){const old=prior.old.byModel.get(t);if(old){assert(same(r,old),'retained row changed');comparisons++}if(r.utcMs>now)future++}
   const archive=next.byTier.get('archive');for(let d=0;d<=raw.m.lastCompletedDay;d++){const p=next.byModel.get(x.epoch+d*DAY);assert(p&&archive.some(q=>q.modelMs===p.modelMs),'permanent daily missing');permanent++}
   assert.equal(comparisons,result.stats.reused);assert(future>0);
  }finally{await x.runtime.close()}
  // No raw solver shards are included in visitor presentation directory.
  const receipt={schema:'q309-local-producer-receipt-v1',status:'PASS',sourceCommit,mode:controlledUtc===undefined?'real-UTC':'controlled-UTC',observedUtc:iso(wall),plan,trustPin,actualLatest:actual.latest.meta,actualSeed:actual.seed.meta,actualHistoryPreserved:actual.latest.p.history.length,priorManifestSha256:priorPin,raw:{scope:'local only, not authentic Actions success',day:raw.m.lastCompletedDay,steps:raw.receipt.producerSteps,independentSteps:raw.receipt.independentSteps,indexSha256:raw.indexSha256,proofSha256:raw.proofSha256},presentation:{scope:'full producer presentation; future values hidden by viewer cutoff',manifestSha256:staged.manifestSHA,currentModelMs:cursor.modelMs,currentUtcMs:cursor.utcMs,permanentDailyRows:permanent,reusedRows:comparisons,internalFutureRows:future,rawToPriorTipSteps:prior.rawToPriorTipSteps,seedDay:result.stats.seedDay,tipDay:result.stats.tipDay,sampled:result.stats.sampled,computedThrough:result.stats.computedThrough,frames:result.stats.frames,chunksReused:result.stats.chunksReused,coverage:staged.coverage}};
  // Only fully verified candidate becomes visible locally. Work cache is not
  // trusted remotely merely because this file exists.
  await fs.writeFile(path.join(work,'receipt.json'),json(receipt),{flag:'wx'});await fs.rename(work,out);return receipt;
 }catch(e){await fs.rm(work,{recursive:true,force:true});throw e}
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url){
 const [out,sourceCommit,trust,trustPin,seedZip,appendZip,previous,priorPin,when='real']=process.argv.slice(2);assert.equal(process.argv.length,11,'usage producer OUT SOURCE_COMMIT TRUST_JSON TRUST_SHA SEED_ZIP APPEND_ZIP PRIOR_SNAPSHOT PRIOR_MANIFEST_SHA real|ISO');const r=await produce({out,sourceCommit,trust,trustPin,seedZip,appendZip,previous,priorPin,controlledUtc:when==='real'?undefined:when,exe:process.env.MARS_CHECKPOINT_CHROMIUM});console.log(JSON.stringify(r,null,2))
}
