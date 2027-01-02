/** Authenticated Actions checkpoint continuation. CLI never accepts simulated UTC.
 * The exported computation entry is also used by the local exact cold oracle.
 */
import fs from 'node:fs/promises';
import path from 'node:path';
import assert from 'node:assert/strict';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {sha} from '../../../scripts/produce-checkpoints.mjs';
import {apiClient,actionsContext,buildCheckpointCandidate,REPO,SCHEMA} from '../Q-287/proof.mjs';
import {reference,verifyIndex} from '../../../.github/checkpoints/policy.mjs';
import {binding,build,stage,loadPrevious,schedule,DAY} from '../Q-196/producer.mjs';
const MIN=60000,RESERVE=6*3600000,MAX=16*1024*1024;
const buf=x=>Buffer.from(JSON.stringify(x)+'\n'),parse=b=>JSON.parse(b);
export const trustedPaths=['docs/research/Q-318/q325-warm-producer.mjs','docs/research/Q-196/producer.mjs','docs/research/Q-196/chromium.mjs','docs/research/Q-204/produce.mjs','docs/research/Q-319/run-production.sh','docs/research/Q-318/build-runtime.sh','docs/research/Q-318/stage-preview.py'];
async function file(p){return fs.readFile(p)}
async function snapshot(dir,x){const m=loadPrevious(dir,x);await x.runtime.validate(m.cps);return m}
async function publicContinuity(root,raw,proof,now){
 const {x,source}=await reference(root,now);
 async function get(name,max){
  const u='https://reiinf.github.io/living-mars/data/checkpoints/'+name;
  const r=await fetch(u,{redirect:'error',cache:'no-store',signal:AbortSignal.timeout(15000)});assert(r.ok,'public checkpoint unavailable');
  const chunks=[];let n=0;for await(const b of r.body){n+=b.length;assert(n<=max);chunks.push(b)}return Buffer.concat(chunks)
 }
 const b=await get('index.json',131072),index=parse(b);verifyIndex(index,x,source,now);
 for(const d of index.shards){assert.deepEqual(d,proof.history[d.day]);assert((await get(d.href,65536)).equals(await file(path.join(raw,d.href))))}
 return sha(b)
}
export async function checkpointProduction({root,out,ctx,api,asOf,exe,mode,checkPublic=publicContinuity}){
 assert(['seed','warm'].includes(mode));root=path.resolve(root);out=path.resolve(out);
 assert(out!==root&&!out.startsWith(root+path.sep));await fs.mkdir(out);
 const now=Date.parse(asOf),plan=schedule(now,RESERVE),candidate=path.join(out,'candidate');
 const base=await reference(root,now);assert(mode!=='seed'||Math.floor((base.x.clock.modelAtUtc(now)-base.x.epoch)/DAY)<=2000,'review cold-build cap');
 let pStats,staged,current,daily=0,future=0,publicSHA;
 const rawResult=await buildCheckpointCandidate({
  root,out:candidate,ctx,api,asOf,exe,requireMode:mode==='seed'?'cold':'warm',combined:true,
  preparePresentation:async({proofDir,checkDir,prev,proof})=>{
   const cache=path.join(out,'presentation-cache'),fresh=path.join(proofDir,'presentation');let preserved=null;
   if(prev.status==='warm'){
    const old=path.join(prev.dir,'presentation'),q=await binding(root,exe);
    try{const v=await snapshot(old,q);preserved=v.byModel;assert.equal(v.m.generatedUtc,prev.index.generatedUtc);assert.equal(sha(await file(path.join(old,'manifest.json'))),prev.proof.presentationManifestSha256)}
    finally{await q.runtime.close()}
    await fs.cp(old,cache,{recursive:true,errorOnExist:true,force:false});
   }
   pStats=(await build({root,cache,asOf,historyUtcMs:DAY,reserveUtcMs:RESERVE,cadenceUtcMs:MIN,
    publishedCheckpointDir:checkDir,browserExecutable:exe,requirePrevious:prev.status==='warm',minimumSeedDay:prev.status==='warm'?prev.day:0})).stats;
   assert.equal(pStats.priorError,null);assert.equal(pStats.publishedSeedStatus,'compatible');
   staged=await stage({root,cache,out:fresh,browserExecutable:exe});
   const q=await binding(root,exe);try{
    const v=await snapshot(fresh,q);
    const reused=[];
    if(preserved)for(const [t,row] of v.byModel){const earlier=preserved.get(t);if(earlier){assert.deepEqual(row,earlier,'retained presentation row changed');reused.push(t)}}
    assert.equal(reused.length,pStats.reused);
    proof.reusedPresentationModelMs=reused.sort((a,b)=>a-b);
    assert.equal(v.m.schedule.fixtureOverride,false);assert.equal(v.m.schedule.plannedEndUtc,plan.plannedEndUtc);
    current=v.byModel.get(q.clock.modelAtUtc(now));assert(current&&current.utcMs===now);
    assert.equal(v.m.coverage.endUtcMs,Date.parse(plan.plannedEndUtc));
    const archive=new Set(v.byTier.get('archive').map(z=>z.modelMs));for(let d=0;d<=proof.lastCompletedDay;d++){assert(archive.has(q.epoch+d*DAY));daily++}
    for(const z of v.byModel.values())if(z.utcMs>now)future++;assert(future>0);
    // Compare all elapsed old and new daily rows using independent proved daily states.
    // These are isolated one-step projection reads, not a genesis-to-tip replay.
    // On warm runs old samples are authenticated; compare only the new suffix.
    const first=prev.status==='warm'?prev.day+1:0;
    for(let d=first;d<=proof.lastCompletedDay;d++){
     const cp=parse(await file(path.join(proofDir,proof.history[d].href)));
     await q.runtime.reset(cp);const t=q.epoch+d*DAY;assert.deepEqual((await q.runtime.sampleBatch([t]))[0],v.byModel.get(t).s)
    }
   }finally{await q.runtime.close()}
   return staged.manifestSHA
  },
  beforeFinalize:async({bundle,proof})=>{publicSHA=await checkPublic(root,path.join(bundle,'proof'),proof,now)}
 });
 const raw=path.join(out,'raw');await fs.rename(path.join(candidate,'proof'),raw);
 const presentation=path.join(out,'presentation');await fs.cp(path.join(raw,'presentation'),presentation,{recursive:true,errorOnExist:true,force:false});
 const proof=parse(await file(path.join(raw,'proof.json'))),ib=await file(path.join(raw,'index.json')),index=parse(ib),sparse=path.join(out,'raw-sparse');
 await fs.mkdir(path.join(sparse,'shards'),{recursive:true});await fs.writeFile(path.join(sparse,'index.json'),ib,{flag:'wx'});
 for(const d of index.shards)await fs.copyFile(path.join(raw,d.href),path.join(sparse,d.href),1);
 const receipt={schema:'q325-producer-receipt-v1',status:'PASS',sourceCommit:ctx.headSha,mode:rawResult.mode,
  plan:{now,asOf,...plan},raw:{day:rawResult.lastCompletedDay,steps:rawResult.producerSteps,independentSteps:rawResult.independentSteps,indexSha256:rawResult.manifestSha,proofSha256:rawResult.proofSha,observedPublicIndexSHA:publicSHA,parent:proof.parent},
  presentation:{manifestSha256:staged.manifestSHA,currentModelMs:current.modelMs,currentUtcMs:current.utcMs,permanentDailyRows:daily,internalFutureRows:future,coverage:staged.coverage,frames:pStats.frames,sampled:pStats.sampled,reused:pStats.reused,seedDay:pStats.seedDay,genesisDailyComparisons:mode==='seed'?daily:0,dailySuffixComparisons:mode==='seed'?daily:daily-(proof.parent.day+1)}};
 await fs.writeFile(path.join(out,'receipt.json'),buf(receipt),{flag:'wx'});return receipt
}
async function checkBudget(api,dir,now){
 // Upload cap uses uncompressed leaf bytes, conservatively bounding storage.
 let n=0;async function walk(d){for(const e of await fs.readdir(d,{withFileTypes:true})){const p=path.join(d,e.name);if(e.isDirectory())await walk(p);else{assert(e.isFile());n+=(await fs.stat(p)).size}}}
 await walk(dir);assert(n<=MAX,'checkpoint artifact review cap');
 let retained=0,seen=new Set();for(let i=1;i<=10;i++){
  const m=await api.json('/repos/'+REPO+'/actions/artifacts?per_page=100&page='+i);
  assert(Array.isArray(m.artifacts)&&m.artifacts.length<=100);
  for(const a of m.artifacts){assert(!seen.has(a.id),'duplicate paginated artifact');seen.add(a.id);if(a.name.startsWith(SCHEMA+'-')&&!a.expired&&Date.parse(a.expires_at)>now){assert(Number.isSafeInteger(a.size_in_bytes)&&a.size_in_bytes>0);retained+=a.size_in_bytes}}
  if(m.artifacts.length<100){assert(retained+n<=96*1024*1024,'checkpoint artifact storage budget; review required');return}
 }throw Error('artifact inventory exceeded review window')
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url){
 assert.equal(process.env.GITHUB_ACTIONS,'true');assert.equal(process.argv.length,4);
 const [root,out]=process.argv.slice(2),exe=process.env.MARS_CHECKPOINT_CHROMIUM,mode=process.env.Q325_MODE;
 const api=apiClient({token:process.env.GH_TOKEN}),ctx=await actionsContext(root,api,process.env,Date.now(),trustedPaths);
 assert.equal(ctx.headSha,process.env.Q318_SOURCE_COMMIT);
 const asOf=new Date(Math.floor(Date.now()/MIN)*MIN).toISOString();
 const r=await checkpointProduction({root,out,ctx,api,asOf,exe,mode});
 if(process.env.Q325_SAVE==='true')await checkBudget(api,path.join(out,'raw'),Date.now());
 console.log(JSON.stringify(r,null,2))
}
