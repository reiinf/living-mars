/** Q287 candidate, intentionally NOT active workflow. Prior trust derives from
 * authenticated Actions API + immutable artifact SHA + verified trust-code Git
 * lineage. No Pages URL is consulted for recovery. No API writes.
 */
import fs from 'node:fs/promises';
import path from 'node:path';
import {execFileSync} from 'node:child_process';
import {randomBytes} from 'node:crypto';
import {fileURLToPath} from 'node:url';
import {sha,build,stage} from '../../../scripts/produce-checkpoints.mjs';
import {reference,verifyIndex,runtime} from '../../../.github/checkpoints/policy.mjs';
import {replayDaily} from './daily.mjs';
const SELF=path.dirname(fileURLToPath(import.meta.url));
export const REPO='reiinf/living-mars', WORKFLOW='.github/workflows/checkpoint-pages.yml', BRANCH='main', SCHEMA='living-mars-checkpoint-proof-v1';
export const EVENT=new Set(['push','schedule','workflow_dispatch']), HEX=/^[0-9a-f]{64}$/, COMMIT=/^[0-9a-f]{40}$/;
const MAX_ZIP=96*1024*1024,MAX_TOTAL=256*1024*1024,MAX_PROOF=16*1024*1024,MAX_INDEX=128*1024,MAX_SHARD=65536;
const REST='https://api.github.com';
const must=(v,m)=>{if(!v)throw Error(m)};
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const utf8=b=>new TextDecoder('utf-8',{fatal:true}).decode(b),parse=b=>JSON.parse(utf8(b));
const str=o=>Buffer.from(JSON.stringify(o)+'\n');
const id=x=>Number.isSafeInteger(x)&&x>0;
const time=(x)=>{must(typeof x==='string'&&/^\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d(?:\.\d{3})?Z$/.test(x),'UTC timestamp');const n=Date.parse(x);must(Number.isSafeInteger(n)&&new Date(n).toISOString()===(x.includes('.')?x:x.slice(0,-1)+'.000Z'),'canonical timestamp');return n};
const artifactName=n=>SCHEMA+'-'+n;
const trustPaths=[WORKFLOW,'.github/checkpoints/policy.mjs','.github/checkpoints/site.mjs','.github/checkpoints/smoke.mjs','.github/checkpoints/runtime.json','.github/checkpoints/install-runtime.sh','.github/checkpoints/package.json','.github/checkpoints/package-lock.json','.github/checkpoints/publication.test.mjs','scripts/produce-checkpoints.mjs','src/checkpoint-cache.js','src/checkpoint-schema.js','docs/research/Q-287/proof.mjs','docs/research/Q-287/archive.py','docs/research/Q-287/daily.mjs','docs/research/Q-287/candidate-site.mjs','docs/research/Q-287/viewer-smoke.mjs'].sort();
function git(root,...args){return execFileSync('git',['-C',root,...args],{maxBuffer:24*1024*1024,stdio:['ignore','pipe','pipe']})}
export function localTrust(root,current,extra=[]){
 const paths=[...new Set([...trustPaths,...extra])].sort();
 must(COMMIT.test(current),'commit');
 must(git(root,'rev-parse','HEAD').toString().trim()===current,'wrong checkout HEAD');
 // Check every gate script and physics source against the committed tree; no mutable verifier.
 git(root,'diff','--exit-code','HEAD','--',...paths,'src','data');
 const digest=rev=>{
  must(COMMIT.test(rev),'commit');
  try{return sha(str(paths.map(p=>[p,sha(git(root,'show',rev+':'+p))])))}catch{return null}
 };
 const currentDigest=digest(current);must(HEX.test(currentDigest??''),'trusted recipe not committed');
 return {currentDigest,compatible:async rev=>{
  if(!COMMIT.test(rev))return false;
  try{git(root,'merge-base','--is-ancestor',rev,current)}catch{return false}
  return digest(rev)===currentDigest;
 }};
}
// Production ancestry is checked from authenticated GitHub commit/tree data,
// not a full Git history download. Current code is still hashed from local HEAD.
// Prior code blobs must match current trusted paths exactly.
export function remoteTrust(root,current,api,extra=[]){
 const paths=[...new Set([...trustPaths,...extra])].sort();
 const local=localTrust(root,current,extra);
 const currentBlobs=new Map(paths.map(p=>[p,git(root,'rev-parse',current+':'+p).toString().trim()]));
 return {currentDigest:local.currentDigest,compatible:async rev=>{
  if(!COMMIT.test(rev))return false;
  if(rev===current)return true;
  const compare=await api.json('/repos/'+REPO+'/compare/'+rev+'...'+current+'?per_page=1',{missing:true});
  if(!compare)return false;
  if(!['ahead','identical'].includes(compare.status)||compare.merge_base_commit?.sha!==rev||compare.base_commit?.sha!==rev)return false;
  const commit=await api.json('/repos/'+REPO+'/git/commits/'+rev,{missing:true});
  if(!commit)return false;
  must(commit.sha===rev&&COMMIT.test(commit.tree?.sha??''),'bad authenticated commit/tree identity');
  const tree=await api.json('/repos/'+REPO+'/git/trees/'+commit.tree.sha+'?recursive=1',{missing:true});
  if(!tree)return false;
  must(tree.sha===commit.tree.sha&&tree.truncated===false&&Array.isArray(tree.tree),'incomplete authenticated tree');
  const found=new Map();
  for(const entry of tree.tree){
   if(!currentBlobs.has(entry.path))continue;
   must(!found.has(entry.path),'duplicate authenticated trust path');
   found.set(entry.path,entry.type==='blob'&&['100644','100755'].includes(entry.mode)?entry.sha:null);
  }
  return paths.every(p=>found.get(p)===currentBlobs.get(p));
 }};
}
async function body(r,limit){
 const enc=r.headers.get('content-encoding');
 if(!enc||enc==='identity'){
  const n=Number(r.headers.get('content-length')??0);must(Number.isSafeInteger(n)&&n>=0&&n<=limit,'HTTP size budget');
 }
 const bufs=[];let n=0;must(r.body,'empty HTTP body');
 for await(const b of r.body){n+=b.length;must(n<=limit,'HTTP decoded size budget');bufs.push(b)}
 return Buffer.concat(bufs,n);
}
export function apiClient({token,fetcher=globalThis.fetch}){
 must(typeof token==='string'&&token.length>0,'Actions read token required');
 const headers={Accept:'application/vnd.github+json',Authorization:'Bearer '+token,'X-GitHub-Api-Version':'2022-11-28'};
 const get=async rel=>{
  must(rel.startsWith('/repos/'+REPO+'/')&&(!rel.includes('..')||/^\/repos\/reiinf\/living-mars\/compare\/[a-f0-9]{40}\.\.\.[a-f0-9]{40}\?per_page=1$/.test(rel)),'API route');
  return fetcher(REST+rel,{headers,redirect:'manual',cache:'no-store',signal:AbortSignal.timeout(30000)});
 };
 const json=async(rel,{missing=false}={})=>{
  const r=await get(rel);
  if(missing&&(r.status===404||r.status===410))return null;
  must(r.ok,'Actions API failure '+r.status);return parse(await body(r,8*1024*1024));
 };
 const download=async a=>{
  const rel='/repos/'+REPO+'/actions/artifacts/'+a.id+'/zip',r=await get(rel);
  if(r.status===404||r.status===410)return null;
  let zip;
  if(r.status===302){
   const u=new URL(r.headers.get('location')??'');
   const allowed=['.blob.core.windows.net','.actions.githubusercontent.com','.githubusercontent.com'];
   must(u.protocol==='https:'&&!u.username&&!u.password&&!u.port&&allowed.some(s=>u.hostname.endsWith(s)),'unsafe artifact download redirect');
   // The signed URL is used exactly once, **without** bearer or API headers.
   const rr=await fetcher(u.href,{redirect:'manual',cache:'no-store',signal:AbortSignal.timeout(60000)});
   if(rr.status===404||rr.status===410)return null;
   must(rr.ok,'artifact download failure '+rr.status);zip=await body(rr,Math.min(MAX_ZIP,a.size_in_bytes));
  }else{must(r.ok,'artifact API download failure '+r.status);zip=await body(r,Math.min(MAX_ZIP,a.size_in_bytes))}
  must(zip.length===a.size_in_bytes,'artifact ZIP size mismatch');
  must('sha256:'+sha(zip)===a.digest,'artifact ZIP digest mismatch');
  return zip;
 };
 return {json,download};
}
const repoRoute='/repos/'+REPO;
function baseRun(r,ctx){
 return r&&id(r.id)&&r.workflow_id===ctx.workflowId&&r.path===WORKFLOW&&r.head_branch===BRANCH&&
  r.repository?.id===ctx.repoId&&r.repository?.full_name===REPO&&r.head_repository?.id===ctx.repoId&&r.head_repository?.full_name===REPO&&
  EVENT.has(r.event)&&COMMIT.test(r.head_sha??'')&&r.run_attempt===1;
}
export async function actionsContext(root,api,env=process.env,now=Date.now(),extra=[]){
 must(env.GITHUB_REPOSITORY===REPO&&env.GITHUB_REF==='refs/heads/main'&&env.GITHUB_WORKFLOW_REF===REPO+'/'+WORKFLOW+'@refs/heads/main'&&env.GITHUB_RUN_ATTEMPT==='1','not canonical Actions invocation');
 const runId=Number(env.GITHUB_RUN_ID);must(id(runId)&&COMMIT.test(env.GITHUB_SHA??'')&&EVENT.has(env.GITHUB_EVENT_NAME),'invalid Actions context');
 const r=await api.json(repoRoute+'/actions/runs/'+runId),w=await api.json(repoRoute+'/actions/workflows/checkpoint-pages.yml');
 must(id(w.id)&&w.path===WORKFLOW&&w.state==='active','wrong workflow API identity');
 const ctx={runId,workflowId:w.id,repoId:r.repository?.id,headSha:env.GITHUB_SHA,event:env.GITHUB_EVENT_NAME,createdUtc:r.created_at,startedUtc:r.run_started_at};
 must(id(ctx.repoId)&&baseRun(r,ctx)&&r.id===runId&&r.head_sha===ctx.headSha&&r.event===ctx.event&&r.status==='in_progress','wrong current run identity');
 must(time(ctx.createdUtc)<=time(ctx.startedUtc)&&time(ctx.startedUtc)<=now,'current run time');
 const trust=remoteTrust(root,ctx.headSha,api,extra);
 // This research code must never be treated as activated when the active
 // committed workflow still invokes the old site.mjs.
 const active=git(root,'show',ctx.headSha+':'+WORKFLOW).toString('utf8');
 must(extra.length?active.includes('Q325_MODE')&&active.includes(SCHEMA)&&active.includes('q325-warm-producer.mjs'):active.includes('docs/research/Q-287/candidate-site.mjs')&&active.includes('docs/research/Q-287/viewer-smoke.mjs')&&active.includes(SCHEMA),'candidate recipe not enabled');
 return {...ctx,trust};
}
function artifactShape(a,r,ctx){
 must(a&&id(a.id)&&a.name===artifactName(r.id),'artifact identity/name');
 must(a.expired===false,'artifact expired');
 must(Number.isSafeInteger(a.size_in_bytes)&&a.size_in_bytes>0&&a.size_in_bytes<=MAX_ZIP,'artifact size');
 must(/^sha256:[0-9a-f]{64}$/.test(a.digest??''),'artifact missing verified digest');
 const b=a.workflow_run;
 must(b&&b.id===r.id&&b.repository_id===ctx.repoId&&b.head_repository_id===ctx.repoId&&b.head_branch===BRANCH&&b.head_sha===r.head_sha,'artifact run ownership');
 const created=time(a.created_at),expires=time(a.expires_at);
 must(created>=time(r.run_started_at)&&created<=time(r.updated_at)&&expires>created,'artifact creation time');
}
function successfulPrior(r,ctx,now){
 return baseRun(r,ctx)&&r.id!==ctx.runId&&r.status==='completed'&&r.conclusion==='success'&&
  time(r.created_at)<=time(r.run_started_at)&&time(r.run_started_at)<time(ctx.startedUtc)&&time(r.updated_at)>=time(r.run_started_at)&&time(r.updated_at)<=time(ctx.startedUtc)&&time(r.updated_at)<=now;
}
export async function findPrior({api,ctx,now}){
 must(time(ctx.startedUtc)<=now,'current run starts in future');
 const listing=await api.json(repoRoute+'/actions/workflows/'+ctx.workflowId+'/runs?branch=main&status=success&per_page=50');
 must(Array.isArray(listing.workflow_runs)&&listing.workflow_runs.length<=50,'invalid run listing');
 const seen=new Set(),sorted=[];
 for(const r of listing.workflow_runs){
  must(!seen.has(r.id),'duplicate listed run');seen.add(r.id);
  if(successfulPrior(r,ctx,now))sorted.push(r);
 }
 sorted.sort((a,b)=>time(b.run_started_at)-time(a.run_started_at)||b.id-a.id);
 for(const candidate of sorted){
  if(!await ctx.trust.compatible(candidate.head_sha))continue;
  const r=await api.json(repoRoute+'/actions/runs/'+candidate.id,{missing:true});
  if(!r)continue;
  must(successfulPrior(r,ctx,now)&&r.id===candidate.id&&r.head_sha===candidate.head_sha&&r.run_started_at===candidate.run_started_at&&r.updated_at===candidate.updated_at,'run changed between listing and detail');
  const list=await api.json(repoRoute+'/actions/runs/'+r.id+'/artifacts?name='+artifactName(r.id)+'&per_page=100',{missing:true});
  if(!list)continue;
  must(Array.isArray(list.artifacts)&&Number.isSafeInteger(list.total_count)&&list.total_count===list.artifacts.length&&list.artifacts.length<=100,'incomplete artifact list');
  const matches=list.artifacts.filter(a=>a.name===artifactName(r.id));
  must(matches.length<=1,'duplicate proof artifact');
  if(matches.length===0||matches[0].expired===true)continue;
  const a=matches[0];artifactShape(a,r,ctx);
  if(time(a.expires_at)<=now)continue;
  const latest=await api.json(repoRoute+'/actions/artifacts/'+a.id,{missing:true});
  if(!latest||latest.expired===true)continue;
  artifactShape(latest,r,ctx);
  must(['id','digest','size_in_bytes','created_at','expires_at'].every(k=>latest[k]===a[k]),'artifact metadata changed');
  const zip=await api.download(latest);
  if(zip===null)continue;
  must(Buffer.isBuffer(zip)&&zip.length===latest.size_in_bytes&&'sha256:'+sha(zip)===latest.digest,'artifact bytes not bound to authenticated metadata');
  return {r,a:latest,zip};
 }
 return null;
}
async function read(p,max){const st=await fs.lstat(p);must(st.isFile()&&!st.isSymbolicLink()&&st.nlink===1&&st.size>0&&st.size<=max,'invalid artifact leaf');const b=await fs.readFile(p);must(b.length===st.size,'artifact leaf changed');return b}
function descriptor(s,day){
 return s&&s.day===day&&HEX.test(s.sha256??'')&&s.href==='shards/'+day+'-'+s.sha256+'.json'&&Number.isSafeInteger(s.bytes)&&s.bytes>0&&s.bytes<=MAX_SHARD;
}
function identityCompatible(m,x,source){
 return m&&m.schema==='living-mars-checkpoints-v1'&&m.worldSha256===x.binding.worldSha256&&m.clockSha256===x.binding.clockSha256&&m.engineSha256===x.binding.engineSha256&&eq(m.engineFiles,x.binding.engineFiles)&&m.mathSha256===source.mathSha256&&m.producerRuntime==='Chromium '+runtime.chrome&&m.shards?.[0]?.sha256===source.shards[0].sha256;
}
async function inspectProof({dir,r,a,ctx,root,now,combined=false}){
 const {x,source}=await reference(root,now);
 const proof=parse(await read(path.join(dir,'proof.json'),MAX_PROOF)),ib=await read(path.join(dir,'index.json'),MAX_INDEX),m=parse(ib);
 must(proof?.schema===SCHEMA&&proof.repository===REPO&&proof.repositoryId===ctx.repoId&&proof.workflowId===ctx.workflowId&&proof.workflowPath===WORKFLOW&&proof.branch===BRANCH&&proof.runId===r.id&&proof.runAttempt===1&&proof.headSha===r.head_sha&&proof.event===r.event&&proof.startedUtc===r.run_started_at&&proof.trustDigest===ctx.trust.currentDigest,'proof metadata not bound to selected run');
 must(['cold-full-daily','warm-suffix-daily'].includes(proof.mode)&&proof.manifestSha256===sha(ib)&&proof.generatedUtc===m.generatedUtc&&proof.lastCompletedDay===m.lastCompletedDay,'proof manifest pin or fields mismatch');
 if(proof.mode==='cold-full-daily')must(proof.parent===null,'cold proof may not name a parent');
 else{
  const p=proof.parent;
  must(p&&id(p.runId)&&p.runId!==r.id&&id(p.artifactId)&&/^sha256:[0-9a-f]{64}$/.test(p.artifactDigest??'')&&HEX.test(p.manifestSha256??'')&&Number.isSafeInteger(p.day)&&p.day>=0&&p.day<=m.lastCompletedDay,'invalid warm proof lineage');
 }
 const stamp=time(m.generatedUtc);
 must(stamp>=time(r.run_started_at)&&stamp<=time(a.created_at)&&stamp<=now,'future/stale proof timestamp');
 // New physics/clock/runtime/genesis deliberately requires cold full replay,
 // not old physical values. The zip and manifest pin were already checked.
 if(!identityCompatible(m,x,source))return {status:'cold',reason:'previous proof incompatible canonical identity'};
 verifyIndex(m,x,source,now);
 const history=proof.history;
 must(Array.isArray(history)&&history.length===m.lastCompletedDay+1,'incomplete daily path history');
 const actual=await fs.readdir(path.join(dir,'shards'));
 must(actual.length===history.length,'extra or missing artifact shard');
 must(eq((await fs.readdir(dir)).sort(),combined?['index.json','presentation','proof.json','shards']:['index.json','proof.json','shards']),'extra proof files');
 if(combined)must(HEX.test(proof.presentationManifestSha256??'')&&sha(await read(path.join(dir,'presentation/manifest.json'),768*1024))===proof.presentationManifestSha256,'presentation manifest pin mismatch');
 let bytes=ib.length;const byDay=new Map(),seen=new Set();
 for(const [day,s] of history.entries()){
  must(descriptor(s,day)&&!seen.has(s.href),'unsafe/history descriptor');seen.add(s.href);
  const b=await read(path.join(dir,s.href),MAX_SHARD);must(b.length===s.bytes&&sha(b)===s.sha256,'prior shard pin mismatch');
  const cp=parse(b);must(cp.day===day,'prior payload day');x.createWorld(x.spec,{checkpoint:cp});
  bytes+=b.length;must(bytes<=MAX_TOTAL,'history byte budget');byDay.set(day,s);
 }
 for(const s of m.shards)must(eq(s,byDay.get(s.day)),'manifest and history mismatch');
 must(actual.every(s=>seen.has('shards/'+s)),'extra shard paths');
 return {status:'warm',dir,proof,index:m,indexBytes:ib,history,day:m.lastCompletedDay,manifestSha:sha(ib),artifactId:a.id,artifactDigest:a.digest,runId:r.id};
}
export async function restoreTrusted({api,ctx,root,now,work,combined=false}){
 const pick=await findPrior({api,ctx,now});
 if(!pick)return {status:'cold',reason:'no retained compatible successful verified proof'};
 const zipPath=path.join(work,'prior.zip'),dir=path.join(work,'prior');
 await fs.writeFile(zipPath,pick.zip,{flag:'wx'});
 execFileSync('python3',[path.join(SELF,'archive.py'),zipPath,dir,...(combined?['--presentation']:[])],{maxBuffer:1024*1024,stdio:['ignore','pipe','pipe']});
 return inspectProof({dir,r:pick.r,a:pick.a,ctx,root,now,combined});
}
async function copy(src,dst){await fs.copyFile(src,dst,1)}
async function absent(p){try{await fs.lstat(p);throw Error('destination exists')}catch(e){if(e.code!=='ENOENT')throw e}}
export async function buildCheckpointCandidate({root,out,ctx,api,asOf,exe,beforeFinalize=()=>{},requireMode=null,combined=false,preparePresentation=null}){
 root=await fs.realpath(root);out=path.resolve(out);
 must(process.versions.node===runtime.node,'unexpected Node version');
 must(exe&&path.isAbsolute(exe)&&execFileSync(exe,['--version'],{encoding:'utf8'}).trim()==='Google Chrome for Testing '+runtime.chrome,'unexpected Chrome version');
 const parent=await fs.realpath(path.dirname(out));must(parent!==root&&!parent.startsWith(root+path.sep),'separate candidate directory required');
 await absent(out);const now=time(asOf);must(new Date(now).toISOString()===asOf&&time(ctx.startedUtc)<=now,'stale generation before current run');
 must(HEX.test(ctx.trust.currentDigest??'')&&ctx.runId&&id(ctx.workflowId)&&id(ctx.repoId)&&COMMIT.test(ctx.headSha)&&EVENT.has(ctx.event),'missing trusted context');
 const work=await fs.mkdtemp(path.join(parent,'.q287-'));
 try{
  const prev=await restoreTrusted({api,ctx,root,now,work,combined});
  must(requireMode===null||prev.status===requireMode,'requested checkpoint mode unavailable; no implicit cold fallback: '+(prev.reason??prev.status));
  const cache=path.join(work,'cache'),bundle=path.join(work,'bundle'),proofDir=path.join(bundle,'proof'),checkDir=path.join(bundle,'checkpoints');
  await fs.mkdir(bundle);await fs.mkdir(proofDir);await fs.mkdir(path.join(proofDir,'shards'));
  let prior=null,history=[];
  if(prev.status==='warm'){
   await fs.mkdir(cache);await fs.mkdir(path.join(cache,'shards'));
   await fs.writeFile(path.join(cache,'index.json'),prev.indexBytes,{flag:'wx'});
   for(const s of prev.index.shards)await copy(path.join(prev.dir,s.href),path.join(cache,s.href));
   for(const s of prev.history)await copy(path.join(prev.dir,s.href),path.join(proofDir,s.href));
   history=prev.history.slice();prior=parse(await read(path.join(prev.dir,prev.history.at(-1).href),MAX_SHARD));
  }
  const b=await build({root,cache,asOf,browserExecutable:exe,requiredPrevious:prev.status==='warm'?{day:prev.day,tipSha:prev.index.shards.at(-1).sha256,manifestSha:prev.manifestSha}:null});
  if(prev.status==='warm')must(b.resetReason===null&&b.index.lastCompletedDay>=prev.day,'warm producer rejected / regressed');
  const {x,source}=await reference(root,now);verifyIndex(b.index,x,source,now);
  if(prev.status==='warm')must(b.steps===b.index.lastCompletedDay-prev.day,'raw suffix work mismatch');
  const sparse=new Map(b.index.shards.map(s=>[s.day,s]));
  const replay=await replayDaily({root,now,exe,out:proofDir,prior,first:prior===null?0:prior.day+1,last:b.index.lastCompletedDay,sparse});
  history.push(...replay.files);
  must(history.length===b.index.lastCompletedDay+1,'missing daily route');
  must(history.every((s,i)=>descriptor(s,i)),'new history descriptor');
  await stage({root,cache,out:checkDir,browserExecutable:exe});
  const ib=await read(path.join(checkDir,'index.json'),MAX_INDEX);
  for(const s of b.index.shards){
   must(eq(s,history[s.day]),'historic sparse descriptor rewritten');
   const a=await read(path.join(proofDir,s.href),MAX_SHARD),c=await read(path.join(checkDir,s.href),MAX_SHARD);
   must(a.equals(c),'independent daily replay differs from staged checkpoint');
  }
  let bytes=ib.length;
  for(const s of history){
   bytes+=s.bytes;must(bytes<=MAX_TOTAL,'durable history budget; no drop allowed');
   const dest=path.join(checkDir,s.href);
   if(!sparse.has(s.day))await copy(path.join(proofDir,s.href),dest);
  }
  const proof={schema:SCHEMA,repository:REPO,repositoryId:ctx.repoId,workflowId:ctx.workflowId,workflowPath:WORKFLOW,branch:BRANCH,runId:ctx.runId,runAttempt:1,headSha:ctx.headSha,event:ctx.event,startedUtc:ctx.startedUtc,trustDigest:ctx.trust.currentDigest,generatedUtc:b.index.generatedUtc,lastCompletedDay:b.index.lastCompletedDay,manifestSha256:sha(ib),mode:prev.status==='warm'?'warm-suffix-daily':'cold-full-daily',parent:prev.status==='warm'?{runId:prev.runId,artifactId:prev.artifactId,artifactDigest:prev.artifactDigest,manifestSha256:prev.manifestSha,day:prev.day}:null,history};
  if(combined){must(typeof preparePresentation==='function','presentation callback required');const m=await preparePresentation({bundle,proofDir,checkDir,prev,proof});must(HEX.test(m),'presentation manifest pin required');proof.presentationManifestSha256=m;}
  const pb=str(proof);must(pb.length<=MAX_PROOF&&bytes+pb.length<=MAX_TOTAL,'proof size budget');
  await fs.writeFile(path.join(proofDir,'index.json'),ib,{flag:'wx'});
  await fs.writeFile(path.join(proofDir,'proof.json'),pb,{flag:'wx'});
  await beforeFinalize({bundle,proof});
  await absent(out);await fs.rename(bundle,out);
  return {runId:ctx.runId,mode:proof.mode,generatedUtc:b.index.generatedUtc,world:b.index.worldSha256,lastCompletedDay:b.index.lastCompletedDay,manifestSha:proof.manifestSha256,proofSha:sha(pb),archivePaths:history.length,historyBytes:bytes,proofBytes:pb.length,producerSteps:b.steps,independentSteps:replay.steps,newPaths:replay.files.length,prior:proof.parent,coldReason:prev.status==='cold'?prev.reason:null};
 }finally{await fs.rm(work,{recursive:true,force:true})}
}
