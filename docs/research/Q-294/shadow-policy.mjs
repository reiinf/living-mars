/** Branch-only shadow policy; no writes to API, main, Pages or workflow settings. */
import fs from 'node:fs/promises';
import {execFileSync} from 'node:child_process';
import path from 'node:path';
import {createHash} from 'node:crypto';
export const REPO='reiinf/living-mars', WORKFLOW='.github/workflows/checkpoint-proof-shadow.yml', LIVE='.github/workflows/checkpoint-pages.yml';
export const REQUEST='docs/research/Q-294/shadow-request.json', EXAMPLE='docs/research/Q-294/shadow.example.yml', PREFIX='mars-shadow/q294-';
export const REQUEST_SCHEMA='living-mars-shadow-request-v1', OPERATIONS=new Set(['seed','append','skip','incompatible','cancel-probe','missing']);
const HEX=/^[0-9a-f]{40}$/,SERIES=/^[a-z][a-z0-9-]{0,15}$/;
const route='/repos/'+REPO;
export const EXPECTED_LIVE_SHA='4842119ce5dbf0f8bb050f26c4fb505c9533347385518a5decbf360d7a16f500';
const must=(v,m)=>{if(!v)throw Error(m)};
const id=x=>Number.isSafeInteger(x)&&x>0;
const time=x=>{must(typeof x==='string'&&/^\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d(?:\.\d{3})?Z$/.test(x),'UTC timestamp');const n=Date.parse(x);must(Number.isSafeInteger(n)&&new Date(n).toISOString()===(x.includes('.')?x:x.slice(0,-1)+'.000Z'),'canonical timestamp');return n};
const git=(root,...a)=>execFileSync('git',['-C',root,...a],{maxBuffer:24*1024*1024,stdio:['ignore','pipe','pipe']});
export function validateShadowContext(ctx){
 must(ctx&&SERIES.test(ctx.series??'')&&ctx.branch===PREFIX+ctx.series&&HEX.test(ctx.baseSha??'')&&[1,2].includes(ctx.compatEpoch)&&OPERATIONS.has(ctx.operation)&&Number.isSafeInteger(ctx.sequence)&&ctx.sequence>=1&&ctx.sequence<=8&&ctx.event==='push','invalid isolated shadow scope');
 must((['seed','missing'].includes(ctx.operation))===(ctx.sequence===1),'seed/missing must be first and only first operation');
 if(ctx.operation==='incompatible')must(ctx.compatEpoch===2,'compatibility probe requires explicit epoch 2');
 return ctx;
}
export async function readRequest(root,head,ref){
 must(HEX.test(head??'')&&git(root,'rev-parse','HEAD').toString().trim()===head,'wrong checkout HEAD');
 const committed=git(root,'show',head+':'+REQUEST);must(committed.length>0&&committed.length<=1024,'request size');
 const disk=await fs.readFile(path.join(root,REQUEST));must(committed.equals(disk),'mutable shadow request');
 const text=new TextDecoder('utf-8',{fatal:true}).decode(committed),q=JSON.parse(text);
 must(q&&Object.keys(q).sort().join(',')==='baseSha,compatEpoch,operation,schema,sequence,series'&&q.schema===REQUEST_SCHEMA,'unexpected shadow request fields');
 for(const k of Object.keys(q))must((text.match(new RegExp('"'+k+'"\\s*:','g'))??[]).length===1,'duplicate shadow request key');
 const ctx=validateShadowContext({series:q.series,branch:PREFIX+q.series,baseSha:q.baseSha,operation:q.operation,compatEpoch:q.compatEpoch,sequence:q.sequence,event:'push'});
 must(ref==='refs/heads/'+ctx.branch,'request not bound to isolated branch');
 return ctx;
}
const comparePath=(base,head)=>route+'/compare/'+base+'...'+head+'?per_page=1';
function ancestor(c,base,head){
 must(c&&['ahead','identical'].includes(c.status)&&c.base_commit?.sha===base&&c.merge_base_commit?.sha===base&&Number.isSafeInteger(c.ahead_by)&&c.ahead_by>=0&&c.behind_by===0,'not confirmed ancestor');
 if(base===head)must(c.status==='identical'&&c.ahead_by===0,'bad identical comparison');
 else must(c.status==='ahead'&&c.ahead_by>0,'bad distinct ancestry');
}
const refHead=async(api,branch)=>{
 const name='refs/heads/'+branch,x=await api.json(route+'/git/ref/heads/'+branch);
 must(x.ref===name&&x.object?.type==='commit'&&HEX.test(x.object?.sha??''),'unexpected branch reference');
 return x.object.sha;
};
export function assertLiveIsolation(root,head,shadow){
 must(HEX.test(head??''),'invalid committed head');
 const names=git(root,'ls-tree','--name-only',head+':.github/workflows').toString().trim().split('\n').sort();
 const expected=(shadow?['checkpoint-pages.yml','checkpoint-proof-shadow.yml']:['checkpoint-pages.yml']).sort();
 must(JSON.stringify(names)===JSON.stringify(expected),'other workflows present; re-review trigger scope before any shadow push');
 const live=git(root,'show',head+':'+LIVE);
 must(createHash('sha256').update(live).digest('hex')===EXPECTED_LIVE_SHA,'live workflow changed; re-review before any shadow push');
}
export async function preflight({root,api,series,baseSha}){
 must(SERIES.test(series??'')&&HEX.test(baseSha??'')&&git(root,'rev-parse','HEAD').toString().trim()===baseSha,'preflight needs approved exact committed base');
 assertLiveIsolation(root,baseSha,false);
 // The shadow recipe and test code must already be published in this base;
 // no user-specific branch request exists on main.
 for(const f of [EXAMPLE,'docs/research/Q-294/shadow-proof.mjs','docs/research/Q-294/shadow-run.mjs','docs/research/Q-294/shadow-verify.mjs'])git(root,'cat-file','-e',baseSha+':'+f);
 const repo=await api.json(route);
 must(repo.full_name===REPO&&repo.private===false&&repo.visibility==='public'&&repo.default_branch==='main'&&repo.archived===false&&repo.disabled===false,'repo not confirmed public active main');
 const main=await refHead(api,'main');must(main===baseSha,'main moved from approved base; re-evaluate');
 const branch=PREFIX+series,old=await api.json(route+'/git/ref/heads/'+branch,{missing:true});
 must(old===null,'choose a fresh shadow branch/series');
 const pages=await api.json(route+'/pages');
 must(pages&&(pages.build_type==='workflow'||(pages.build_type==='legacy'&&typeof pages.source?.branch==='string'&&pages.source.branch!==branch)),'Pages source not proven separate');
 const live=await api.json(route+'/actions/workflows/checkpoint-pages.yml');must(id(live.id)&&live.path===LIVE,'wrong live workflow');
 return {status:'PASS_READ_ONLY',mainHead:main,branch,public:true,defaultBranch:'main',pagesBuildType:pages.build_type,pagesBranch:pages.source?.branch??null,liveWorkflowId:live.id,liveWorkflowSha256:EXPECTED_LIVE_SHA,billingStatus:'account-wide free artifact storage and no-paid-budget not verifiable from repository token; owner must verify before push',maxShadowZipBytes:4*1024*1024,maxShadowCommits:8,retentionDays:3,scope:'read-only preflight; branch creation and all runs require separate owner approval'};
}
export async function branchBoundary({root,api,ctx}){
 validateShadowContext(ctx);assertLiveIsolation(root,ctx.headSha,true);
 const current=await refHead(api,ctx.branch);must(current===ctx.headSha,'stale shadow push; no work or prior use');
 const main=await refHead(api,'main');
 const baseToMain=await api.json(comparePath(ctx.baseSha,main));ancestor(baseToMain,ctx.baseSha,main);
 const baseToHead=await api.json(comparePath(ctx.baseSha,ctx.headSha));ancestor(baseToHead,ctx.baseSha,ctx.headSha);
 must(baseToHead.ahead_by===ctx.sequence&&baseToHead.total_commits===ctx.sequence,'shadow branch commit/run budget or wrong sequence');
 // Base commit contains all research code, but neither an active shadow workflow nor request.
 // Exactly the approved example added on branch; main/physics/live workflow are never changed.
 const files=baseToHead.files;must(Array.isArray(files)&&files.length===2,'shadow branch modifies unexpected paths');
 const expected=new Set([WORKFLOW,REQUEST]);for(const f of files){must(expected.delete(f.filename)&&f.status==='added'&&!f.previous_filename,'branch changed existing or renamed path')}must(expected.size===0,'missing branch-only files');
 // Verify every intermediate commit, not merely the final net tree diff:
 // past changes/reverts or merges may otherwise hide extra workflow code.
 let rev=ctx.headSha;
 for(let seq=ctx.sequence;seq>=1;seq--){
  const c=await api.json(route+'/commits/'+rev+'?per_page=100');
  must(c.sha===rev&&Array.isArray(c.parents)&&c.parents.length===1&&HEX.test(c.parents[0]?.sha??'')&&Array.isArray(c.files),'shadow commit ancestry/detail incomplete');
  const want=new Map(seq===1?[[WORKFLOW,'added'],[REQUEST,'added']]:[[REQUEST,'modified']]);
  must(c.files.length===want.size,'intermediate shadow commit touched extra paths');
  for(const f of c.files){must(want.get(f.filename)===f.status&&!f.previous_filename,'intermediate shadow path/status mismatch');want.delete(f.filename)}
  must(want.size===0,'missing intermediate request path');
  rev=c.parents[0].sha;
 }
 must(rev===ctx.baseSha,'shadow ancestry did not end at approved base');
 const approved=git(root,'show',ctx.headSha+':'+EXAMPLE),actual=git(root,'show',ctx.headSha+':'+WORKFLOW);
 must(approved.equals(actual),'shadow workflow is not exact committed inactive example');
 must(actual.equals(await fs.readFile(path.join(root,WORKFLOW))),'mutable workflow checkout');
 // Read-only Pages metadata verifies this branch is not configured as the branch publishing source.
 const pages=await api.json(route+'/pages');
 must(pages&&(pages.build_type==='workflow'||(pages.build_type==='legacy'&&typeof pages.source?.branch==='string'&&pages.source.branch!==ctx.branch)),'Pages source not proven separate; stop');
 const live=await api.json(route+'/actions/workflows/checkpoint-pages.yml');
 must(id(live.id)&&live.path===LIVE&&live.id!==ctx.workflowId,'shadow and live workflow identity conflict');
 const liveRuns=await api.json(route+'/actions/workflows/'+live.id+'/runs?head_sha='+ctx.headSha+'&per_page=20');
 must(liveRuns.total_count===0&&Array.isArray(liveRuns.workflow_runs)&&liveRuns.workflow_runs.length===0,'live workflow ran on this shadow SHA');
 return {mainHead:main,shadowHead:current,baseSha:ctx.baseSha,mainBranchUntouchedByShadowPathScope:true,liveWorkflowId:live.id,liveRunsOnShadowSha:0,pagesBuildType:pages.build_type,pagesBranch:pages.source?.branch??null};
}
export function checkCurrentRun(r,ctx){
 must(r&&r.id===ctx.runId&&r.workflow_id===ctx.workflowId&&r.path===WORKFLOW&&r.head_branch===ctx.branch&&r.head_sha===ctx.headSha&&r.repository?.id===ctx.repoId&&r.repository?.full_name===REPO&&r.repository?.private===false&&r.head_repository?.id===ctx.repoId&&r.head_repository?.full_name===REPO&&r.head_repository?.private===false&&r.event==='push'&&r.run_attempt===1&&r.status==='in_progress','not current public-repo shadow run');
}
export async function deriveShadowContext({root,api,env,now,remoteTrust}){
 must(env.GITHUB_REPOSITORY===REPO&&env.GITHUB_EVENT_NAME==='push'&&env.GITHUB_RUN_ATTEMPT==='1','not a first-attempt shadow push');
 const runId=Number(env.GITHUB_RUN_ID);must(id(runId)&&HEX.test(env.GITHUB_SHA??''),'invalid Actions context');
 const request=await readRequest(root,env.GITHUB_SHA,env.GITHUB_REF);
 must(env.GITHUB_WORKFLOW_REF===REPO+'/'+WORKFLOW+'@refs/heads/'+request.branch,'wrong shadow workflow ref');
 const r=await api.json(route+'/actions/runs/'+runId);
 must(id(r.workflow_id)&&id(r.repository?.id),'missing authenticated run identity');
 const ctx={...request,runId,workflowId:r.workflow_id,repoId:r.repository.id,headSha:env.GITHUB_SHA,createdUtc:r.created_at,startedUtc:r.run_started_at};
 checkCurrentRun(r,ctx);must(time(ctx.createdUtc)<=time(ctx.startedUtc)&&time(ctx.startedUtc)<=now,'current run time');
 const trust=remoteTrust(root,ctx.headSha,api),boundary=await branchBoundary({root,api,ctx});
 return {...ctx,trust,boundary};
}
export function assertOperation(result,ctx){
 validateShadowContext(ctx);
 if(['seed','missing'].includes(ctx.operation))must(result.mode==='cold-full-daily'&&result.coldReason==='no retained compatible successful verified proof'&&result.prior===null,'fresh series unexpectedly has reusable proof');
 else if(ctx.operation==='append'){
  must(result.mode==='warm-suffix-daily'&&result.prior&&result.newPaths>0&&result.producerSteps===result.independentSteps&&result.independentSteps===result.newPaths,'append requires at least one elapsed new model day and verified prior; wait for next day');
 }else if(ctx.operation==='incompatible'){
  must(result.mode==='cold-full-daily'&&result.prior===null&&result.coldReason==='shadow compatibility epoch mismatch (canonical bytes verified)'&&result.incompatible?.compatEpoch===1,'expected authenticated incompatible shadow epoch 1 prior');
 }else if(ctx.operation==='cancel-probe'){
  must(result.mode==='warm-suffix-daily'&&result.prior,'cancellation probe needs prior verified proof');
 }else throw Error('skip must never build proof');
 return result;
}
