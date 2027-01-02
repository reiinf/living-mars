/** Real locked Chromium proof chronology + actual branch-policy and roundtrip
 * code tested against mock authenticated Actions API. No real branch push,
 * API access, upload/download, secret, Pages deployment or billing.
 */
import fs from 'node:fs/promises';
import path from 'node:path';
import os from 'node:os';
import {execFileSync} from 'node:child_process';
import assert from 'node:assert/strict';
import {fileURLToPath} from 'node:url';
import {sha} from '../../../scripts/produce-checkpoints.mjs';
import {reference,runtime} from '../../../.github/checkpoints/policy.mjs';
import {SCHEMA,REPO,WORKFLOW,apiClient,artifactName,actionsContext,buildCheckpointCandidate,restoreTrusted,findPrior} from './shadow-proof.mjs';
import {preflight,branchBoundary,assertOperation,validateShadowContext,REQUEST,EXAMPLE,REQUEST_SCHEMA,PREFIX,EXPECTED_LIVE_SHA} from './shadow-policy.mjs';
import {buildShadow,verifyShadowRuntime,assertUploadBudget} from './shadow-run.mjs';
import {roundtrip,downloadCurrent,normalizedDigest} from './shadow-verify.mjs';
const P=path.dirname(fileURLToPath(import.meta.url)),root=path.resolve(P,'../../..');
const HEAD='3b27c3789f3ac2dff7d3596a6856e7c00f30c2fb',RID=1511613573,WID=493001,LIVE_ID=471245545,TOKEN='mock-shadow-no-actual-token';
const str=o=>Buffer.from(JSON.stringify(o)+'\n'),json=async p=>JSON.parse(await fs.readFile(p,'utf8'));
const iso=n=>new Date(n).toISOString(),later=(s,d)=>iso(Date.parse(s)+d);
const temp=await fs.mkdtemp(path.join(os.tmpdir(),'q294-verify-'));
const exe=process.env.MARS_CHECKPOINT_CHROMIUM;assert(exe&&path.isAbsolute(exe));
const fixture=path.join(root,'docs/research/Q-285/fixture'),base=await json(path.join(fixture,'index.json')),prevChecks=await json(path.join(root,'docs/research/Q-285/results.json'));
const {x}=await reference(root,Date.parse(base.generatedUtc)),at=day=>iso(x.clock.firstUtc(x.epoch+day*86400000));
const trace=[];let checks=0;
function ck(v,msg){assert(v,msg);checks++}
function same(a,b,msg){assert.deepEqual(a,b,msg);checks++}
async function reject(name,fn,pattern){await assert.rejects(fn,pattern);checks++;trace.push(name)}
const trust={currentDigest:sha('fixture-only shadow trust, not production'),compatible:async s=>s===HEAD};
function context(sequence,operation,epoch,asOf,override={}){
 const series=override.series??'fixture',branch=PREFIX+series;
 return {runId:1000+sequence,workflowId:WID,repoId:RID,headSha:HEAD,event:'push',createdUtc:later(asOf,-300000),startedUtc:later(asOf,-120000),series,branch,baseSha:HEAD,compatEpoch:epoch,sequence,operation,trust,boundary:{mainHead:HEAD,shadowHead:HEAD,liveRunsOnShadowSha:0},...override}
}
function run(ctx,asOf,override={}){
 const repo={id:RID,full_name:REPO,private:false};
 return {id:ctx.runId,workflow_id:WID,path:WORKFLOW,head_branch:ctx.branch,head_sha:ctx.headSha,repository:repo,head_repository:repo,event:'push',run_attempt:1,status:'completed',conclusion:'success',created_at:ctx.createdUtc,run_started_at:ctx.startedUtc,updated_at:later(asOf,120000),...override};
}
function artifact(ctx,r,b,asOf,override={}){
 return {id:r.id+1000000,name:artifactName(r.id,ctx),expired:false,size_in_bytes:b.length,digest:'sha256:'+sha(b),created_at:later(asOf,30000),expires_at:later(asOf,3*86400000),workflow_run:{id:r.id,repository_id:RID,head_repository_id:RID,head_branch:ctx.branch,head_sha:r.head_sha},...override};
}
function mock({runs=[],artifacts=[],override={},current=null,baseInfo=null}={}){
 const logs=[];let listAttempts=0;
 const byRun=new Map(runs.map(r=>[r.id,r]));
 if(current)byRun.set(current.id,current);
 const byArtifact=new Map(artifacts.map(a=>[a.meta.id,a]));
 function answer(o,status=200){const b=str(o);return new Response(b,{status,headers:{'content-type':'application/json','content-length':String(b.length)}})}
 async function fetcher(url,opt){
  const u=new URL(url);logs.push({origin:u.origin,path:u.pathname,auth:opt.headers?.Authorization??null});
  if(u.hostname==='proofs.blob.core.windows.net'){
   ck(!opt.headers?.Authorization,'bearer leaked to signed storage');ck(opt.redirect==='manual','blob redirect guard');
   const a=byArtifact.get(Number(u.pathname.split('/').at(-1)));if(!a)return answer({},404);
   if(override.downloadStatus)return answer({},override.downloadStatus);
   const b=override.downloadBytes??a.bytes;return new Response(b,{headers:{'content-length':String(b.length)}});
  }
  ck(u.origin==='https://api.github.com','unexpected external endpoint');ck(opt.headers.Authorization==='Bearer '+TOKEN,'missing API authorization');ck(opt.redirect==='manual','API redirect');
  const rel=decodeURIComponent(u.pathname.replace('/repos/'+REPO,''));
  if(baseInfo){
   if(rel==='')return answer(baseInfo.repo??{full_name:REPO,private:false,visibility:'public',default_branch:'main',archived:false,disabled:false});
   if(rel==='/pages')return answer(baseInfo.pages??{build_type:'legacy',source:{branch:'main'}});
   if(rel==='/git/ref/heads/main')return answer({ref:'refs/heads/main',object:{type:'commit',sha:baseInfo.main}});
   if(rel.startsWith('/git/ref/heads/'+PREFIX)){if(!baseInfo.shadow)return answer({},404);return answer({ref:'refs/heads/'+baseInfo.branch,object:{type:'commit',sha:baseInfo.shadow}})}
   if(rel.startsWith('/compare/')){
    const [a,b]=rel.slice('/compare/'.length).split('...');
    if(baseInfo.badAncestor)return answer({status:'diverged',base_commit:{sha:a},merge_base_commit:{sha:'4'.repeat(40)},ahead_by:1,behind_by:1,total_commits:1});
    if(b===baseInfo.main)return answer({status:a===b?'identical':'ahead',base_commit:{sha:a},merge_base_commit:{sha:a},ahead_by:a===b?0:1,behind_by:0,total_commits:a===b?0:1});
    if(b===baseInfo.shadow)return answer({status:'ahead',base_commit:{sha:a},merge_base_commit:{sha:a},ahead_by:baseInfo.sequence??1,behind_by:0,total_commits:baseInfo.sequence??1,files:baseInfo.files??[{filename:WORKFLOW,status:'added'},{filename:REQUEST,status:'added'}]});
   }
   if(rel.startsWith('/commits/')){
    const rev=rel.slice('/commits/'.length);
    return answer(baseInfo.commits?.[rev]??baseInfo.commit??{sha:rev,parents:[{sha:baseInfo.main}],files:[{filename:WORKFLOW,status:'added'},{filename:REQUEST,status:'added'}]});
   }
   if(rel==='/actions/workflows/checkpoint-pages.yml')return answer({id:LIVE_ID,path:'.github/workflows/checkpoint-pages.yml',state:'active'});
   if(rel==='/actions/workflows/'+LIVE_ID+'/runs')return answer({total_count:baseInfo.liveRuns?.length??0,workflow_runs:baseInfo.liveRuns??[]});
  }
  if(rel==='/actions/workflows/'+WID+'/runs'){
   same(u.searchParams.get('branch'),override.branch??runs[0]?.head_branch??PREFIX+'fixture');
   return answer({total_count:runs.length,workflow_runs:runs})
  }
  if(/^\/actions\/runs\/\d+$/.test(rel)){
   const r=byRun.get(Number(rel.split('/').at(-1)));return r?answer(override.detail?override.detail(r):r):answer({},404)
  }
  if(/^\/actions\/runs\/\d+\/artifacts$/.test(rel)){
   const n=Number(rel.split('/')[3]);listAttempts++;
   if(override.missingLists&&listAttempts<=override.missingLists)return answer({total_count:0,artifacts:[]});
   const rows=artifacts.filter(x=>(x.meta.workflow_run.id===n||x.listRun===n)&&x.meta.name===u.searchParams.get('name')).map(x=>x.meta);
   return answer({total_count:rows.length,artifacts:rows})
  }
  if(/^\/actions\/artifacts\/\d+$/.test(rel)){
   const a=byArtifact.get(Number(rel.split('/').at(-1)));return a?answer(override.artifactDetail??a.meta):answer({},404)
  }
  if(/^\/actions\/artifacts\/\d+\/zip$/.test(rel)){
   const n=Number(rel.split('/')[3]),a=byArtifact.get(n);if(!a)return answer({},404);
   return new Response(null,{status:302,headers:{location:override.redirect??'https://proofs.blob.core.windows.net/shadow/'+n}})
  }
  throw Error('unexpected mocked API request '+rel)
 }
 return {api:apiClient({token:TOKEN,fetcher}),logs,get listAttempts(){return listAttempts}}
}
function zip(dir){
 const f=path.join(temp,'zip-'+Math.random().toString(16).slice(2)+'.zip');
 execFileSync('python3',['-c',`import zipfile,pathlib,sys,stat
p=pathlib.Path(sys.argv[1])
with zipfile.ZipFile(sys.argv[2],'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
 for x in sorted(p.rglob('*')):
  if not x.is_file():continue
  info=zipfile.ZipInfo(x.relative_to(p).as_posix(),(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;info.external_attr=(stat.S_IFREG|0o644)<<16
  z.writestr(info,x.read_bytes(),compresslevel=6)`,dir,f],{stdio:['ignore','pipe','pipe']});
 return fs.readFile(f);
}
async function pack(out,ctx,r,asOf){const bytes=await zip(path.join(out,'proof'));return {bytes,meta:artifact(ctx,r,bytes,asOf)}}
const guard=async()=>({mainHead:HEAD,shadowHead:HEAD,liveRunsOnShadowSha:0,pagesBuildType:'legacy',pagesBranch:'main'});
async function make(ctx,asOf,opts,label){
 const out=path.join(temp,label),result=assertOperation(await buildCheckpointCandidate({root,out,ctx,api:mock(opts).api,asOf,exe}),ctx);
 const budget=assertUploadBudget(result),rr=run(ctx,asOf),a=await pack(out,ctx,rr,asOf);ck(a.bytes.length<=budget.conservativeZipBytes);
 const p=await json(path.join(out,'proof/proof.json'));
 same(p.schema,SCHEMA);same(p.branch,ctx.branch);same(p.series,ctx.series);same(p.compatEpoch,ctx.compatEpoch);
 same(p.history.length,result.archivePaths);same(sha(await fs.readFile(path.join(out,'proof/proof.json'))),result.proofSha);
 for(const d of p.history){const f=await fs.readFile(path.join(out,'checkpoints',d.href));ck(f.length===d.bytes&&sha(f)===d.sha256);ck(f.equals(await fs.readFile(path.join(out,'proof',d.href))))}
 console.log(label,result.mode,result.lastCompletedDay,result.newPaths);
 return {out,result,rr,a,ctx,asOf,budget}
}
function current(z){return {...z.rr,status:'in_progress',conclusion:null,updated_at:later(z.asOf,1000)}}
function expected(z){return {artifactId:z.a.meta.id,digest:z.a.meta.digest.slice(7),proofSha:z.result.proofSha,manifestSha:z.result.manifestSha,historyPaths:z.result.archivePaths,mainBefore:HEAD}}
async function attest(z,{missingLists=0,override={},expectedOverride={},ctxOverride={},currentOverride={},artifactOverride={}}={}){
 const m=mock({current:{...current(z),...currentOverride},artifacts:[{...z.a,meta:{...z.a.meta,...artifactOverride}}],override:{missingLists,...override}});
 const delays=[];
 const result=await roundtrip({root,api:m.api,ctx:{...z.ctx,...ctxOverride},expected:{...expected(z),...expectedOverride},now:()=>Date.parse(later(z.asOf,90000)),sleep:async n=>delays.push(n),checkBoundary:guard});
 return {result,delays,listAttempts:m.listAttempts}
}
async function equalOld(a,b){
 const pa=await json(path.join(a.out,'proof/proof.json')),pb=await json(path.join(b.out,'proof/proof.json'));
 for(const d of pa.history){same(pb.history[d.day],d);ck((await fs.readFile(path.join(a.out,'proof',d.href))).equals(await fs.readFile(path.join(b.out,'proof',d.href))))}
}
try{
 const isoA=base.generatedUtc,isoB=at(259),isoC=at(289),isoD=at(319),isoE=at(349);
 const A=await make(context(1,'seed',1,isoA),isoA,{override:{branch:PREFIX+'fixture'}},'A-seed');
 same(A.result.manifestSha,prevChecks.baseManifestSha);same(A.result.mode,'cold-full-daily');
 const ar=await attest(A,{missingLists:2});same(ar.result.status,'PASS');same(ar.result.attempts,3);same(ar.delays,[1000,2000]);
 // Same-run roundtrip did not make A eligible as its own prior, even if list lies success.
 same(await findPrior({api:mock({runs:[A.rr],artifacts:[A.a]}).api,ctx:A.ctx,now:Date.parse(later(isoA,300000))}),null);
 const skipCtx=context(2,'skip',1,later(isoA,300000)),skipRun=run(skipCtx,later(isoA,300000));
 const B=await make(context(3,'append',1,isoB),isoB,{runs:[A.rr,skipRun],artifacts:[A.a]},'B-after-skip');
 same(B.result.prior.runId,A.rr.id);same(B.result.manifestSha,prevChecks.sameIdentityRuns[0].manifestSha);same(B.result.independentSteps,51);await equalOld(A,B);
 const br=await attest(B);same(br.result.status,'PASS');same(br.result.attempts,1);
 // A real local proof artifact from an interrupted shadow build; the workflow
 // would mark it cancelled or intentionally failed after upload, never success.
 const cancelIso=later(isoB,300000),cancel=await make(context(4,'cancel-probe',1,cancelIso),cancelIso,{runs:[A.rr,skipRun,B.rr],artifacts:[A.a,B.a]},'cancel-upload');
 const cancelled={...cancel.rr,conclusion:'cancelled'};await reject('cancel proof cannot be roundtrip attested',()=>attest(cancel),/skip\/cancel/);
 const C=await make(context(5,'append',1,isoC),isoC,{runs:[A.rr,skipRun,B.rr,cancelled],artifacts:[A.a,B.a,cancel.a]},'C-after-cancel');
 same(C.result.prior.runId,B.rr.id);same(C.result.independentSteps,30);same(C.result.manifestSha,prevChecks.sameIdentityRuns[1].manifestSha);await equalOld(B,C);
 const cr=await attest(C);same(cr.result.status,'PASS');
 // Protocol epoch probe: authenticate actual prior immutable archive and verify
 // current canonical bytes; reject its reuse solely for shadow epoch change.
 const D=await make(context(6,'incompatible',2,isoD),isoD,{runs:[A.rr,skipRun,B.rr,cancelled,C.rr],artifacts:[A.a,B.a,cancel.a,C.a]},'D-incompatible');
 same(D.result.mode,'cold-full-daily');same(D.result.incompatible.runId,C.rr.id);same(D.result.independentSteps,319);await equalOld(C,D);same((await attest(D)).result.status,'PASS');
 const E=await make(context(7,'append',2,isoE),isoE,{runs:[C.rr,D.rr],artifacts:[C.a,D.a]},'E-new-epoch');
 same(E.result.prior.runId,D.rr.id);same(E.result.independentSteps,30);await equalOld(D,E);same((await attest(E)).result.status,'PASS');
 const missing=context(1,'missing',1,isoE,{series:'fresh',runId:8888});
 const missingWork=await fs.mkdtemp(path.join(temp,'missing-'));
 const none=await restoreTrusted({api:mock({runs:[A.rr,B.rr,D.rr],artifacts:[A.a,B.a,D.a],override:{branch:missing.branch}}).api,ctx:missing,root,now:Date.parse(isoE),work:missingWork});same(none.status,'cold');
 // Negative current round-trip checks. All actual proof bytes come from A above.
 await reject('wrong upload digest',()=>attest(A,{expectedOverride:{digest:'1'.repeat(64)}}),/digest/);
 await reject('wrong proof seal',()=>attest(A,{expectedOverride:{proofSha:'1'.repeat(64)}}),/proof differs/);
 await reject('wrong manifest pin',()=>attest(A,{expectedOverride:{manifestSha:'1'.repeat(64)}}),/semantic proof/);
 await reject('wrong history count',()=>attest(A,{expectedOverride:{historyPaths:1}}),/semantic proof/);
 await reject('overlong artifact retention',()=>attest(A,{artifactOverride:{expires_at:later(isoA,4*86400000)}}),/retention/);
 await reject('wrong artifact id',()=>attest(A,{expectedOverride:{artifactId:9999}}),/artifact identity/);
 await reject('wrong artifact ownership',()=>attest(A,{artifactOverride:{workflow_run:{...A.a.meta.workflow_run,head_branch:'main'}}}),/another run/);
 await reject('proof cannot attest from expired artifact',()=>attest(A,{artifactOverride:{expired:true}}),/artifact identity/);
 await reject('roundtrip requires in-progress owning run',()=>attest(A,{currentOverride:{status:'completed',conclusion:'success'}}),/not current/);
 await reject('no bearer to arbitrary artifact redirect',()=>attest(A,{override:{redirect:'https://example.net/steal'}}),/unsafe artifact download redirect/);
 await reject('download digest/size corrupt',()=>attest(A,{override:{downloadBytes:Buffer.alloc(A.a.bytes.length)}}),/digest mismatch/);
 await reject('artifact detail changed',()=>attest(A,{override:{artifactDetail:{...A.a.meta,size_in_bytes:A.a.bytes.length+1}}}),/metadata changed/);
 await reject('missing still after bounded attempts',()=>attest(A,{missingLists:20}),/bounded retries/);
 const m=mock({current:current(A),artifacts:[A.a],override:{missingLists:20}}),delays=[];
 await reject('exact propagation cap',()=>downloadCurrent({api:m.api,ctx:A.ctx,artifactId:A.a.meta.id,digest:A.a.meta.digest,now:()=>Date.parse(later(isoA,90000)),sleep:async n=>delays.push(n)}),/bounded retries/);same(delays,[1000,2000,4000]);same(m.listAttempts,4);
 assert.throws(()=>assertUploadBudget({historyBytes:4*1024*1024,proofBytes:1,archivePaths:1}),/pre-upload budget/);checks++;trace.push('pre-upload storage cap');
 same(normalizedDigest(A.a.meta.digest),A.a.meta.digest);same(normalizedDigest(A.a.meta.digest.slice(7)),A.a.meta.digest);
 // Local git branch/preflight and exact example policy, no network/remotes.
 const gr=path.join(temp,'git');await fs.mkdir(gr);
 const g=(...a)=>execFileSync('git',['-C',gr,...a],{stdio:['ignore','pipe','pipe']}).toString().trim();
 g('init');g('config','user.name','Q294 QA');g('config','user.email','fixture@example.invalid');
 const trusted=['.github/workflows/checkpoint-pages.yml','.github/checkpoints/policy.mjs','.github/checkpoints/site.mjs','.github/checkpoints/smoke.mjs','.github/checkpoints/runtime.json','.github/checkpoints/install-runtime.sh','.github/checkpoints/package.json','.github/checkpoints/package-lock.json','.github/checkpoints/publication.test.mjs','scripts/produce-checkpoints.mjs','src/checkpoint-cache.js','src/checkpoint-schema.js','docs/research/Q-287/proof.mjs','docs/research/Q-287/archive.py','docs/research/Q-287/daily.mjs','docs/research/Q-287/candidate-site.mjs','docs/research/Q-287/viewer-smoke.mjs','docs/research/Q-294/derive-shadow.py','docs/research/Q-294/shadow-proof.mjs','docs/research/Q-294/shadow-archive.py','docs/research/Q-294/shadow-policy.mjs','docs/research/Q-294/preflight.mjs','docs/research/Q-294/shadow-run.mjs','docs/research/Q-294/shadow-verify.mjs',EXAMPLE];
 for(const f of trusted){await fs.mkdir(path.dirname(path.join(gr,f)),{recursive:true});await fs.copyFile(path.join(root,f),path.join(gr,f))}
 g('add','.');g('commit','-m','published base fixture');const gb=g('rev-parse','HEAD');
 const baseInfo={main:gb,shadow:null,branch:PREFIX+'fixture'};
 const pf=await preflight({root:gr,api:mock({baseInfo}).api,series:'fixture',baseSha:gb});same(pf.status,'PASS_READ_ONLY');same(pf.liveWorkflowSha256,EXPECTED_LIVE_SHA);
 await reject('preflight existing branch',()=>preflight({root:gr,api:mock({baseInfo:{...baseInfo,shadow:gb}}).api,series:'fixture',baseSha:gb}),/fresh shadow branch/);
 await reject('preflight Pages source is shadow branch',()=>preflight({root:gr,api:mock({baseInfo:{...baseInfo,pages:{build_type:'legacy',source:{branch:PREFIX+'fixture'}}}}).api,series:'fixture',baseSha:gb}),/Pages source/);
 await reject('preflight private repo',()=>preflight({root:gr,api:mock({baseInfo:{...baseInfo,repo:{full_name:REPO,private:true,visibility:'private',default_branch:'main',archived:false,disabled:false}}}).api,series:'fixture',baseSha:gb}),/not confirmed public/);
 g('checkout','-b',PREFIX+'fixture');await fs.copyFile(path.join(gr,EXAMPLE),path.join(gr,WORKFLOW));
 const req={schema:REQUEST_SCHEMA,series:'fixture',baseSha:gb,compatEpoch:1,operation:'seed',sequence:1};
 await fs.writeFile(path.join(gr,REQUEST),str(req));g('add','.');g('commit','-m','branch-only shadow request');const gs=g('rev-parse','HEAD');
 const gc=context(1,'seed',1,isoA,{headSha:gs,baseSha:gb}),actualRun=current({rr:run(gc,isoA),asOf:isoA}),bi={...baseInfo,shadow:gs};
 const env={GITHUB_REPOSITORY:REPO,GITHUB_REF:'refs/heads/'+gc.branch,GITHUB_WORKFLOW_REF:REPO+'/'+WORKFLOW+'@refs/heads/'+gc.branch,GITHUB_RUN_ATTEMPT:'1',GITHUB_RUN_ID:String(gc.runId),GITHUB_SHA:gs,GITHUB_EVENT_NAME:'push'};
 const got=await actionsContext(gr,mock({baseInfo:bi,current:actualRun}).api,env,Date.parse(isoA));same(got.baseSha,gb);same(got.headSha,gs);same(got.boundary.mainHead,gb);
 await reject('branch stale after newer push',()=>branchBoundary({root:gr,api:mock({baseInfo:{...bi,shadow:'9'.repeat(40)}}).api,ctx:got}),/stale shadow push/);
 await reject('branch diff adds non-shadow path',()=>branchBoundary({root:gr,api:mock({baseInfo:{...bi,files:[{filename:'data/world.json',status:'modified'},{filename:REQUEST,status:'added'}]}}).api,ctx:got}),/changed existing/);
 await reject('intermediate reverted unauthorized path',()=>branchBoundary({root:gr,api:mock({baseInfo:{...bi,commit:{sha:gs,parents:[{sha:gb}],files:[{filename:WORKFLOW,status:'added'},{filename:REQUEST,status:'added'},{filename:'src/world.js',status:'modified'}]}}}).api,ctx:got}),/intermediate shadow commit touched extra paths/);
 await reject('intermediate merge rejected',()=>branchBoundary({root:gr,api:mock({baseInfo:{...bi,commit:{sha:gs,parents:[{sha:gb},{sha:HEAD}],files:[{filename:WORKFLOW,status:'added'},{filename:REQUEST,status:'added'}]}}}).api,ctx:got}),/ancestry\/detail/);
 await reject('branch commit quota exceeded',()=>branchBoundary({root:gr,api:mock({baseInfo:{...bi,sequence:9}}).api,ctx:got}),/budget/);
 await reject('main ancestry lost',()=>branchBoundary({root:gr,api:mock({baseInfo:{...bi,badAncestor:true}}).api,ctx:got}),/not confirmed ancestor/);
 await reject('active workflow ran on shadow SHA',()=>branchBoundary({root:gr,api:mock({baseInfo:{...bi,liveRuns:[{id:7}]}}).api,ctx:got}),/live workflow ran/);
 await reject('Pages branch changed to shadow',()=>branchBoundary({root:gr,api:mock({baseInfo:{...bi,pages:{build_type:'legacy',source:{branch:got.branch}}}}).api,ctx:got}),/Pages source/);
 await reject('wrong live workflow ref',()=>actionsContext(gr,mock({baseInfo:bi,current:actualRun}).api,{...env,GITHUB_WORKFLOW_REF:REPO+'/.github/workflows/checkpoint-pages.yml@refs/heads/main'},Date.parse(isoA)),/wrong shadow workflow ref/);
 await fs.appendFile(path.join(gr,REQUEST),'\n');await reject('mutable committed request',()=>actionsContext(gr,mock({baseInfo:bi,current:actualRun}).api,env,Date.parse(isoA)),/mutable shadow request/);
 await fs.writeFile(path.join(gr,REQUEST),str({...req,sequence:2,operation:'skip'}));g('add',REQUEST);g('commit','-m','shadow skip request only');const g2=g('rev-parse','HEAD');
 const ctx2=context(2,'skip',1,later(isoA,600000),{headSha:g2,baseSha:gb}),r2=current({rr:run(ctx2,later(isoA,600000)),asOf:later(isoA,600000)});
 const env2={...env,GITHUB_RUN_ID:String(ctx2.runId),GITHUB_SHA:g2};
 const commits={
  [g2]:{sha:g2,parents:[{sha:gs}],files:[{filename:REQUEST,status:'modified'}]},
  [gs]:{sha:gs,parents:[{sha:gb}],files:[{filename:WORKFLOW,status:'added'},{filename:REQUEST,status:'added'}]}
 };
 const bi2={...bi,shadow:g2,sequence:2,commits};
 const got2=await actionsContext(gr,mock({baseInfo:bi2,current:r2}).api,env2,Date.parse(later(isoA,600000)));same(got2.operation,'skip');same(got2.sequence,2);
 assert.throws(()=>assertOperation(A.result,got2),/skip must never build/);checks++;
 const hidden={...commits,[gs]:{...commits[gs],files:[...commits[gs].files,{filename:'src/world.js',status:'modified'}]}};
 await reject('net diff allowed but intermediate commit changed forbidden file',()=>branchBoundary({root:gr,api:mock({baseInfo:{...bi2,commits:hidden}}).api,ctx:got2}),/intermediate shadow commit touched extra paths/);

 // Actual local read-only UI at real runner UTC via the same buildShadow wrapper.
 const now=new Date().toISOString(),localCtx=context(1,'seed',1,now,{series:'local-ui',runId:7777}),localOut=path.join(temp,'actual-runtime');
 const local=await buildShadow({root,out:localOut,ctx:localCtx,api:mock({override:{branch:localCtx.branch}}).api,asOf:now,exe,checkBoundary:guard});
 same(local.status,'verified-shadow-only');ck(local.local.smoke.comparedSamples>=2);ck(local.local.smoke.fullGenesisReplay===false);
 await reject('no site retained for upload',()=>fs.lstat(path.join(localOut,'runtime')),/ENOENT/);
 same((await fs.readdir(localOut)).sort(),['proof','receipt.json']);
 const results={status:'PASS',sourceHead:HEAD,runtime,checks,trace,scope:'Mock authenticated API and actual pinned Chromium bytes, actual local isolated branch Git policy and real local committed UI; no external branch, upload, run or Pages',runs:[A,B,cancel,C,D,E].map(z=>({operation:z.ctx.operation,epoch:z.ctx.compatEpoch,sequence:z.ctx.sequence,result:z.result,zipBytes:z.a.bytes.length,zipDigest:z.a.meta.digest,uploadBudget:z.budget})),roundtrip:{seed:ar,afterSkip:br,afterCancel:cr,propagationDelaysMs:ar.delays},preflight:pf,localRuntime:local};
 await fs.writeFile(path.join(P,'results.json'),JSON.stringify(results,null,2)+'\n');console.log('PASS',checks,trace.length);
}finally{await fs.rm(temp,{recursive:true,force:true})}
