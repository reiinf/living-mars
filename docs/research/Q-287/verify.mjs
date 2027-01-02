/** Real locked Chromium checkpoint bytes with a wholly mocked authenticated
 * Actions API. No token, publication or actual Actions run triggered.
 */
import fs from 'node:fs/promises';
import path from 'node:path';
import os from 'node:os';
import {execFileSync} from 'node:child_process';
import assert from 'node:assert/strict';
import {sha} from '../../../scripts/produce-checkpoints.mjs';
import {reference,runtime} from '../../../.github/checkpoints/policy.mjs';
import {REPO,WORKFLOW,SCHEMA,apiClient,localTrust,remoteTrust,actionsContext,restoreTrusted,buildCheckpointCandidate} from './proof.mjs';
const P=path.dirname(new URL(import.meta.url).pathname),root=path.resolve(P,'../../..');
const HEAD='d5d05c66df65b281d1bd95bb02623e2982d34dd3',TOKEN='fixture-no-real-token',RID=1511613573,WID=471245545;
const str=o=>Buffer.from(JSON.stringify(o)+'\n'),json=async p=>JSON.parse(await fs.readFile(p,'utf8'));
const iso=n=>new Date(n).toISOString(),later=(s,d)=>iso(Date.parse(s)+d);
const rootDir=await fs.mkdtemp(path.join(os.tmpdir(),'q287-verify-'));
const exe=process.env.MARS_CHECKPOINT_CHROMIUM;assert(exe&&path.isAbsolute(exe));
const fixture=path.join(root,'docs/research/Q-285/fixture'),base=await json(path.join(fixture,'index.json')),prevChecks=await json(path.join(root,'docs/research/Q-285/results.json'));
const {x}=await reference(root,Date.parse(base.generatedUtc));
const at=day=>iso(x.clock.firstUtc(x.epoch+day*86400000));
const trace=[];let checks=0;
function ck(v,msg){assert(v,msg);checks++}
function same(a,b,msg){assert.deepEqual(a,b,msg);checks++}
const trust={currentDigest:sha('fixture-only trust digest, not production committed trust'),compatible:async s=>s===HEAD};
function context(runId,asOf,override={}){return {runId,workflowId:WID,repoId:RID,headSha:HEAD,event:'push',createdUtc:later(asOf,-300000),startedUtc:later(asOf,-120000),trust,...override}}
function run(ctx,asOf,override={}){
 const repo={id:RID,full_name:REPO};
 return {id:ctx.runId,workflow_id:WID,path:WORKFLOW,head_branch:'main',head_sha:ctx.headSha,repository:repo,head_repository:repo,event:ctx.event,run_attempt:1,status:'completed',conclusion:'success',created_at:ctx.createdUtc,run_started_at:ctx.startedUtc,updated_at:later(asOf,120000),...override};
}
function artifact(r,b,asOf,override={}){
 return {id:r.id+1000000,name:SCHEMA+'-'+r.id,expired:false,size_in_bytes:b.length,digest:'sha256:'+sha(b),created_at:later(asOf,30000),expires_at:later(asOf,30*86400000),workflow_run:{id:r.id,repository_id:RID,head_repository_id:RID,head_branch:'main',head_sha:r.head_sha},...override};
}
function mock({runs=[],artifacts=[],override={},apiFail=false,current=null}={}){
 const logs=[];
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
  ck(u.origin==='https://api.github.com','non-Actions endpoint/Pages queried');
  ck(opt.headers.Authorization==='Bearer '+TOKEN,'missing API authorization');ck(opt.redirect==='manual','unexpected API redirect behavior');
  const rel=u.pathname.replace('/repos/'+REPO,'');
  if(apiFail)return answer({},500);
  if(rel==='/actions/workflows/checkpoint-pages.yml')return answer({id:WID,path:WORKFLOW,state:'active'});
  if(rel==='/actions/workflows/'+WID+'/runs')return answer({total_count:runs.length,workflow_runs:runs});
  if(/^\/actions\/runs\/\d+$/.test(rel)){
   const r=byRun.get(Number(rel.split('/').at(-1)));return r?answer(override.detail?override.detail(r):r):answer({},404)
  }
  if(/^\/actions\/runs\/\d+\/artifacts$/.test(rel)){
   const n=Number(rel.split('/')[3]);const rows=artifacts.filter(x=>x.meta.workflow_run.id===n||x.listRun===n).map(x=>x.meta);
   return answer({total_count:rows.length,artifacts:rows})
  }
  if(/^\/actions\/artifacts\/\d+$/.test(rel)){
   const a=byArtifact.get(Number(rel.split('/').at(-1)));return a?answer(override.artifactDetail??a.meta):answer({},404)
  }
  if(/^\/actions\/artifacts\/\d+\/zip$/.test(rel)){
   const n=Number(rel.split('/')[3]),a=byArtifact.get(n);if(!a)return answer({},404);
   return new Response(null,{status:302,headers:{location:override.redirect??'https://proofs.blob.core.windows.net/artifact/'+n}})
  }
  throw Error('unexpected mocked API request '+rel)
 }
 return {api:apiClient({token:TOKEN,fetcher}),logs}
}
function zip(dir,extra=''){
 const f=path.join(rootDir,'zip-'+Math.random().toString(16).slice(2)+'.zip');
 execFileSync('python3',['-c',`import zipfile,pathlib,sys,stat
p=pathlib.Path(sys.argv[1])
with zipfile.ZipFile(sys.argv[2],'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
 for x in sorted(p.rglob('*')):
  if not x.is_file():continue
  info=zipfile.ZipInfo(x.relative_to(p).as_posix(),(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;info.external_attr=(stat.S_IFREG|0o644)<<16
  z.writestr(info,x.read_bytes(),compresslevel=6)
 k=sys.argv[3]
 if k=='path':z.writestr('../escaped.json',b'x')
 if k=='duplicate':z.writestr('index.json',b'{}')
 if k=='symlink':
  e=zipfile.ZipInfo('shards/1-'+'a'*64+'.json');e.external_attr=(stat.S_IFLNK|0o777)<<16;z.writestr(e,b'../../outside')`,dir,f,extra],{stdio:['ignore','pipe','pipe']});
 return fs.readFile(f);
}
async function pack(out,r,asOf,extra=''){const bytes=await zip(path.join(out,'proof'),extra);return {bytes,meta:artifact(r,bytes,asOf)}}
async function negative(name,expected,opts,ctx,currentAsOf){
 const w=await fs.mkdtemp(path.join(rootDir,'neg-'));let got=null,error=null;
 try{const m=mock(opts);got=await restoreTrusted({api:m.api,ctx,root,now:Date.parse(currentAsOf),work:w})}catch(e){error=e.message}
 if(expected==='reject'){ck(error!==null,name+' did not fail hard');trace.push({name,status:'reject',error:error.slice(0,200)})}
 else{ck(!error,name+': '+error);same(got.status,expected,name);trace.push({name,status:got.status,reason:got.reason??null})}
}
async function mutate(out,r,asOf,fn,extra=''){
 const d=await fs.mkdtemp(path.join(rootDir,'mutate-'));await fs.cp(path.join(out,'proof'),path.join(d,'proof'),{recursive:true});await fn(path.join(d,'proof'));
 return pack(d,r,asOf,extra);
}
async function compareHistory(old,next,through){
 const a=await json(path.join(old,'proof/proof.json')),b=await json(path.join(next,'proof/proof.json'));
 for(let d=0;d<=through;d++){
  same(b.history[d],a.history[d],'old daily descriptor changed');
  const x=await fs.readFile(path.join(old,'proof',a.history[d].href));
  const y=await fs.readFile(path.join(next,'proof',b.history[d].href));
  const z=await fs.readFile(path.join(next,'checkpoints',b.history[d].href));
  ck(x.equals(y)&&x.equals(z),'old route bytes changed');
 }
}
async function assertCandidate(dir,r){
 const pr=await json(path.join(dir,'proof/proof.json')),m=await json(path.join(dir,'checkpoints/index.json'));
 same(pr.lastCompletedDay,r.lastCompletedDay);same(pr.runId,r.runId);
 same(pr.history.length,m.lastCompletedDay+1);same(pr.manifestSha256,sha(await fs.readFile(path.join(dir,'checkpoints/index.json'))));same(r.proofSha,sha(await fs.readFile(path.join(dir,'proof/proof.json'))));
 same((await fs.readdir(path.join(dir,'checkpoints/shards'))).length,pr.history.length);
 for(const [d,h] of pr.history.entries()){
  same(h.day,d);const b=await fs.readFile(path.join(dir,'checkpoints',h.href)),p=await fs.readFile(path.join(dir,'proof',h.href));
  ck(b.equals(p)&&b.length===h.bytes&&sha(b)===h.sha256);same(JSON.parse(b).day,d);
 }
 for(const s of m.shards)same(s,pr.history[s.day]);
 ck(Date.parse(m.generatedUtc)===Date.parse(r.generatedUtc));
}
try{
 const isoA=base.generatedUtc,isoB=at(259),isoC=at(289),ctxA=context(1001,isoA),ctxB=context(1002,isoB),ctxC=context(1003,isoC);
 const A=path.join(rootDir,'A'),B=path.join(rootDir,'B'),C=path.join(rootDir,'C'),D=path.join(rootDir,'D-cold');
 const rA=await buildCheckpointCandidate({root,out:A,ctx:ctxA,api:mock().api,asOf:isoA,exe});
 console.log('A',rA);same(rA.mode,'cold-full-daily');same(rA.producerSteps,208);same(rA.independentSteps,208);
 same(rA.manifestSha,prevChecks.baseManifestSha);for(const d of base.shards)ck((await fs.readFile(path.join(A,'checkpoints',d.href))).equals(await fs.readFile(path.join(fixture,d.href))));
 await assertCandidate(A,rA);
 const runA=run(ctxA,isoA),artA=await pack(A,runA,isoA),mB=mock({runs:[runA],artifacts:[artA]});
 const rB=await buildCheckpointCandidate({root,out:B,ctx:ctxB,api:mB.api,asOf:isoB,exe});
 console.log('B',rB);same(rB.mode,'warm-suffix-daily');same(rB.producerSteps,51);same(rB.independentSteps,51);same(rB.manifestSha,prevChecks.sameIdentityRuns[0].manifestSha);same(rB.prior.artifactDigest,artA.meta.digest);
 await compareHistory(A,B,208);await assertCandidate(B,rB);
 const runB=run(ctxB,isoB),artB=await pack(B,runB,isoB),mC=mock({runs:[runA,runB],artifacts:[artA,artB]});
 const rC=await buildCheckpointCandidate({root,out:C,ctx:ctxC,api:mC.api,asOf:isoC,exe});
 console.log('C',rC);same(rC.mode,'warm-suffix-daily');same(rC.producerSteps,30);same(rC.independentSteps,30);same(rC.manifestSha,prevChecks.sameIdentityRuns[1].manifestSha);same(rC.prior.runId,runB.id);
 await compareHistory(B,C,259);await assertCandidate(C,rC);
 const normal={runs:[runA],artifacts:[artA]};
 await negative('missing proof artifact','cold',{runs:[runA]},ctxB,isoB);
 await negative('expired proof','cold',{runs:[runA],artifacts:[{...artA,meta:{...artA.meta,expired:true}}]},ctxB,isoB);
 await negative('incompatible committed recipe / ancestor','cold',normal,{...ctxB,trust:{...trust,compatible:async()=>false}},isoB);
 for(const [name,change] of Object.entries({failed:{conclusion:'failure'},cancelled:{conclusion:'cancelled'},incomplete:{status:'in_progress'},rerun:{run_attempt:2},fork:{head_repository:{id:123,full_name:'other/fork'}},branch:{head_branch:'feature'},pr:{event:'pull_request'},workflow:{workflow_id:42},path:{path:'.github/workflows/other.yml'},future:{updated_at:later(isoB,1000)}}))
  await negative(name,'cold',{runs:[{...runA,...change}],artifacts:[artA]},ctxB,isoB);
 await negative('artifact ZIP digest pin mismatch','reject',{runs:[runA],artifacts:[{...artA,meta:{...artA.meta,digest:'sha256:'+'1'.repeat(64)}}]},ctxB,isoB);
 await negative('oversize artifact rejected','reject',{runs:[runA],artifacts:[{...artA,meta:{...artA.meta,size_in_bytes:100*1024*1024}}]},ctxB,isoB);
 await negative('artifact ZIP size mismatch','reject',{runs:[runA],artifacts:[{...artA,meta:{...artA.meta,size_in_bytes:artA.bytes.length+1}}]},ctxB,isoB);
 await negative('missing authenticated artifact digest','reject',{runs:[runA],artifacts:[{...artA,meta:{...artA.meta,digest:null}}]},ctxB,isoB);
 await negative('artifact wrong repository','reject',{runs:[runA],artifacts:[{...artA,meta:{...artA.meta,workflow_run:{...artA.meta.workflow_run,repository_id:2}}}]},ctxB,isoB);
 await negative('unexpected download redirect','reject',{...normal,override:{redirect:'https://example.net/leak'}},ctxB,isoB);
 await negative('temporary download failure','reject',{...normal,override:{downloadStatus:503}},ctxB,isoB);
 await negative('transient API failure','reject',{...normal,apiFail:true},ctxB,isoB);
 await negative('expired during download','cold',{...normal,override:{downloadStatus:410}},ctxB,isoB);
 await negative('artifact metadata changed','reject',{...normal,override:{artifactDetail:{...artA.meta,digest:'sha256:'+'2'.repeat(64)}}},ctxB,isoB);
 await negative('run changed after listing','reject',{...normal,override:{detail:r=>({...r,head_sha:'1'.repeat(40)})}},ctxB,isoB);
 for(const e of ['path','duplicate','symlink']){
  const z=await mutate(A,runA,isoA,async()=>{},e);
  await negative('ZIP '+e,'reject',{runs:[runA],artifacts:[z]},ctxB,isoB);
 }
 const mutManifest=async(fn,fp)=>mutate(A,runA,isoA,async d=>{
  const m=await json(path.join(d,'index.json')),p=await json(path.join(d,'proof.json'));fn(m,p);
  const bytes=str(m);await fs.writeFile(path.join(d,'index.json'),bytes);
  p.manifestSha256=sha(bytes);fp?.(p);await fs.writeFile(path.join(d,'proof.json'),str(p));
 });
 const mismatch=await mutManifest(()=>{},p=>p.manifestSha256='3'.repeat(64));
 await negative('internal manifest pin mismatch','reject',{runs:[runA],artifacts:[mismatch]},ctxB,isoB);
 const wrongRun=await mutManifest(()=>{},p=>p.runId=999);
 await negative('proof bound to different run','reject',{runs:[runA],artifacts:[wrongRun]},ctxB,isoB);
 const future=await mutManifest((m,p)=>{m.generatedUtc=isoC;p.generatedUtc=isoC});
 await negative('future manifest','reject',{runs:[runA],artifacts:[future]},ctxB,isoB);
 const stale=await mutManifest((m,p)=>{m.generatedUtc=later(ctxA.startedUtc,-1);p.generatedUtc=m.generatedUtc});
 await negative('manifest predates owning run','reject',{runs:[runA],artifacts:[stale]},ctxB,isoB);
 const incompatible=await mutManifest(m=>m.worldSha256='4'.repeat(64));
 await negative('incompatible physical identity','cold',{runs:[runA],artifacts:[incompatible]},ctxB,isoB);
 const corrupt=await mutate(A,runA,isoA,async d=>{const p=await json(path.join(d,'proof.json'));await fs.appendFile(path.join(d,p.history[5].href),'x')});
 await negative('archived daily shard digest mismatch','reject',{runs:[runA],artifacts:[corrupt]},ctxB,isoB);
 const missing=await mutate(A,runA,isoA,async d=>{const p=await json(path.join(d,'proof.json'));await fs.rm(path.join(d,p.history[5].href))});
 await negative('missing history route','reject',{runs:[runA],artifacts:[missing]},ctxB,isoB);
 // The producer's own real cold replay is independent of every prior artifact.
 const rD=await buildCheckpointCandidate({root,out:D,ctx:ctxC,api:mock({runs:[runA],artifacts:[incompatible]}).api,asOf:isoC,exe});
 same(rD.mode,'cold-full-daily');same(rD.producerSteps,289);same(rD.independentSteps,289);same(rD.manifestSha,rC.manifestSha);
 await compareHistory(C,D,289);await assertCandidate(D,rD);
 // Atomic output: fail after constructing and staging, before publication rename.
 const interrupted=path.join(rootDir,'interrupted');const oldDigest=sha(await fs.readFile(path.join(B,'proof/proof.json')));
 await assert.rejects(()=>buildCheckpointCandidate({root,out:interrupted,ctx:ctxC,api:mC.api,asOf:isoC,exe,beforeFinalize:()=>{throw Error('interrupted test')}}),/interrupted test/);checks++;
 await assert.rejects(fs.lstat(interrupted),/ENOENT/);checks++;same(sha(await fs.readFile(path.join(B,'proof/proof.json'))),oldDigest);
 await assert.rejects(()=>buildCheckpointCandidate({root,out:interrupted,ctx:ctxC,api:mC.api,asOf:isoB,exe}),/stale generation/);checks++;
 // Trust code lineage on a disposable actual Git repository, not the shared checkout.
 const gr=path.join(rootDir,'git-trust');await fs.mkdir(gr);
 const g=(...a)=>execFileSync('git',['-C',gr,...a],{stdio:['ignore','pipe','pipe']}).toString().trim();
 g('init');g('config','user.name','Q287 Fixture');g('config','user.email','fixture@example.invalid');
 const trusted=[WORKFLOW,'.github/checkpoints/policy.mjs','.github/checkpoints/site.mjs','.github/checkpoints/smoke.mjs','.github/checkpoints/runtime.json','.github/checkpoints/install-runtime.sh','.github/checkpoints/package.json','.github/checkpoints/package-lock.json','.github/checkpoints/publication.test.mjs','scripts/produce-checkpoints.mjs','src/checkpoint-cache.js','src/checkpoint-schema.js','docs/research/Q-287/proof.mjs','docs/research/Q-287/archive.py','docs/research/Q-287/daily.mjs','docs/research/Q-287/candidate-site.mjs','docs/research/Q-287/viewer-smoke.mjs'];
 for(const f of trusted){await fs.mkdir(path.dirname(path.join(gr,f)),{recursive:true});await fs.copyFile(path.join(root,f),path.join(gr,f))}
 g('add','.');g('commit','-m','trust A');const ga=g('rev-parse','HEAD');
 await fs.writeFile(path.join(gr,'README.md'),'only docs');g('add','README.md');g('commit','-m','docs B');const gb=g('rev-parse','HEAD');
 ck(await localTrust(gr,gb).compatible(ga),'docs change broke trust');
 const gitTree=(commit)=>g('ls-tree','-r',commit).split('\n').map(l=>{const [meta,p]=l.split('\t'),[mode,type,sha]=meta.split(' ');return {mode,type,sha,path:p}});
 const ta=g('rev-parse',ga+'^{tree}');
 const treeApi={json:async rel=>{
  if(rel.includes('/compare/'))return {status:'ahead',base_commit:{sha:ga},merge_base_commit:{sha:ga}};
  if(rel.includes('/git/commits/'))return {sha:ga,tree:{sha:ta}};
  if(rel.includes('/git/trees/'))return {sha:ta,truncated:false,tree:gitTree(ga)};
  throw Error('unexpected remote trust request');
 }};
 ck(await remoteTrust(gr,gb,treeApi).compatible(ga),'remote authenticated docs-only ancestor rejected');
 const currentCtx=context(874,isoB,{headSha:gb}),rr=run(currentCtx,isoB,{status:'in_progress',conclusion:null});
 const env={GITHUB_REPOSITORY:REPO,GITHUB_REF:'refs/heads/main',GITHUB_WORKFLOW_REF:REPO+'/'+WORKFLOW+'@refs/heads/main',GITHUB_RUN_ATTEMPT:'1',GITHUB_RUN_ID:String(currentCtx.runId),GITHUB_SHA:gb,GITHUB_EVENT_NAME:'push'};
 await assert.rejects(()=>actionsContext(gr,mock({current:rr}).api,env,Date.parse(isoB)),/candidate recipe not enabled/);checks++;

 const badMerge={json:async rel=>rel.includes('/compare/')?{status:'diverged',base_commit:{sha:ga},merge_base_commit:{sha:gb}}:treeApi.json(rel)};
 ck(!await remoteTrust(gr,gb,badMerge).compatible(ga),'nonancestor remotely accepted');
 const changedTree={json:async rel=>{const ans=await treeApi.json(rel);if(rel.includes('/git/trees/'))ans.tree.find(x=>x.path===WORKFLOW).sha='1'.repeat(40);return ans}};
 ck(!await remoteTrust(gr,gb,changedTree).compatible(ga),'changed remote trust workflow accepted');
 const truncatedTree={json:async rel=>{const ans=await treeApi.json(rel);if(rel.includes('/git/trees/'))ans.truncated=true;return ans}};
 await assert.rejects(()=>remoteTrust(gr,gb,truncatedTree).compatible(ga),/incomplete authenticated tree/);checks++;

 await fs.appendFile(path.join(gr,'docs/research/Q-287/proof.mjs'),'\n// trust change\n');g('add','.');g('commit','-m','trust C');const gc=g('rev-parse','HEAD');
 ck(!await localTrust(gr,gc).compatible(gb),'trust change incorrectly compatible');
 await fs.appendFile(path.join(gr,'src/checkpoint-cache.js'),'\n// dirty mutation\n');assert.throws(()=>localTrust(gr,gc));checks++;
 const results={status:'PASS',sourceHead:HEAD,checks,fixtureManifestSha:prevChecks.baseManifestSha,runtime,scope:'Mock Actions API and actual pinned Chromium daily checkpoint bytes. No live proof artifact or active workflow.',runs:[rA,rB,rC,rD],zipProofBytes:[artA.bytes.length,artB.bytes.length],zipDigests:[artA.meta.digest,artB.meta.digest],negativeCases:trace,interrupted:'no partial output; prior untouched',stale:'rejected',gitTrust:'local Git and authenticated compare/tree fixture docs-only ancestor accepted; nonancestor, changed verifier/dirty source and truncated tree rejected'};
 await fs.writeFile(path.join(P,'results.json'),JSON.stringify(results,null,2)+'\n');
 console.log('PASS',checks,trace.length);
}finally{await fs.rm(rootDir,{recursive:true,force:true})}
