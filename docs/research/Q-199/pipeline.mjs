/** Q199 LM09 candidate integration; no remote writes or workflow activation. */
import fs from 'node:fs';import path from 'node:path';import {createHash,randomBytes} from 'node:crypto';import {fileURLToPath,pathToFileURL} from 'node:url';import {performance} from 'node:perf_hooks';
import {binding,build,stage,loadPrevious,schedule,SCHEMA,MAX_CHUNK,MAX_RAW,MAX_INDEX,MAX_CP} from '../Q-196/producer.mjs';
import {previous as q21Previous} from '../../../scripts/produce-checkpoints.mjs';
export const ROOT=fileURLToPath(new URL('../../../',import.meta.url)),PUBLIC='https://reiinf.github.io/living-mars/',SNAP='data/snapshots/',CP='data/checkpoints/',PREVIEW='preview/lm09/';
export const LIMITS=Object.freeze({descriptors:3000,compressed:200_000_000,raw:800_000_000,site:900_000_000,files:25_000,concurrency:6});
export const sha=b=>createHash('sha256').update(b).digest('hex'),iso=t=>new Date(t).toISOString();
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b),must=(v,m)=>{if(!v)throw Error(m)},safeInt=Number.isSafeInteger,hex=s=>typeof s==='string'&&/^[a-f0-9]{64}$/.test(s),nonce=()=>randomBytes(8).toString('hex');
function strictUTC(s){const t=Date.parse(s);must(safeInt(t)&&iso(t)===s,'bad UTC');return t}
function fresh(p){p=path.resolve(p);must(!fs.existsSync(p),'fresh path required: '+path.basename(p));return p}
function boundedFile(p,limit){const s=fs.lstatSync(p);must(s.isFile()&&!s.isSymbolicLink()&&s.nlink===1&&s.size>0&&s.size<=limit,'invalid local file');const b=fs.readFileSync(p);must(b.length===s.size,'local size changed');return b}
function assertSeparate(root,targets){root=path.resolve(root);for(const t of targets){const p=path.resolve(t);must(p!==root&&!p.startsWith(root+path.sep),'separate scratch only')}}
// Default transport never sends credentials, follows redirects, or reads arbitrary URL.
export async function boundedGet(rel,limit,fetcher=globalThis.fetch,{allowMissing=false,stats={requests:0,bytes:0}}={}){
 must(typeof rel==='string'&&(/^(?:data\/(?:snapshots|checkpoints)\/)(?:manifest\.json|index\.json|chunks\/[a-f0-9]{64}\.json\.gz|(?:shards|checkpoints)\/\d+-[a-f0-9]{64}\.json)$/.test(rel)), 'unapproved public path');
 stats.requests++;const r=await fetcher(PUBLIC+rel,{redirect:'error',cache:'no-store',credentials:'omit',signal:AbortSignal.timeout(25000)});
 if((r.status===404||r.status===410)&&allowMissing)return null;
 must(r.ok&&r.status===200,'public HTTP '+r.status);const n=Number(r.headers?.get('content-length')||0);must(safeInt(n)&&n>=0&&n<=limit,'public content-length budget');
 const chunks=[];let total=0;must(r.body,'empty public body');for await(const c of r.body){total+=c.length;must(total<=limit,'public stream budget');chunks.push(Buffer.from(c))}
 must(total>0,'empty public artifact');stats.bytes+=total;return Buffer.concat(chunks,total)
}
function descriptorMap(m,x){
 must(m?.schema===SCHEMA&&same(m.identity,x.identity)&&m.identitySha256===x.identitySha256&&m.identitySha256===sha(Buffer.from(JSON.stringify(m.identity)))&&same(m.clockPolicy,x.clockPolicy)&&same(m.engineFiles,x.binding.engineFiles)&&m.producerRuntime===x.producerRuntime,'prior snapshot identity');
 strictUTC(m.generatedUtc);must(Array.isArray(m.tiers)&&same(m.tiers.map(t=>t.id),['archive','recent'])&&Array.isArray(m.checkpoints)&&m.checkpoints.length>=1&&m.checkpoints.length<=100,'prior descriptor shape');
 const by=new Map();let totalRaw=0,totalBytes=0;
 function put(d,kind){must(d&&hex(d.sha256)&&safeInt(d.bytes)&&d.bytes>=1,'artifact descriptor');const cp=kind==='checkpoint';
  if(cp)must(safeInt(d.day)&&d.day>=0&&d.day<=36525&&d.href===`checkpoints/${d.day}-${d.sha256}.json`&&d.bytes<=MAX_CP,'checkpoint descriptor');
  else must(d.href===`chunks/${d.sha256}.json.gz`&&d.bytes<=MAX_CHUNK&&hex(d.rawSha256)&&safeInt(d.rawBytes)&&d.rawBytes>0&&d.rawBytes<=MAX_RAW&&safeInt(d.count)&&d.count>=1&&d.count<=32,'chunk descriptor');
  const old=by.get(d.href);if(old){must(same(old,d),'descriptor conflict');return}by.set(d.href,d);totalBytes+=d.bytes;totalRaw+=cp?d.bytes:d.rawBytes;must(by.size<=LIMITS.descriptors&&totalBytes<=LIMITS.compressed&&totalRaw<=LIMITS.raw,'catalog total budget')
 }
 for(const t of m.tiers){must(Array.isArray(t.chunks)&&t.chunks.length>=1&&t.chunks.length<=LIMITS.descriptors,'tier size');for(const d of t.chunks)put(d,'chunk')}
 for(const d of m.checkpoints)put(d,'checkpoint');return {files:[...by.values()],totalRaw,totalBytes}
}
function checkDescriptorBody(b,d){must(b.length===d.bytes&&sha(b)===d.sha256,'public artifact digest/length')}
async function boundedBatch(arr,f){for(let i=0;i<arr.length;i+=LIMITS.concurrency){const settled=await Promise.allSettled(arr.slice(i,i+LIMITS.concurrency).map(f));const failed=settled.find(r=>r.status==='rejected');if(failed)throw failed.reason}}
async function restoreAtomic(out,body,name,dirNames,descs,base,stats,fetcher,validate){
 out=fresh(out);const tmp=out+'.incoming-'+nonce();fs.mkdirSync(path.dirname(out),{recursive:true});fs.mkdirSync(tmp);
 try{for(const n of dirNames)fs.mkdirSync(path.join(tmp,n));await boundedBatch(descs,async d=>{const b=await boundedGet(base+d.href,d.bytes,fetcher,{stats});checkDescriptorBody(b,d);fs.writeFileSync(path.join(tmp,d.href),b,{flag:'wx'})});
  fs.writeFileSync(path.join(tmp,name),body,{flag:'wx'});const v=await validate(tmp);fs.renameSync(tmp,out);return v
 }finally{if(fs.existsSync(tmp))fs.rmSync(tmp,{recursive:true,force:true})}
}
export async function restorePublicCheckpoint({out,x,asOf,fetcher=globalThis.fetch}){
 const stats={requests:0,bytes:0},body=await boundedGet(CP+'index.json',128*1024,fetcher,{stats}),m=JSON.parse(body),generated=strictUTC(m.generatedUtc);
 must(generated<=strictUTC(asOf),'public checkpoint ahead of build UTC');must(m?.schema==='living-mars-checkpoints-v1'&&Object.keys(x.binding).every(k=>same(m[k],x.binding[k]))&&m.producerRuntime===x.producerRuntime,'public Q21 identity');
 must(Array.isArray(m.shards)&&m.shards.length>=1&&m.shards.length<=288,'public checkpoint shard count');for(const d of m.shards)must(safeInt(d.day)&&d.day>=0&&d.day<=36525&&hex(d.sha256)&&d.href===`shards/${d.day}-${d.sha256}.json`&&safeInt(d.bytes)&&d.bytes>=1&&d.bytes<=64*1024,'public checkpoint descriptor');
 const p=await restoreAtomic(out,body,'index.json',['shards'],m.shards,CP,stats,fetcher,async dir=>{const p=q21Previous(dir,x);await x.runtime.validate([...p.byDay.values()].map(v=>v.cp));return p});
 return{p,report:{generatedUtc:m.generatedUtc,lastCompletedDay:m.lastCompletedDay,manifestSHA:sha(body),mathSha256:m.mathSha256,shards:m.shards.length,...stats}}
}
export async function restorePublicSnapshots({out,x,asOf,fetcher=globalThis.fetch}){
 const stats={requests:0,bytes:0},body=await boundedGet(SNAP+'manifest.json',MAX_INDEX,fetcher,{allowMissing:true,stats});
 if(!body)return {p:null,report:{present:false,manifestSHA:null,...stats}};const m=JSON.parse(body),d=descriptorMap(m,x);
 must(strictUTC(m.generatedUtc)<=strictUTC(asOf),'prior snapshot ahead of build UTC');
 const p=await restoreAtomic(out,body,'manifest.json',['chunks','checkpoints'],d.files,SNAP,stats,fetcher,async dir=>{const p=loadPrevious(dir,x);await x.runtime.validate(p.cps);return p});
 return{p,report:{present:true,manifestSHA:sha(body),generatedUtc:m.generatedUtc,coverage:m.coverage,files:d.files.length,rawDeclared:d.totalRaw,compressedDeclared:d.totalBytes,...stats}}
}
function scan(root){const files=new Map();let bytes=0;
 function walk(dir,base=''){for(const ent of fs.readdirSync(dir,{withFileTypes:true}).sort((a,b)=>a.name.localeCompare(b.name))){const rel=base+ent.name,f=path.join(dir,ent.name);must(!ent.isSymbolicLink()&&!/[\\\x00-\x1f]/.test(rel),'unsafe staged path');if(ent.isDirectory())walk(f,rel+'/');else{const s=fs.lstatSync(f);must(ent.isFile()&&s.nlink===1,'nonregular stage file');const b=fs.readFileSync(f);must(b.length===s.size,'stage file changed');bytes+=b.length;must(bytes<=LIMITS.site&&files.size<LIMITS.files,'site budget');files.set(rel,{bytes:b.length,sha256:sha(b)})}}}
 walk(root);return {files,bytes}}
function rootDigest(s){return sha(Buffer.from(JSON.stringify([...s.files])))}
function copyVerified(base,out,inventory){for(const [rel,d] of inventory.files){const f=path.join(out,rel);fs.mkdirSync(path.dirname(f),{recursive:true});fs.copyFileSync(path.join(base,rel),f,fs.constants.COPYFILE_EXCL);const b=fs.readFileSync(f);must(b.length===d.bytes&&sha(b)===d.sha256,'base file changed during copy')}}
const viewerFiles=['index.html','viewer.css','viewer.mjs','playback.mjs'];
function previewBytes(base,rel){const b=fs.readFileSync(path.join(base,'docs/research/Q-197',rel));if(rel==='viewer.mjs'){const s=b.toString('utf8'),from="new URL('../Q-196/'+edition+'/manifest.json',import.meta.url)";must(s.split(from).length===2,'Q197 adapter anchor');return Buffer.from(s.replace(from,"new URL('../../data/snapshots/manifest.json',import.meta.url)"))}return b}
export async function augmentStage({root,base,cache,out,browserExecutable,beforeCommit=()=>{}}){
 assertSeparate(root,[base,cache,out]);out=fresh(out);must(!fs.existsSync(path.join(base,SNAP))&&!fs.existsSync(path.join(base,PREVIEW)),'base path collision');
 const start=performance.now(),inventory=scan(base),tmp=out+'.incoming-'+nonce();fs.mkdirSync(path.dirname(out),{recursive:true});fs.mkdirSync(tmp);
 try{copyVerified(base,tmp,inventory);await stage({root,cache,out:path.join(tmp,SNAP),browserExecutable});
  fs.mkdirSync(path.join(tmp,PREVIEW),{recursive:true});for(const rel of viewerFiles)fs.writeFileSync(path.join(tmp,PREVIEW,rel),previewBytes(base,rel),{flag:'wx'});
  const candidate=scan(tmp),manifest=JSON.parse(fs.readFileSync(path.join(tmp,SNAP,'manifest.json'))),extra=new Set([SNAP+'manifest.json',...manifest.tiers.flatMap(t=>t.chunks.map(d=>SNAP+d.href)),...manifest.checkpoints.map(d=>SNAP+d.href),...viewerFiles.map(p=>PREVIEW+p)]);
  must(candidate.files.size===inventory.files.size+extra.size,'stage inventory count');for(const[rel,d]of candidate.files){const old=inventory.files.get(rel);if(old)must(same(old,d),'existing site byte changed');else must(extra.has(rel),'unexpected staged file')}
  for(const p of extra)must(candidate.files.has(p),'missing staged file');must(rootDigest(scan(base))===rootDigest(inventory),'base changed during stage');beforeCommit(candidate);fs.renameSync(tmp,out);return {files:candidate.files.size,bytes:candidate.bytes,baseFiles:inventory.files.size,baseBytes:inventory.bytes,baseSha256:rootDigest(inventory),candidateSha256:rootDigest(candidate),addedFiles:extra.size,addedBytes:candidate.bytes-inventory.bytes,elapsedMs:performance.now()-start,manifestSHA:sha(fs.readFileSync(path.join(out,SNAP,'manifest.json'))),coverage:manifest.coverage}
 }finally{if(fs.existsSync(tmp))fs.rmSync(tmp,{recursive:true,force:true})}
}
export async function produceCandidate({root=ROOT,base,work,out,asOf,browserExecutable=process.env.MARS_CHECKPOINT_CHROMIUM,fetcher=globalThis.fetch,beforeCommit=()=>{},allowBootstrap=false}){
 assertSeparate(root,[base,work,out]);work=fresh(work);out=fresh(out);fs.mkdirSync(work,{recursive:true});must(browserExecutable&&path.isAbsolute(browserExecutable),'explicit locked Chrome required');
 const x=await binding(root,browserExecutable);let cp,prior,baseIndex;try{must(x.runtime,'locked runtime required');const reference=JSON.parse(fs.readFileSync(path.join(root,'data/checkpoints/index.json')));must(x.identity.mathSha256===reference.mathSha256,'locked runtime vs canonical reference');baseIndex=q21Previous(path.join(base,CP),x);await x.runtime.validate([...baseIndex.byDay.values()].map(v=>v.cp));must(baseIndex.utc<=strictUTC(asOf)&&strictUTC(asOf)-baseIndex.utc<21600000,'base checkpoint generation stale/ahead');
  cp=await restorePublicCheckpoint({out:path.join(work,'public-checkpoints'),x,asOf,fetcher});prior=await restorePublicSnapshots({out:path.join(work,'snapshot-cache'),x,asOf,fetcher});must(prior.report.present||allowBootstrap,'no prior manifest: explicit first bootstrap required');
 }finally{await x.runtime?.close()}
 const r=await build({root,cache:path.join(work,'snapshot-cache'),asOf,browserExecutable,publishedCheckpointDir:path.join(work,'public-checkpoints')});must(r.stats.publishedSeedStatus==='compatible','public checkpoint not accepted');
 const staged=await augmentStage({root,base,cache:path.join(work,'snapshot-cache'),out,browserExecutable,beforeCommit});must(r.manifest.generatedUtc===asOf&&r.manifest.coverage.endUtcMs<=strictUTC(schedule(strictUTC(asOf)).plannedEndUtc),'candidate planned coverage');
 return{status:'staged-only',asOf,publicCheckpoint:cp.report,previousSnapshots:prior.report,baseCheckpointDay:baseIndex.index.lastCompletedDay,producer:r.stats,manifest:r.manifest,stage:staged}
}
// Last-moment deployment guard; nothing here writes remote resources.
export async function guardRelease({candidate,expectedPreviousSHA,now=Date.now(),expectedHead,currentHead,fetcher=globalThis.fetch}){
 must(hex(expectedHead)||/^[a-f0-9]{40}$/.test(expectedHead),'head pin');must(currentHead===expectedHead,'newer source code; no deploy');const generated=strictUTC(candidate.generatedUtc);must(now>=generated&&now-generated<6*3600000,'stale candidate; no deploy');
 const stats={requests:0,bytes:0},oldBody=await boundedGet(SNAP+'manifest.json',MAX_INDEX,fetcher,{allowMissing:true,stats});must((oldBody?sha(oldBody):null)===expectedPreviousSHA,'public predecessor changed; no deploy');
 if(oldBody){const old=JSON.parse(oldBody);must(same(old.identity,candidate.identity)&&old.identitySha256===candidate.identitySha256,'revision promotion requires separate review');must(strictUTC(old.generatedUtc)<=generated&&old.coverage.endModelMs<=candidate.coverage.endModelMs&&old.coverage.endUtcMs<=candidate.coverage.endUtcMs,'public timeline regression; no deploy')}
 return {status:'guard-passed-not-deployed',publicPredecessorSHA:oldBody?sha(oldBody):null,...stats}
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url){const [cmd,root,base,work,out]=process.argv.slice(2);must(cmd==='stage'&&root&&base&&work&&out,'usage: pipeline.mjs stage ROOT BASE_STAGE FRESH_WORK FRESH_OUT');const now=iso(Date.now()),r=await produceCandidate({root,base,work,out,asOf:now,allowBootstrap:process.env.MARS_LM09_BOOTSTRAP==='true'});const {manifest,...report}=r;const info={...report,identity:manifest.identitySha256,generatedUtc:manifest.generatedUtc,expectedPreviousSHA:r.previousSnapshots.manifestSHA};console.log(JSON.stringify(info));if(process.env.GITHUB_OUTPUT)fs.appendFileSync(process.env.GITHUB_OUTPUT,'generated='+manifest.generatedUtc+'\nidentity='+manifest.identitySha256+'\npredecessor='+(info.expectedPreviousSHA||'absent')+'\nmanifest_sha='+r.stage.manifestSHA+'\nguard='+JSON.stringify({generatedUtc:manifest.generatedUtc,identity:manifest.identity,identitySha256:manifest.identitySha256,coverage:manifest.coverage})+'\n')}
