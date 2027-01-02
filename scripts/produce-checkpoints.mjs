#!/usr/bin/env node
/** Q21 static checkpoint producer; never writes world.json, observation clock or simulation src.
 * SHA256 gives corruption/compatibility detection, not a signature authenticating an untrusted publisher.
 */
import fs from 'node:fs';
import path from 'node:path';
import {createHash,randomBytes} from 'node:crypto';
import {pathToFileURL} from 'node:url';
import {performance} from 'node:perf_hooks';
import {createServer} from 'node:http';
import {createRequire} from 'node:module';

export const SCHEMA='living-mars-checkpoints-v1';
export const PAYLOAD='living-mars-checkpoint-v1';
const STRIDE=128,CAP=36525,DAY=86400000,SHARD_MAX=64<<10,INDEX_MAX=128<<10;
const HEX=/^[0-9a-f]{64}$/;
export function sha(x){return createHash('sha256').update(x).digest('hex')}
const buf=(o)=>Buffer.from(JSON.stringify(o)+'\n','utf8');
function must(x,reason){if(!x)throw Error(reason)}
const read=(f,max)=>{must(fs.statSync(f).size<=max,'file too large');const b=fs.readFileSync(f);must(b.length<=max,'file too large');return b};
const load=(f,max)=>JSON.parse(read(f,max).toString('utf8'));
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
export function discoverEngineFiles(root){
  const found=new Set();
  function walk(rel){
    if(found.has(rel))return;
    must(/^src\/[A-Za-z0-9-]+\.js$/.test(rel),'unsupported engine module: '+rel);
    const code=fs.readFileSync(path.join(root,rel),'utf8');
    found.add(rel);
    // Current physics uses one-line static ESM imports. Fail closed on new import forms;
    // a future nested/re-export/dynamic graph warrants updating this preflight AND consumer.
    must(!/\bimport\s*\(/.test(code),'dynamic engine import needs identity review');
    for(const line of code.split(/\r?\n/)){
      if(!/^\s*(import\b|export\b.*\bfrom\s+['"])/.test(line))continue;
      const m=line.match(/^\s*(?:import\b.+?\bfrom\s*|export\b.+?\bfrom\s*|import\s*)['"](\.\/[A-Za-z0-9-]+\.js)['"]\s*;?\s*(?:\/\/.*)?$/);
      must(m,'unknown engine import: '+rel);
      walk(path.posix.join(path.posix.dirname(rel),m[1]));
    }
  }
  walk('src/world.js');walk('src/observation-clock.js');
  return [...found].sort();
}
export async function identity(root){
  root=path.resolve(root);
  const imp=(p)=>import(pathToFileURL(path.join(root,p)).href);
  const {CHECKPOINT_ENGINE_PATHS,mathFingerprintInput}=await imp('src/checkpoint-schema.js');
  const files=discoverEngineFiles(root);
  must(Array.isArray(CHECKPOINT_ENGINE_PATHS)&&same(files,CHECKPOINT_ENGINE_PATHS),'physics graph differs from consumer; update schema and tests');
  const engineFiles=files.map(f=>[f,sha(fs.readFileSync(path.join(root,f)))]);
  const worldRaw=fs.readFileSync(path.join(root,'data/world.json')),clockRaw=fs.readFileSync(path.join(root,'data/observation-clock.json'));
  const spec=JSON.parse(worldRaw),policy=JSON.parse(clockRaw),epoch=Date.parse(spec.epoch);
  const {createWorld}=await imp('src/world.js'),{createObservationClock}=await imp('src/observation-clock.js');
  must(spec.chapters?.length===1&&((spec.historyRevision==='co2-dry-reference-genesis-v1'&&spec.chapters[0].engine==='climate-v8')||(spec.historyRevision==='coupled-water-genesis-v1'&&spec.chapters[0].engine==='climate-v9')),'producer requires a unified pinned VIII or IX history');
  return {spec,epoch,clock:createObservationClock(epoch,policy),createWorld,binding:{worldSha256:sha(worldRaw),clockSha256:sha(clockRaw),engineSha256:sha(Buffer.from(JSON.stringify(engineFiles))),engineFiles,mathSha256:sha(Buffer.from(mathFingerprintInput(spec),'utf8'))}};
}

/** Optional actual Chromium producer, independent of Node's libm. Serve only immutable
 * public code paths from a temporary loopback HTTP server; never expose checkout or home.
 * MARS_CHECKPOINT_CHROMIUM=auto uses the explicit installed bundled Chromium.
 */
async function runtimeIdentity(root, browserExecutable){
 const x=await identity(root);
 if(!browserExecutable)return x;
 const allowed=new Map([...x.binding.engineFiles.map(([p])=>p),'src/checkpoint-schema.js'].map(rel=>['/'+rel,fs.readFileSync(path.join(root,rel))]));
 const server=createServer((req,res)=>{
   if(req.method!=='GET'){res.writeHead(405).end();return}
   if(req.url==='/'){res.writeHead(200,{'Content-Type':'text/html'}).end('<!doctype html><meta charset="utf-8"><title>Q21 local worker</title>');return}
   const data=allowed.get(req.url);
   if(!data){res.writeHead(404).end();return}
   res.writeHead(200,{'Content-Type':'text/javascript; charset=utf-8','Cache-Control':'no-store'}).end(data);
 });
 let browser;
 const close=async()=>{try{if(browser)await browser.close()}finally{if(server.listening)await new Promise(resolve=>server.close(resolve));}};
 try{
   await new Promise((resolve,reject)=>{server.once('error',reject);server.listen(0,'127.0.0.1',resolve)});
   const pw=createRequire(import.meta.url)('playwright');
   browser=await pw.chromium.launch({headless:true,...(browserExecutable==='auto'?{}:{executablePath:browserExecutable})});
   const context=await browser.newContext(),page=await context.newPage();
   await page.goto('http://127.0.0.1:'+server.address().port+'/');
   const fingerprint=await page.evaluate(async(spec)=>{
     const {createWorld}=await import('/src/world.js'),{mathFingerprintInput}=await import('/src/checkpoint-schema.js');
     window.q21={spec,createWorld,w:null};
     return mathFingerprintInput(spec);
   },x.spec);
   x.binding.mathSha256=sha(Buffer.from(fingerprint,'utf8'));
   x.runtime={
     reset:(cp)=>page.evaluate(cp=>{const q=window.q21;q.w=q.createWorld(q.spec,cp?{checkpoint:cp}:undefined)},cp??null),
     checkpoint:day=>page.evaluate(d=>window.q21.w.checkpoint(d),day),
     validate:arr=>page.evaluate(arr=>{const q=window.q21;for(const c of arr)q.createWorld(q.spec,{checkpoint:c})},arr),
     close, version:browser.version()
   };
   return x;
 }catch(e){await close();throw e}
}
async function validatedPrevious(cache,x){
 const p=previous(cache,x);
 if(x.runtime)await x.runtime.validate([...p.byDay.values()].map(v=>v.cp));
 return p;
}

export function daysFor(day){
 must(Number.isInteger(day)&&day>=0&&day<=CAP,'invalid cap/age');
 const days=Array.from({length:Math.floor(day/STRIDE)+1},(_,i)=>i*STRIDE);
 if(days.at(-1)!==day)days.push(day);return days;
}
const href=(day,digest)=>`shards/${day}-${digest}.json`;
const matchIdentity=(index,x)=>Object.keys(x.binding).every(k=>same(index[k],x.binding[k]));
function dayAt(x,utc){
 must(Number.isSafeInteger(utc)&&utc>=x.epoch,'pre-genesis/invalid UTC');
 return Math.floor((x.clock.modelAtUtc(utc)-x.epoch)/DAY);
}
function validateIndex(index,x){
 must(index?.schema===SCHEMA&&matchIdentity(index,x)&&index.strideDays===STRIDE&&index.coverageCapDay===CAP,'index identity');
 const utc=Date.parse(index.generatedUtc);
 must(Number.isSafeInteger(utc)&&index.generatedUtc===new Date(utc).toISOString(),'invalid timestamp');
 must(index.lastCompletedDay===dayAt(x,utc),'not a completed day');
 must(Array.isArray(index.shards)&&same(index.shards.map(s=>s.day),daysFor(index.lastCompletedDay)),'invalid day set');
 for(const s of index.shards)must(HEX.test(s.sha256)&&s.href===href(s.day,s.sha256)&&Number.isSafeInteger(s.bytes)&&s.bytes>0&&s.bytes<=SHARD_MAX,'invalid shard descriptor');
 return utc;
}
function checkedPayload(data,s,x){
 must(data.length===s.bytes&&sha(data)===s.sha256,'shard digest/size');
 const cp=JSON.parse(data);
 must(cp.schema===PAYLOAD&&cp.day===s.day&&cp.frame?.day===s.day&&cp.worldKey===JSON.stringify(x.spec),'payload identity');
 // Pass through the exact shared canonical restore guard (all stocks/journal/escape carries).
 if(!x.runtime)x.createWorld(x.spec,{checkpoint:cp});
 return cp;
}
export function previous(cache,x){
 const index=load(path.join(cache,'index.json'),INDEX_MAX),utc=validateIndex(index,x),byDay=new Map();
 for(const desc of index.shards){const data=read(path.join(cache,desc.href),SHARD_MAX);const cp=checkedPayload(data,desc,x);byDay.set(desc.day,{desc,cp});}
 return {index,utc,byDay};
}
const nonce=()=>randomBytes(8).toString('hex');
function writeAtomic(target,b){
 const tmp=target+'.temp-'+nonce();
 try{fs.writeFileSync(tmp,b,{flag:'wx'});fs.renameSync(tmp,target)}finally{if(fs.existsSync(tmp))fs.unlinkSync(tmp)}
}
function saveShard(cache,cp,x){
 const bytes=buf(cp),digest=sha(bytes),desc={day:cp.day,href:href(cp.day,digest),sha256:digest,bytes:bytes.length};
 must(bytes.length<=SHARD_MAX,'payload too large');
 checkedPayload(bytes,desc,x);
 const target=path.join(cache,desc.href);
 if(!fs.existsSync(target)||fs.statSync(target).size!==bytes.length||!fs.readFileSync(target).equals(bytes))writeAtomic(target,bytes); // repair corrupted content-addressed file
 return desc;
}
/** cache writable temp dir, asOf exact ISO UTC (tests may replay old times); no live publication.
 * beforeCommit optional test seam, not CLI controllable.
 */
export async function build({root,cache,asOf,beforeCommit=()=>{},forceFull=false,requiredPrevious=null,browserExecutable=process.env.MARS_CHECKPOINT_CHROMIUM}){
 const start=performance.now(),x=await runtimeIdentity(root,browserExecutable);
 try{return await buildBound({root,cache,asOf,beforeCommit,forceFull,requiredPrevious,x,start})}finally{await x.runtime?.close()}}
async function buildBound({root,cache,asOf,beforeCommit,forceFull,requiredPrevious,x,start}){
 const utc=Date.parse(asOf);must(Number.isSafeInteger(utc)&&new Date(utc).toISOString()===asOf,'expected exact ISO UTC');
 const target=dayAt(x,utc),expected=daysFor(target);
 cache=path.resolve(cache);
 // Forbid generated cache in source/data anywhere (except isolated staging writer below).
 must(cache!==path.resolve(root)&&!cache.startsWith(path.resolve(root,'src')+path.sep)&&cache!==path.resolve(root,'src')&&!cache.startsWith(path.resolve(root,'data')+path.sep)&&cache!==path.resolve(root,'data'),'cache must be a separate directory, not source/data');
 fs.mkdirSync(cache,{recursive:true});
 const lock=path.join(cache,'.producer-lock');fs.mkdirSync(lock);
 try{
   fs.mkdirSync(path.join(cache,'shards'),{recursive:true});
   let base,resetReason=null;
   try{base=await validatedPrevious(cache,x)}catch(e){resetReason=fs.existsSync(path.join(cache,'index.json'))?'rebuild: incompatible or damaged previous index/shard':'new cache';}
   // Never regress a validated same-identity cache, including same-day backwards real timestamp.
   must(!base||utc>=base.utc,'stale generation: refusing to replace newer index');
   if(requiredPrevious!==null){
     must(!forceFull&&base&&base.index.lastCompletedDay===requiredPrevious.day&&base.index.shards.at(-1).sha256===requiredPrevious.tipSha&&sha(read(path.join(cache,'index.json'),INDEX_MAX))===requiredPrevious.manifestSha,'required authenticated previous checkpoint is absent or changed; no cold fallback');
   }
   if(forceFull)base=undefined;
   const shards=[],warm=base?.byDay??new Map();
   let computed=0,reused=0,steps=0,engine,last,startedFrom;
   for(const d of expected){
     const old=warm.get(d);
     if(old){shards.push(old.desc);reused++;last=old.cp;engine=undefined;continue;}
     // If extending past previous tip, resume from actual prior tip even if it is not a permanent stride.
     const tip=base&&warm.get(base.index.lastCompletedDay);
     if(tip&&tip.cp.day<=d&&(!last||tip.cp.day>last.day)){last=tip.cp;engine=undefined}
     if(!engine){startedFrom=last?.day??0;if(x.runtime){await x.runtime.reset(last);engine=x.runtime;}else engine=x.createWorld(x.spec,last?{checkpoint:last}:undefined);}
     const cp=await engine.checkpoint(d);
     steps+=d-(last?.day??0);last=cp;shards.push(saveShard(cache,cp,x));computed++;
   }
   const index={schema:SCHEMA,...x.binding,producerRuntime:x.runtime?'Chromium '+x.runtime.version:'Node '+process.version,generatedUtc:asOf,lastCompletedDay:target,coverageCapDay:CAP,strideDays:STRIDE,shards};
   validateIndex(index,x);const bytes=buf(index);must(bytes.length<=INDEX_MAX,'index budget');
   // Write manifest LAST; a failed write leaves previous manifest and files useful.
   const check=shards.map(s=>checkedPayload(read(path.join(cache,s.href),SHARD_MAX),s,x));
   if(x.runtime)await x.runtime.validate(check);
   beforeCommit(index);
   writeAtomic(path.join(cache,'index.json'),bytes);
   return {index,computed,reused,steps,startedFrom:startedFrom??null,resetReason,elapsedMs:performance.now()-start,runtime:x.runtime?.version??'node '+process.version,bytes:bytes.length+shards.reduce((a,s)=>a+s.bytes,0)};
 }finally{fs.rmdirSync(lock)}
}
/** Construct a fresh deployment directory from precisely active refs, no cache history or secrets. */
export async function stage({root,cache,out,browserExecutable=process.env.MARS_CHECKPOINT_CHROMIUM}){
 const x=await runtimeIdentity(root,browserExecutable);
 try{return await stageBound({root,cache,out,x})}finally{await x.runtime?.close()}}
async function stageBound({root,cache,out,x}){
 const old=await validatedPrevious(path.resolve(cache),x);
 out=path.resolve(out);must(!fs.existsSync(out),'stage destination already exists');
 must(out!==path.resolve(root,'data')&&out!==path.resolve(root,'src'),'unsafe stage destination');
 const parent=path.dirname(out),tmp=out+'.temp-'+nonce();
 fs.mkdirSync(parent,{recursive:true});fs.mkdirSync(tmp);
 try{
   fs.mkdirSync(path.join(tmp,'shards'));
   for(const {desc} of old.byDay.values())fs.copyFileSync(path.join(cache,desc.href),path.join(tmp,desc.href),fs.constants.COPYFILE_EXCL);
   fs.copyFileSync(path.join(cache,'index.json'),path.join(tmp,'index.json'),fs.constants.COPYFILE_EXCL);
   const p=await validatedPrevious(tmp,x);must(same(p.index,old.index),'index was changed during staging');
   fs.renameSync(tmp,out);
   return {staged:out,lastCompletedDay:old.index.lastCompletedDay,files:1+old.index.shards.length,bytes:fs.statSync(path.join(out,'index.json')).size+old.index.shards.reduce((a,s)=>a+s.bytes,0)};
 }finally{if(fs.existsSync(tmp))fs.rmSync(tmp,{recursive:true,force:true})}
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url){
 const [cmd,root,arg,dest]=process.argv.slice(2);
 if(cmd==='id'&&root){const x=await runtimeIdentity(root,process.env.MARS_CHECKPOINT_CHROMIUM);try{console.log(sha(buf(x.binding)))}finally{await x.runtime?.close()}}
 else if(cmd==='build'&&root&&arg){const {index,...meta}=await build({root,cache:arg,asOf:dest??new Date().toISOString()});console.log(JSON.stringify({lastCompletedDay:index.lastCompletedDay,...meta}));}
 else if(cmd==='stage'&&root&&arg&&dest){console.log(JSON.stringify(await stage({root,cache:arg,out:dest})))}
 else throw Error('usage: producer.mjs id ROOT | build ROOT CACHE [UTC_ISO] | stage ROOT CACHE OUT');
}
