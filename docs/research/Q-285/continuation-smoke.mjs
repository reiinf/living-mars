/** Independent browser continuation oracle for a warm staged sparse checkpoint release.
 * This is not an active workflow; do not use externally supplied checkpoints.
 * The prior is the same trusted previous verified release that was restored before build.
 */
import fs from 'node:fs/promises';
import path from 'node:path';
import assert from 'node:assert/strict';
import {createServer} from 'node:http';
import {createRequire} from 'node:module';
import {sha} from '../../../scripts/produce-checkpoints.mjs';
import {reference,verifyIndex,runtime} from '../../../.github/checkpoints/policy.mjs';
const utf8=b=>new TextDecoder('utf-8',{fatal:true}).decode(b);
async function read(dir,desc){
 const b=await fs.readFile(path.join(dir,desc.href));
 assert.equal(b.length,desc.bytes);assert.equal(sha(b),desc.sha256);
 return {bytes:b,cp:JSON.parse(utf8(b))};
}
export async function verifyContinuation({root,previousDir,nextDir,now,browserExecutable,trustedManifestSha}){
 const {x,source}=await reference(root,now);
 const oldBytes=await fs.readFile(path.join(previousDir,'index.json'));
 assert.match(trustedManifestSha??'',/^[0-9a-f]{64}$/);assert.equal(sha(oldBytes),trustedManifestSha,'prior release pin');
 const old=JSON.parse(utf8(oldBytes)),
  fresh=JSON.parse(utf8(await fs.readFile(path.join(nextDir,'index.json'))));
 verifyIndex(old,x,source,now);verifyIndex(fresh,x,source,now);
 assert(Date.parse(old.generatedUtc)<=Date.parse(fresh.generatedUtc));
 assert(old.lastCompletedDay<=fresh.lastCompletedDay);
 const map=new Map(old.shards.map(s=>[s.day,s]));
 let reused=0,appended=0;
 const previous=await Promise.all(old.shards.map(async desc=>[desc.day,await read(previousDir,desc)]));
 const prior=new Map(previous).get(old.lastCompletedDay).cp;
 const target=[];
 for(const s of fresh.shards){
  const n=await read(nextDir,s),priorDesc=map.get(s.day);
  if(priorDesc){
   assert.deepEqual(s,priorDesc);assert(n.bytes.equals(new Map(previous).get(s.day).bytes));reused++;
  }else{
   assert(s.day>old.lastCompletedDay,'new or rewritten historical anchor');target.push({day:s.day,cp:n.cp});appended++;
  }
 }
 // The old final non-stride checkpoint is no longer a public anchor; still
 // retained in the previous trusted edition for the independent continuation.
 const allowed=new Map(await Promise.all([...x.binding.engineFiles.map(([p])=>p),'src/checkpoint-schema.js']
  .map(async p=>['/'+p,await fs.readFile(path.join(root,p))])));
 const server=createServer((req,res)=>{
  if(req.method!=='GET'){res.writeHead(405).end();return}
  if(req.url==='/'){res.writeHead(200,{'Content-Type':'text/html'}).end('<!doctype html><meta charset="utf-8">');return}
  const b=allowed.get(req.url);
  if(!b){res.writeHead(404).end();return}
  res.writeHead(200,{'Content-Type':'text/javascript','Cache-Control':'no-store'}).end(b);
 });
 let browser;try{
  await new Promise((ok,fail)=>{server.once('error',fail);server.listen(0,'127.0.0.1',ok)});
  const origin='http://127.0.0.1:'+server.address().port;
  const pw=createRequire(import.meta.url)('playwright');
  browser=await pw.chromium.launch({executablePath:browserExecutable,headless:true});
  assert.equal(browser.version(),runtime.chrome);
  const c=await browser.newContext({serviceWorkers:'block'});await c.route('**/*',r=>new URL(r.request().url()).origin===origin?r.continue():r.abort());
  const page=await c.newPage();await page.goto(origin+'/');
  const result=await page.evaluate(async({spec,previous,prior,target,mathSha})=>{
   const {createWorld}=await import('/src/world.js');
   const {mathFingerprintInput}=await import('/src/checkpoint-schema.js');
   const hash=async s=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',new TextEncoder().encode(s)))).map(x=>x.toString(16).padStart(2,'0')).join('');
   if(await hash(mathFingerprintInput(spec))!==mathSha)throw Error('wrong runtime');
   // Strict old payload validation without history computation. Only the new
   // suffix is solved independently, in one fresh browser world.
   for(const [,r] of previous)createWorld(spec,{checkpoint:r.cp});
   const w=createWorld(spec,{checkpoint:prior});let count=0;
   for(const t of target){
    if(JSON.stringify(w.checkpoint(t.day))!==JSON.stringify(t.cp))throw Error('warm smoke mismatch at day '+t.day);
    count++;
   }
   return {count,steps:target.length?target.at(-1).day-prior.day:0};
  },{spec:x.spec,previous:previous.map(([d,r])=>[d,{cp:r.cp}]),prior,target,mathSha:fresh.mathSha256});
  assert.equal(result.count,appended);
  return {reused,appended,steps:result.steps,from:old.lastCompletedDay,to:fresh.lastCompletedDay};
 }finally{try{await browser?.close()}finally{if(server.listening)await new Promise(ok=>server.close(ok))}}
}
