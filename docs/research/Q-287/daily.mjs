/** Independent daily canonical replay. One fresh locked Chromium; warm suffix only. */
import fs from 'node:fs/promises';
import {createServer} from 'node:http';
import {createRequire} from 'node:module';
import path from 'node:path';
import assert from 'node:assert/strict';
import {sha} from '../../../scripts/produce-checkpoints.mjs';
import {reference,runtime} from '../../../.github/checkpoints/policy.mjs';
const utf8=b=>new TextDecoder('utf-8',{fatal:true}).decode(b);
export async function replayDaily({root,now,exe,out,prior,first,last,sparse}){
 const {x,source}=await reference(root,now);
 assert(Number.isSafeInteger(first)&&Number.isSafeInteger(last)&&first>=0&&first<=last+1&&last<=36525);
 assert.equal(first,prior===null?0:prior.day+1);
 if(first>last)return {steps:0,files:[]};
 const allowed=new Map(await Promise.all([...x.binding.engineFiles.map(([p])=>p),'src/checkpoint-schema.js'].map(async p=>['/'+p,await fs.readFile(path.join(root,p))])));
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
  browser=await pw.chromium.launch({executablePath:exe,headless:true});
  assert.equal(browser.version(),runtime.chrome);
  const c=await browser.newContext({serviceWorkers:'block'});await c.route('**/*',r=>new URL(r.request().url()).origin===origin?r.continue():r.abort());
  const page=await c.newPage();await page.goto(origin+'/');
  await page.evaluate(async({spec,prior,mathSha})=>{
   const {createWorld}=await import('/src/world.js');const {mathFingerprintInput}=await import('/src/checkpoint-schema.js');
   const hash=async s=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',new TextEncoder().encode(s)))).map(x=>x.toString(16).padStart(2,'0')).join('');
   if(await hash(mathFingerprintInput(spec))!==mathSha)throw Error('wrong runtime');
   window.q287World=createWorld(spec,prior?{checkpoint:prior}:undefined);
  },{spec:x.spec,prior,mathSha:source.mathSha256});
  const files=[];
  for(let base=first;base<=last;base+=128){
   const rows=await page.evaluate(({base,end})=>Array.from({length:end-base+1},(_,i)=>JSON.stringify(window.q287World.checkpoint(base+i))+'\n'),{base,end:Math.min(base+127,last)});
   for(const [i,t] of rows.entries()){
    const day=base+i,b=Buffer.from(t),digest=sha(b),href='shards/'+day+'-'+digest+'.json';
    assert(b.length>0&&b.length<=65536);
    const cp=JSON.parse(utf8(b));assert.equal(cp.day,day);x.createWorld(x.spec,{checkpoint:cp});
    if(sparse.has(day)){
     const d=sparse.get(day);assert.equal(d.href,href);assert.equal(d.sha256,digest);assert.equal(d.bytes,b.length);
    }
    await fs.writeFile(path.join(out,href),b,{flag:'wx'});
    files.push({day,href,sha256:digest,bytes:b.length});
   }
  }
  return {files,steps:last-(prior?.day??0)};
 }finally{try{await browser?.close()}finally{if(server.listening)await new Promise(ok=>server.close(ok))}}
}
