/** Exact locked Chromium math runtime for current Actions. Only immutable
 * public code modules served over temporary loopback and no external network. */
import fs from 'node:fs';import path from 'node:path';import {createServer} from 'node:http';import {createRequire} from 'node:module';import {createHash} from 'node:crypto';
const sha=x=>createHash('sha256').update(x).digest('hex');
export async function lockedRuntime(root,x,executablePath){
 const policy=JSON.parse(fs.readFileSync(path.join(root,'.github/checkpoints/runtime.json')));
 if(process.versions.node!==policy.node)throw Error('locked Node version mismatch');
 const pw=createRequire(import.meta.url)('playwright'),ver=createRequire(import.meta.url)('playwright/package.json').version;
 if(ver!==policy.playwright)throw Error('locked Playwright version mismatch');
 const allowed=new Map([...x.binding.engineFiles.map(([p])=>p),'src/checkpoint-schema.js'].map(rel=>['/'+rel,fs.readFileSync(path.join(root,rel))]));
 const server=createServer((req,res)=>{if(req.method!=='GET'){res.writeHead(405).end();return}
  if(req.url==='/'){res.writeHead(200,{'Content-Type':'text/html','Cache-Control':'no-store'}).end('<!doctype html><meta charset="utf-8"><title>Locked Q196 local producer</title>');return}
  const b=allowed.get(req.url);if(!b){res.writeHead(404).end();return}res.writeHead(200,{'Content-Type':'text/javascript; charset=utf-8','Cache-Control':'no-store'}).end(b)
 });
 let browser;const close=async()=>{try{if(browser)await browser.close()}finally{if(server.listening)await new Promise(r=>server.close(r))}};
 try{
  await new Promise((resolve,reject)=>{server.once('error',reject);server.listen(0,'127.0.0.1',resolve)});
  browser=await pw.chromium.launch({headless:true,executablePath});if(browser.version()!==policy.chrome)throw Error('locked Chrome version mismatch');
  const context=await browser.newContext(),base='http://127.0.0.1:'+server.address().port;
  await context.route('**/*',route=>route.request().url().startsWith(base+'/')?route.continue():route.abort());const page=await context.newPage();await page.goto(base+'/');
  const fingerprint=await page.evaluate(async spec=>{const{createWorld}=await import('/src/world.js'),{mathFingerprintInput}=await import('/src/checkpoint-schema.js');window.q196={spec,createWorld,w:null};return mathFingerprintInput(spec)},x.spec);
  x.binding.mathSha256=sha(Buffer.from(fingerprint,'utf8'));
  return{version:browser.version(),close,genesis:()=>page.evaluate(()=>{const q=window.q196;return q.createWorld(q.spec).checkpoint(0)}),
   reset:cp=>page.evaluate(cp=>{const q=window.q196;q.w=q.createWorld(q.spec,{checkpoint:cp})},cp),
   validate:arr=>page.evaluate(arr=>{const q=window.q196;for(const c of arr)q.createWorld(q.spec,{checkpoint:c})},arr),
   sampleBatch:arr=>page.evaluate(arr=>{const q=window.q196;return arr.map(t=>q.w.sample(t))},arr),
   checkpoint:day=>page.evaluate(day=>window.q196.w.checkpoint(day),day),computedThrough:()=>page.evaluate(()=>window.q196.w.computedThrough())}
 }catch(e){await close();throw e}
}
