/** Same actual viewer entry point and telemetry guard; no full genesis replay
 * on compatible warm builds. Independent exact daily replay has already
 * validated all newly produced anchors and tip before this smoke.
 */
import http from 'node:http';
import fs from 'node:fs';
import path from 'node:path';
import {createRequire} from 'node:module';
import assert from 'node:assert/strict';
import {runtime} from '../../../.github/checkpoints/policy.mjs';
assert.equal(process.argv.length,3,'usage: viewer-smoke.mjs STAGED-SITE');
const site=fs.realpathSync(process.argv[2]),exe=process.env.MARS_CHECKPOINT_CHROMIUM;
assert(exe&&path.isAbsolute(exe),'explicit Chrome binary required');
const types={'.html':'text/html','.js':'text/javascript','.css':'text/css','.json':'application/json','.webp':'image/webp','.jpg':'image/jpeg','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const server=http.createServer((req,res)=>{
 let f;try{
  const pathname=decodeURIComponent(new URL(req.url,'http://127.0.0.1').pathname);
  if(!pathname.startsWith('/living-mars/')||req.method!=='GET')throw Error();
  f=fs.realpathSync(path.resolve(site,pathname.slice('/living-mars/'.length)||'index.html'));
  if(!f.startsWith(site+path.sep)||!fs.statSync(f).isFile())throw Error();
 }catch{res.writeHead(404).end();return}
 res.writeHead(200,{'Content-Type':types[path.extname(f)]||'application/octet-stream','Cache-Control':'no-store'});
 fs.createReadStream(f).on('error',()=>res.destroy()).pipe(res);
});
let browser;
try{
 await new Promise((ok,fail)=>{server.once('error',fail);server.listen(0,'127.0.0.1',ok)});
 const origin='http://127.0.0.1:'+server.address().port;
 const {chromium}=createRequire(import.meta.url)('playwright');
 browser=await chromium.launch({executablePath:exe,headless:true});assert.equal(browser.version(),runtime.chrome);
 const ctx=await browser.newContext({serviceWorkers:'block'}),page=await ctx.newPage();
 await ctx.route('**/*',r=>new URL(r.request().url()).origin===origin?r.continue():r.abort());
 await page.goto(origin+'/living-mars/');await page.waitForSelector('html[data-ready=true],html[data-ready=limited]',{timeout:60000});
 const report=await page.evaluate(async({chrome})=>{
  const get=async p=>{const r=await fetch(p);if(!r.ok)throw Error('missing '+p);return new Uint8Array(await r.arrayBuffer())};
  const parse=b=>JSON.parse(new TextDecoder().decode(b)),index=parse(await get('./data/checkpoints/index.json'));
  const wb=await get('./data/world.json'),cb=await get('./data/observation-clock.json'),spec=parse(wb),policy=parse(cb);
  const {createWorld,DAY}=await import('./src/world.js'),{mathFingerprintInput,CHECKPOINT_STRIDE}=await import('./src/checkpoint-schema.js');
  const {createCheckpointWorld,sha256,validateManifest}=await import('./src/checkpoint-cache.js'),{createObservationClock}=await import('./src/observation-clock.js');
  const epoch=Date.parse(spec.epoch),clock=createObservationClock(epoch,policy),now=Date.now();
  function must(ok,msg){if(!ok)throw Error(msg)}
  validateManifest(index,clock,now,{world:await sha256(wb),clock:await sha256(cb)});
  must(index.producerRuntime==='Chromium '+chrome&&index.mathSha256===await sha256(mathFingerprintInput(spec)),'browser runtime/signature mismatch');
  const viewer=await createCheckpointWorld({spec,worldBytes:wb,clockPolicy:policy,clockBytes:cb,now:()=>now});
  const plans=[[index.shards[0],epoch],[index.shards.at(-1),clock.modelAtUtc(Date.parse(index.generatedUtc))]];
  if(index.shards.length>2){const m=index.shards[1];plans.splice(1,0,[m,epoch+m.day*DAY])}
  for(const [d,ms] of plans){
   const b=await get('./data/checkpoints/'+d.href);must(d.bytes===b.length&&d.sha256===await sha256(b),'anchor bytes mismatch');
   const cp=parse(b),w=createWorld(spec,{checkpoint:cp}),ranges=[[ms,ms]];
   await viewer.prepare(ranges);viewer.pin(ranges);must(JSON.stringify(viewer.sample(ms))===JSON.stringify(w.sample(ms)),'actual viewer differs from verified anchor');
  }
  const stats=viewer.cacheStats,days=Math.floor((clock.modelAtUtc(now)-epoch)/DAY);
  must(stats.mode===(days<CHECKPOINT_STRIDE?'local':'static')&&!stats.indexError,'unexpected actual viewer fallback');
  if(index.lastCompletedDay>=CHECKPOINT_STRIDE)must(stats.hits>0,'actual viewer never restored a checkpoint');
  must(/[0-9]/.test(document.querySelector('#pressure').textContent),'site telemetry unavailable');
  return {renderer:document.documentElement.dataset.ready,mode:stats.mode,tip:index.lastCompletedDay,comparedSamples:plans.length,fullGenesisReplay:false,hits:stats.hits};
 },{chrome:runtime.chrome});
 console.log(JSON.stringify(report));
}finally{try{await browser?.close()}finally{if(server.listening)await new Promise(ok=>server.close(ok))}}
