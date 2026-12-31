/** Actual Chrome, full nested static preview. No browser solver calls admitted. */
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),zlib=require('node:zlib'),{chromium}=require('playwright');
const root=path.resolve(process.argv[2]),out=process.argv[3],base='/living-mars/preview/lm09-full/',store=path.join(root,'preview/lm09-full');
const j=p=>JSON.parse(fs.readFileSync(path.join(store,p))),ptr=j('active.json'),id=ptr.active,m=j('releases/'+id+'/data/snapshots/manifest.json'),rr=new Map();
for(const t of m.tiers)for(const d of t.chunks)for(const x of JSON.parse(zlib.gunzipSync(fs.readFileSync(path.join(store,'shared-chunks',d.sha256+'.json.gz')))).records)rr.set(x.utcMs,x);
const times=[...rr.keys()].sort((a,b)=>a-b),last=times.at(-1),start=Date.parse(m.generatedUtc),nearest=u=>times.reduce((a,b)=>Math.abs(a-u)<=Math.abs(b-u)?a:b);
let denied=[],requests=[],checks=0;
const type={'.html':'text/html','.js':'text/javascript','.mjs':'text/javascript','.css':'text/css','.json':'application/json','.gz':'application/gzip','.webp':'image/webp','.jpg':'image/jpeg','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const server=http.createServer((req,res)=>{
 let u=new URL(req.url,'http://127.0.0.1').pathname;if(u.endsWith('/favicon.ico'))return res.writeHead(204).end();
 if(!u.startsWith(base)){denied.push(u);return res.writeHead(404).end()}
 let n=u.slice(base.length)||'index.html';
 if(/(?:^|\/)(?:checkpoints|world\.js|checkpoint-cache\.js|water-replay\.js|hydrology\.js|simulation\.js)(?:\/|$)/.test(n)||n.includes('..')){denied.push(n);return res.writeHead(404).end()}
 const f=path.join(store,n);if(!fs.existsSync(f)||!fs.statSync(f).isFile()){denied.push(n);return res.writeHead(404).end()}
 const b=fs.readFileSync(f);requests.push(n);res.writeHead(200,{'Content-Type':type[path.extname(f)]||'application/octet-stream','Content-Length':b.length,'Cache-Control':'no-store'});res.end(b);
});
const eq=(a,b)=>{assert.deepEqual(a,b);checks++},ok=x=>{assert.ok(x);checks++};
(async()=>{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+base,report=[];
 const browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE||process.env.MARS_CHECKPOINT_CHROMIUM,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});
 try{
 for(const width of [390,320,1440]){
  const p=await browser.newPage({viewport:{width,height:width===1440?900:720},deviceScaleFactor:width===1440?1:2,isMobile:width!==1440,hasTouch:width!==1440,reducedMotion:'reduce'}),errors=[],n0=requests.length;
  p.on('pageerror',e=>errors.push(String(e)));await p.route('**/*',r=>new URL(r.request().url()).origin===new URL(url).origin?r.continue():(denied.push(r.request().url()),r.abort()));
  await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc},start);
  const f=p.frameLocator('iframe:not(.candidate)'),wait=t=>f.locator('html[data-static-utc="'+t+'"]').waitFor({timeout:30000}),state=async()=>f.locator('html').evaluate(e=>({utc:+e.dataset.staticUtc,model:+e.dataset.staticFrame,temperature:document.querySelector('#temperature').textContent,pressure:document.querySelector('#pressure').textContent,rollup:document.querySelector('#surface-observer').dataset.rollupStatus,body:document.body.textContent.slice(0,2000),width:e.scrollWidth,inner:innerWidth}));
  await p.goto(url);await p.waitForFunction(x=>document.documentElement.dataset.edition===x,id);await wait(nearest(start));
  const before=await state();eq(before.utc,nearest(start));eq(before.rollup,'ready');ok(before.width<=before.inner+1);
  // More than 24h beyond coverage. No extrapolation, no newly generated row.
  await p.evaluate(t=>window.testUtc=t,m.coverage.endUtcMs+48*3600000);
  await f.locator('#live').click();await wait(last);await p.locator('#refresh').click();
  await p.waitForFunction(()=>document.querySelector('#release-status').textContent.includes('Покрытие закончилось'));
  let frozen=await state();eq(frozen.utc,last);eq(frozen.model,rr.get(last).modelMs);eq(frozen.rollup,'ready');
  await p.evaluate(t=>window.testUtc=t,m.coverage.endUtcMs+96*3600000);await f.locator('#live').click();await wait(last);
  const after=await state();eq(after.model,frozen.model);eq(after.temperature,frozen.temperature);eq(after.pressure,frozen.pressure);
  // New cold context at expired time.
  const cold=await browser.newPage({viewport:{width,height:720},deviceScaleFactor:1,reducedMotion:'reduce'});
  cold.on('pageerror',e=>errors.push(String(e)));await cold.route('**/*',r=>new URL(r.request().url()).origin===new URL(url).origin?r.continue():(denied.push(r.request().url()),r.abort()));
  await cold.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc},m.coverage.endUtcMs+96*3600000);
  await cold.goto(url);await cold.waitForFunction(x=>document.documentElement.dataset.edition===x,id);const cf=cold.frameLocator('iframe:not(.candidate)');
  await cf.locator('html[data-static-utc="'+last+'"]').waitFor({timeout:30000});
  eq(await cf.locator('#temperature').textContent(),frozen.temperature);eq(await cf.locator('#pressure').textContent(),frozen.pressure);
  ok((await cold.locator('#release-status').textContent()).includes('Покрытие закончилось'));
  eq(errors,[]);await cold.close();await p.close();report.push({width,before:before.utc,last,model:frozen.model,pressure:frozen.pressure,temperature:frozen.temperature,requests:requests.length-n0});
 }
 eq(denied,[]);fs.writeFileSync(out,JSON.stringify({status:'PASS',checks,report,requests:requests.length,denied,browser:browser.version(),coverageEnd:m.coverage.endUtcMs,last,uniqueRows:rr.size},null,2)+'\n');
 console.log(JSON.stringify({checks,requests:requests.length,last,denied}));
 }finally{await browser.close();server.close()}
})().catch(e=>{console.error(e);server.close();process.exitCode=1});
