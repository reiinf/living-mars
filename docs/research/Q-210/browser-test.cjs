const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),zlib=require('node:zlib'),crypto=require('node:crypto'),{chromium}=require('playwright');
const site=path.resolve(process.argv[2]),out=process.argv[3],base=process.argv[4]||'/living-mars/',preview='preview/lm09-full/',store=path.join(site,preview);
const read=n=>fs.readFileSync(path.join(store,n)),json=n=>JSON.parse(read(n)),head=json('active.json'),ids=[head.previous,head.active].filter(Boolean),release=ids.map(id=>json('releases/'+id+'/release.json')),manifests=ids.map(id=>json('releases/'+id+'/data/snapshots/manifest.json'));
const rows=manifests.map(m=>{const a=new Map();for(const t of m.tiers)for(const d of t.chunks){const b=read('shared-chunks/'+d.sha256+'.json.gz');for(const r of JSON.parse(zlib.gunzipSync(b)).records){if(a.has(r.utcMs))assert.deepEqual(a.get(r.utcMs),r);a.set(r.utcMs,r)}}return a});
let checks=0,common=0,requests=[],denied=0,externalDenied=0,servedBytes=0,selected=0,fault='',browser;
const eq=(a,b,m)=>{assert.deepEqual(a,b,m);checks++},ok=(a,m)=>{assert.ok(a,m);checks++};
if(ids.length>1)for(const [u,r] of rows[0])if(rows[1].has(u)){eq(rows[1].get(u),r);common++}
const types={'.html':'text/html','.js':'text/javascript','.mjs':'text/javascript','.css':'text/css','.json':'application/json','.gz':'application/gzip','.jpg':'image/jpeg','.webp':'image/webp','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const served=(r,b,type,headers={})=>{servedBytes+=b.length;r.writeHead(200,{'Content-Type':type,'Content-Length':b.length,'Cache-Control':'no-store',...headers});r.end(b)};
const server=http.createServer((req,res)=>{
 const pathname=new URL(req.url,'http://127.0.0.1').pathname;
 if(!pathname.startsWith(base)){denied++;return res.writeHead(404).end()}
 let rel=pathname.slice(base.length);if(rel===preview)rel+='index.html';if(rel==='favicon.ico')return res.writeHead(204).end();
 requests.push(rel);if(!rel.startsWith(preview)){denied++;return res.writeHead(404).end()}
 rel=rel.slice(preview.length);
 if(rel==='active.json'){
  if(fault==='offline-pointer')return res.writeHead(503).end();
  if(fault==='bad-pointer')return served(res,Buffer.from('{"schema":"living-mars-static-head-v1","active":"../world.js"}'),'application/json');
  return served(res,Buffer.from(JSON.stringify({schema:head.schema,active:ids[selected],previous:selected===1?ids[0]:null})),'application/json');
 }
 if(fault==='corrupt-descriptor'&&rel==='releases/'+ids[1]+'/release.json')return served(res,Buffer.from('{}'),'application/json');
 const newFrame=(req.headers.referer||'').includes('/releases/'+ids[1]+'/');
 if(fault==='corrupt-chunk'&&rel.startsWith('shared-chunks/')&&newFrame)return served(res,Buffer.from('bad'),'application/gzip');
 if(fault==='missing-rollups'&&rel==='releases/'+ids[1]+'/data/snapshots/rollups/manifest.json')return res.writeHead(404).end();
 const f=path.join(store,rel);
 if(!fs.existsSync(f)||!fs.statSync(f).isFile()||/(?:^|\/)(?:checkpoints|world\.js|checkpoint-cache\.js|water-replay\.js|hydrology\.js)(?:\/|$)/.test(rel)){
  denied++;return res.writeHead(404).end();
 }
 served(res,fs.readFileSync(f),types[path.extname(f)]||'application/octet-stream');
});
const nearest=(i,u)=>[...rows[i].keys()].sort((a,b)=>Math.abs(a-u)-Math.abs(b-u)||a-b)[0];
const fmt=(x,n)=>x.toLocaleString('ru-RU',{minimumFractionDigits:n,maximumFractionDigits:n}).replace('-','−');
const active=p=>p.frameLocator('iframe:not(.candidate)');
const waitReady=(p,id)=>p.waitForFunction(x=>document.documentElement.dataset.edition===x,id,{timeout:35000});
const status=(p,t)=>p.waitForFunction(x=>document.querySelector('#release-status').textContent.includes(x),t,{timeout:35000});
const setClock=(p,t)=>p.evaluate(x=>window.testUtc=x,t);
async function telemetry(p,i,expected){
 let f=active(p);
 if(expected!==undefined)await f.locator('html[data-static-utc="'+expected+'"]').waitFor({timeout:15000});
 const u=Number(await f.locator('html').getAttribute('data-static-utc')),r=rows[i].get(u);ok(r,'exact UTC');
 eq(await f.locator('html').getAttribute('data-static-frame'),String(r.modelMs));eq(await f.locator('#archive-time').getAttribute('datetime'),new Date(u).toISOString());
 for(const [id,n,x] of [['pressure',3,r.s.pressure],['temperature',2,r.s.temp],['oxygen',4,r.s.oxygenPct],['water',2,r.s.wet*100],['life',2,r.s.living*100]])eq(await f.locator('#'+id).textContent(),fmt(x,n),id);
 eq(await f.locator('html').evaluate(x=>x.scrollWidth>innerWidth+1),false);
 eq(await f.locator('#surface-observer').getAttribute('data-rollup-status'),'ready');
 await f.locator('#interval').evaluate(e=>e.open=true);await f.locator('#interval[data-end-model-ms="'+r.modelMs+'"]').waitFor();
 eq(await f.locator('#interval').getAttribute('data-end-model-ms'),String(r.modelMs));return r;
}
async function failKeep(p,f){
 fault=f;await p.locator('#refresh').click();await status(p,'Сохранена прежняя редакция');await p.waitForFunction(()=>!document.querySelector('#refresh').disabled);
 eq(await p.locator('html').getAttribute('data-edition'),ids[0],f);eq(await p.locator('iframe').count(),1);await telemetry(p,0);fault='';
}
(async()=>{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+base+preview;
 browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});
 const runs=[],start=Date.parse(manifests[0].generatedUtc),next=ids.length>1?Date.parse(manifests[1].generatedUtc):null;
 for(const width of [1440,390,320]){
  selected=0;fault='';const p=await browser.newPage({viewport:{width,height:900},reducedMotion:'reduce'}),errors=[],n0=requests.length,b0=servedBytes,c0=checks;
  p.on('pageerror',e=>errors.push(String(e)));await p.route('**/*',r=>new URL(r.request().url()).origin===new URL(url).origin?r.continue():(externalDenied++,r.abort()));await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc},start);
  await p.goto(url);await waitReady(p,ids[0]);await telemetry(p,0,nearest(0,start));
  const old=active(p);
  if(width===1440){
   // Exercise lazy paths (relief + static ice-map + real CTX and optional art).
   await old.locator('#regional-atlas').scrollIntoViewIfNeeded();await old.locator('#regional-atlas[data-state="ready"]').waitFor({timeout:30000});
   await old.locator('[data-atlas-mode="overview"]').click();await old.locator('#regional-atlas[data-state="ready"][data-mode="overview"]').waitFor({timeout:30000});
   await old.locator('#ice-context').evaluate(e=>e.open=true);await old.locator('#ice-context[data-state="ready"]').waitFor({timeout:30000});
   await old.locator('#impact-plan-open').click();await old.locator('#ctx-map[data-state="ready"]').waitFor({timeout:30000});
   await old.locator('#ctx-map[data-scenario-state="ready"]').waitFor({timeout:30000});await old.locator('#impact-dialog-close').click();
   ok(requests.some(r=>r.includes('/shared-assets/')&&r.endsWith('/regional-atlas/manifest.json')),'real regional asset route');
   ok(requests.some(r=>r.includes('/shared-assets/')&&r.endsWith('/ice-context/index.json')),'real ice asset route');
   ok(requests.some(r=>r.includes('/shared-assets/')&&r.endsWith('/context/elysium-ctx-48m.webp')),'real CTX asset route');
   ok(requests.some(r=>r.includes('/shared-assets/')&&r.endsWith('/context/scenario/impact-art-v1.webp')),'artistic scenario asset route');
  }
  // Exercise actual globe, zoom and layers. Assets must load under the shared pool, not legacy root or release.
  await old.locator('#plus').click();await old.locator('#rotate').click();ok(['true','false'].includes(await old.locator('#rotate').getAttribute('aria-pressed')));
  await old.locator('#origin').click();await telemetry(p,0,manifests[0].coverage.startUtcMs);
  if(ids.length>1){
   await setClock(p,next);selected=1;
   if(width===1440){for(const f of ['offline-pointer','bad-pointer','corrupt-descriptor','corrupt-chunk','missing-rollups'])await failKeep(p,f)}
   await p.locator('#refresh').click();await waitReady(p,ids[1]);await telemetry(p,1,manifests[0].coverage.startUtcMs);
   await active(p).locator('#live').click();await telemetry(p,1,nearest(1,next));
   await active(p).locator('#archive-range').evaluate(e=>{e.value=e.max;e.dispatchEvent(new Event('input',{bubbles:true}))});
   await telemetry(p,1,manifests[1].coverage.endUtcMs);
   selected=0;await p.locator('#refresh').click();await status(p,'Сохранена прежняя редакция');eq(await p.locator('html').getAttribute('data-edition'),ids[1]);
   selected=1;await setClock(p,manifests[1].coverage.endUtcMs+3600000);await active(p).locator('#live').click();await telemetry(p,1,manifests[1].coverage.endUtcMs);
   ok((await active(p).locator('#static-status').textContent()).includes('покрытие закончилось'));
  }
  eq(errors,[],'no unhandled errors');eq(await p.locator('iframe').count(),1);
  const rr=requests.slice(n0);ok(rr.some(x=>x.startsWith(preview+'shared-assets/')&&x.endsWith('/mars-viking.jpg')),'real globe map shared');
  ok(rr.some(x=>x.startsWith(preview+'shared-chunks/')),'pooled exact data');
  ok(!rr.some(x=>/releases\/[a-f0-9]+\/(?:assets|data\/snapshots\/(?:rollups\/)?chunks)\//.test(x)),'no duplicate route');
  runs.push({width,checks:checks-c0,requests:rr.length,bytes:servedBytes-b0});await p.close();
 }
 // Fresh shell cannot fallback to local physics on total pointer failure.
 fault='offline-pointer';const p=await browser.newPage();await p.goto(url);await status(p,'Нет проверенной редакции');eq(await p.locator('iframe').count(),0);await p.close();
 eq(denied,0,'unexpected network requests');eq(externalDenied,0,'no external traffic');
 ok(!requests.some(r=>/\/(?:world\.js|checkpoint-cache\.js|water-replay\.js|hydrology\.js)(?:\/|$)|\/checkpoints\//.test(r)),'no preview solver or server checkpoint requests');
 const result={status:'PASS',checks,chrome:browser.version(),requests:requests.length,servedBytes,denied,externalDenied,exactOverlapRecords:common,editions:ids,runs,clientSolverRequests:0,assetRequests:requests.filter(r=>r.startsWith(preview+'shared-assets/')).length,poolChunkRequests:requests.filter(r=>r.startsWith(preview+'shared-chunks/')).length};
 console.log(JSON.stringify(result,null,2));if(out)fs.writeFileSync(out,JSON.stringify(result,null,2)+'\n');
})().catch(e=>{console.error(e);process.exitCode=1}).finally(async()=>{await browser?.close();server.close()});
