const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),zlib=require('node:zlib'),crypto=require('node:crypto'),{chromium}=require('playwright');
const stage=path.resolve(process.argv[2]),out=process.argv[3],head=JSON.parse(fs.readFileSync(path.join(stage,'active.json'))),ids=[head.previous,head.active];
const read=p=>fs.readFileSync(path.join(stage,p)),json=p=>JSON.parse(read(p));
const manifests=ids.map(id=>json('releases/'+id+'/data/snapshots/manifest.json'));
const releases=ids.map(id=>json('releases/'+id+'/release.json'));
const withRollups=releases.every(r=>'data/snapshots/rollups/manifest.json' in r.files);
const foreignDescriptor=Buffer.from(JSON.stringify({...releases[1],identity:'f'.repeat(64)})),foreignId=crypto.createHash('sha256').update(foreignDescriptor).digest('hex');
const rows=ids.map((id,i)=>{const a=new Map();for(const t of manifests[i].tiers)for(const d of t.chunks)for(const r of JSON.parse(zlib.gunzipSync(read('releases/'+id+'/data/snapshots/'+d.href))).records){if(a.has(r.utcMs))assert.deepEqual(a.get(r.utcMs),r);a.set(r.utcMs,r)}return a});
let common=0;for(const [u,r] of rows[0])if(rows[1].has(u)){assert.deepEqual(rows[1].get(u),r);common++}
let selected=0,fault='',candidateManifestReads=0,pause=null,requests=[],denied=0,bytes=0;
const types={'.html':'text/html','.js':'text/javascript','.mjs':'text/javascript','.css':'text/css','.json':'application/json','.gz':'application/gzip','.jpg':'image/jpeg','.webp':'image/webp','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const server=http.createServer(async(req,res)=>{
 const rel=new URL(req.url,'http://127.0.0.1').pathname.slice(1)||'index.html';requests.push(rel);
 const send=(b,type='application/json')=>{bytes+=b.length;res.writeHead(200,{'Content-Type':type,'Cache-Control':'no-store','Content-Length':b.length});res.end(b)};
 if(rel==='active.json'){
  if(fault==='offline-pointer')return res.writeHead(503).end();
  if(fault==='identity')return send(Buffer.from(JSON.stringify({schema:'living-mars-static-head-v1',active:foreignId,previous:ids[0]})));
  if(fault==='bad-pointer')return send(Buffer.from('{"schema":"living-mars-static-head-v1","active":"../world.js"}'));
  return send(Buffer.from(JSON.stringify({schema:'living-mars-static-head-v1',active:ids[selected],previous:selected===1?ids[0]:null})))
 }
 if(rel==='releases/'+foreignId+'/release.json'&&fault==='identity')return send(foreignDescriptor);
 if(rel.startsWith('releases/')){
  const [,id,...rest]=rel.split('/'),suffix=rest.join('/'),i=ids.indexOf(id);
  if(i<0||(!(suffix in releases[i].files)&&suffix!=='release.json')){denied++;return res.writeHead(404).end()}
  if(i===1){
   if(fault==='descriptor'&&suffix==='release.json')return send(Buffer.from('{}'));
   if(suffix==='data/snapshots/manifest.json'){candidateManifestReads++;if(fault==='manifest'&&candidateManifestReads>=2)return send(Buffer.from('{}'))}
   if(fault==='chunk'&&suffix.startsWith('data/snapshots/chunks/'))return send(Buffer.from('bad'),'application/gzip');
   if(fault==='sidecar'&&suffix==='data/snapshots/rollups/manifest.json')return send(Buffer.from('{}'));
   if(fault==='sidecar-chunk'&&suffix.startsWith('data/snapshots/rollups/chunks/'))return send(Buffer.from('bad'),'application/gzip');
   if(fault==='wait'&&suffix==='index.html'){await new Promise(r=>pause=r)}
  }
 }else if(!['index.html','switcher.mjs','policy.json','favicon.ico'].includes(rel)){denied++;return res.writeHead(404).end()}
 if(rel==='favicon.ico')return res.writeHead(204).end();
 const f=path.join(stage,rel);if(!fs.existsSync(f)||!fs.statSync(f).isFile()){denied++;return res.writeHead(404).end()}
 send(fs.readFileSync(f),types[path.extname(f)]||'application/octet-stream');
});
let browser,checks=0;
const eq=(a,b,m)=>{assert.deepEqual(a,b,m);checks++},ok=(a,m)=>{assert.ok(a,m);checks++};
const waitReady=async(p,id)=>p.waitForFunction(x=>document.documentElement.dataset.edition===x,id,{timeout:35000});
const status=async(p,part)=>p.waitForFunction(x=>document.querySelector('#release-status').textContent.includes(x),part,{timeout:35000});
const active=p=>p.frameLocator('iframe:not(.candidate)');
const date=s=>Date.parse(s),start=date('2026-12-31T07:00:00Z'),next=date('2027-01-01T07:00:00Z');
const fmt=(x,n)=>x.toLocaleString('ru-RU',{minimumFractionDigits:n,maximumFractionDigits:n}).replace('-','−');
async function telemetry(p,i,expected){
 let f=active(p);
 if(expected!==undefined)await f.locator('html[data-static-utc="'+expected+'"]').waitFor({timeout:15000});
 const u=Number(await f.locator('html').getAttribute('data-static-utc')),r=rows[i].get(u);
 ok(r,'exact published UTC');
 eq(await f.locator('html').getAttribute('data-static-frame'),String(r.modelMs));
 eq(await f.locator('#archive-time').getAttribute('datetime'),new Date(u).toISOString());
 for(const [id,n,x] of [['pressure',3,r.s.pressure],['temperature',2,r.s.temp],['oxygen',4,r.s.oxygenPct],['water',2,r.s.wet*100],['life',2,r.s.living*100]])eq(await f.locator('#'+id).textContent(),fmt(x,n),id);
 eq(await f.locator('html').evaluate(x=>x.scrollWidth>innerWidth+1),false);
 eq(await p.locator('iframe:not(.candidate)').count(),1);
 if(withRollups){eq(await f.locator('#surface-observer').getAttribute('data-rollup-status'),'ready','exact surface history');await f.locator('#interval').evaluate(e=>e.open=true);await f.locator('#interval[data-end-model-ms="'+r.modelMs+'"]').waitFor();eq(await f.locator('#interval').getAttribute('data-end-model-ms'),String(r.modelMs));}
 return r;
}
async function setClock(p,t){await p.evaluate(x=>window.testUtc=x,t)}
async function button(p){await p.locator('#refresh').click()}
async function failKeep(p,f){
 fault=f;candidateManifestReads=0;await button(p);await p.waitForFunction(()=>!document.querySelector('#refresh').disabled);await status(p,'Сохранена прежняя редакция');eq(await p.locator('html').getAttribute('data-edition'),ids[0],f);eq(await p.locator('iframe').count(),1);await telemetry(p,0);fault='';
}
(async()=>{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+'/';
 browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});
 const runs=[];
 for(const width of [1440,390,320]){
  selected=0;fault='';const p=await browser.newPage({viewport:{width,height:900},reducedMotion:'reduce'}),errors=[];
  p.on('pageerror',e=>errors.push(String(e)));
  await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc},start);
  await p.goto(url);await waitReady(p,ids[0]);await telemetry(p,0,start);
  // Archive selected before update, retained across candidate load and same-identity handoff.
  const epoch=manifests[0].coverage.startUtcMs;
  await active(p).locator('#origin').click();await telemetry(p,0,epoch);
  await setClock(p,next);
  selected=1;
  if(width===1440){
   await failKeep(p,'offline-pointer');await failKeep(p,'bad-pointer');await failKeep(p,'identity');await failKeep(p,'descriptor');await failKeep(p,'manifest');await failKeep(p,'chunk');if(withRollups){await failKeep(p,'sidecar');await failKeep(p,'sidecar-chunk');}
   // Candidate late or not yet generated, no replacement.
   await setClock(p,next-1);await failKeep(p,'');await setClock(p,manifests[1].coverage.endUtcMs+1);await failKeep(p,'');await setClock(p,next);
   // Exact fine-grain historical cursor may age out of the recent tier; no nearest-frame substitution on edition switch.
   const omitted=[...rows[0].values()].find(r=>r.utcMs<start&&!rows[1].has(r.utcMs));
   ok(omitted,'old fine cursor was not retained in new recent tier');
   await active(p).locator('#archive-range').evaluate((e,seconds)=>{e.value=seconds;e.dispatchEvent(new Event('input',{bubbles:true}))},Math.floor((omitted.modelMs-manifests[0].coverage.startModelMs)/1000));
   await telemetry(p,0,omitted.utcMs);await failKeep(p,'');ok((await p.locator('#release-status').textContent()).includes('Точный кадр отсутствует'));
   await active(p).locator('#origin').click();await telemetry(p,0,epoch);
   // Candidate in-flight: old UI remains fully visible and accepts clicks; user changed archive cursor => reject stale selection.
   fault='wait';await button(p);await status(p,'Проверяем новую редакцию');await p.waitForFunction(()=>document.querySelector('iframe.candidate'));eq(await p.locator('iframe').count(),2);eq(await p.locator('html').getAttribute('data-edition'),ids[0]);
   // old edition must be able to navigate using immutable prior path after published pointer already changed.
   await active(p).locator('#archive-day').fill('2');await active(p).locator('#archive-day').press('Enter');
   const d2=[...rows[0].values()].find(r=>r.modelMs===manifests[0].coverage.startModelMs+86400000);
   await telemetry(p,0,d2.utcMs);while(!pause)await new Promise(r=>setTimeout(r,10));pause();pause=null;
   await status(p,'Сохранена прежняя редакция');eq(await p.locator('html').getAttribute('data-edition'),ids[0]);fault='';
   await active(p).locator('#origin').click();await telemetry(p,0,epoch);
  }
  await button(p);await waitReady(p,ids[1]);await telemetry(p,1,epoch);eq(await p.locator('iframe').count(),1);
  // Future coverage is real data; ordinary Now observes nearest stored frame.
  await active(p).locator('#live').click();await telemetry(p,1,next);
  await active(p).locator('#archive-range').evaluate(e=>{e.value=e.max;e.dispatchEvent(new Event('input',{bubbles:true}))});
  await telemetry(p,1,manifests[1].coverage.endUtcMs);
  // Globe controls and exact model footer still function on new edition.
  await active(p).locator('#plus').click();await active(p).locator('#zoom').evaluate(x=>x.textContent);
  await active(p).locator('#rotate').click();ok(['true','false'].includes(await active(p).locator('#rotate').getAttribute('aria-pressed')));
  // Pointer rollback and offline retain new exact selected frame.
  selected=0;await button(p);await status(p,'Сохранена прежняя редакция');eq(await p.locator('html').getAttribute('data-edition'),ids[1]);
  selected=1;fault='offline-pointer';await button(p);await status(p,'Сохранена прежняя редакция');await telemetry(p,1,manifests[1].coverage.endUtcMs);
  fault='';await setClock(p,manifests[1].coverage.endUtcMs+3600000);await active(p).locator('#live').click();await telemetry(p,1,manifests[1].coverage.endUtcMs);
  ok((await active(p).locator('#static-status').textContent()).includes('покрытие закончилось'));
  // Failed candidates intentionally emit expected console errors, never unhandled page errors.
  eq(errors,[],'unhandled page errors');
  runs.push({width,checks,ready:true});await p.close();
 }
 // Fresh bootstrap with unavailable pointer does not create solver, epoch or invented frame.
 fault='offline-pointer';const p=await browser.newPage();
 await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc},start);
 await p.goto(url);await status(p,'Нет проверенной редакции');eq(await p.locator('iframe').count(),0);
 eq(await p.locator('html').getAttribute('data-edition'),null);await p.close();
 eq(denied,0,'unexpected network requests');
 ok(!requests.some(r=>/\/(?:(?:world\.js|checkpoint-cache\.js|hydrology\.js|water-replay\.js)$|checkpoints\/)/.test(r)),'no physical modules or checkpoint seeds requested');
 const result={status:'PASS',checks,chrome:browser.version(),requests:requests.length,bytes,denied,exactOverlapRecords:common,editions:ids,runs,withRollups,clientSolverRequests:0,tests:'bootstrap, preserved archive and exact telemetry, warm handoff, bad pointer/descriptor/manifest/chunk, unavailable and late generation, cursor race, rollback, coverage exhaustion'};
 console.log(JSON.stringify(result,null,2));if(out)fs.writeFileSync(out,JSON.stringify(result,null,2)+'\n');
})().catch(e=>{console.error(e);process.exitCode=1}).finally(async()=>{pause?.();await browser?.close();server.close()});
