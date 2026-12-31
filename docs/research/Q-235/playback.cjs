/** Meaningful use of actual Q228 archive with restored source pins. No external/client solver. */
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),zlib=require('node:zlib'),{chromium}=require('playwright');
const first=path.resolve(process.argv[2]),out=process.argv[3],later=process.argv[4]&&path.resolve(process.argv[4]),base='/living-mars/preview/lm09-full/';
const types={'.html':'text/html','.js':'text/javascript','.mjs':'text/javascript','.css':'text/css','.json':'application/json','.gz':'application/gzip','.webp':'image/webp','.jpg':'image/jpeg','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const store=r=>path.join(r,'preview/lm09-full'),read=(r,n)=>fs.readFileSync(path.join(store(r),n)),j=(r,n)=>JSON.parse(read(r,n));
function archive(r){const h=j(r,'active.json'),id=h.active,d=j(r,'releases/'+id+'/release.json'),m=j(r,'releases/'+id+'/data/snapshots/manifest.json'),a=new Map(),rollups=j(r,'releases/'+id+'/data/snapshots/rollups/manifest.json');for(const t of m.tiers)for(const d of t.chunks)for(const x of JSON.parse(zlib.gunzipSync(read(r,'shared-chunks/'+d.sha256+'.json.gz'))).records)a.set(x.utcMs,x);return {h,id,d,m,a,rollups};}
const nearest=(a,u)=>[...a.keys()].sort((x,y)=>Math.abs(x-u)-Math.abs(y-u)||x-y)[0],day=(a,m,n)=>[...a.values()].find(x=>x.modelMs===m.coverage.startModelMs+n*86400000);
let root=first,requests=[],denied=[],checks=0;
const server=http.createServer((req,res)=>{
 let u=new URL(req.url,'http://127.0.0.1').pathname;if(u.endsWith('/favicon.ico'))return res.writeHead(204).end();
 if(!u.startsWith(base)){denied.push(u);return res.writeHead(404).end()}let n=u.slice(base.length)||'index.html';
 if(n.includes('..')||/(?:^|\/)(?:checkpoints|world\.js|checkpoint-cache\.js|water-replay\.js|hydrology\.js|simulation\.js)(?:\/|$)/.test(n)){denied.push(n);return res.writeHead(404).end()}
 const f=path.join(store(root),n);if(!fs.existsSync(f)||!fs.statSync(f).isFile()){denied.push(n);return res.writeHead(404).end()}const b=fs.readFileSync(f);requests.push({n,bytes:b.length});res.writeHead(200,{'Content-Type':types[path.extname(f)]||'application/octet-stream','Content-Length':b.length,'Cache-Control':'no-store'});res.end(b);
});
const eq=(a,b,m)=>{assert.deepEqual(a,b,m);checks++},ok=(a,m)=>{assert.ok(a,m);checks++};
const frame=p=>p.frameLocator('iframe:not(.candidate)'),ready=(p,id)=>p.waitForFunction(x=>document.documentElement.dataset.edition===x,id,{timeout:35000}),wait=(f,t)=>f.locator('html[data-static-utc="'+t+'"]').waitFor({timeout:20000}),evalF=(f,fn,args)=>f.locator('html').evaluate(fn,args);
async function seek(f,r,m){await f.locator('#archive-range').evaluate((e,s)=>{e.value=s;e.dispatchEvent(new Event('input',{bubbles:true}))},Math.floor((r.modelMs-m.coverage.startModelMs)/1000));await wait(f,r.utcMs)}
const status=f=>evalF(f,async()=>{let view,t=performance.now();for(;;){try{view=window.q211State.capture();break}catch(e){if(performance.now()-t>10000)throw e;await new Promise(r=>setTimeout(r,70));}}return {utc:+document.documentElement.dataset.staticUtc,model:+document.documentElement.dataset.staticFrame,temp:document.querySelector('#temperature').textContent,pressure:document.querySelector('#pressure').textContent,rollup:document.querySelector('#surface-observer').dataset.rollupStatus,compare:view.compare,table:document.querySelector('#compare-table').textContent,framePins:{manifest:new URL(location.href).searchParams.get('manifest'),rollups:new URL(location.href).searchParams.get('rollups')},revision:document.documentElement.dataset.q217Revision,canvasSame:window.__canvas===document.querySelector('#globe'),resourcesSame:window.__resources===window.q223Resources,journal:document.querySelectorAll('.journal-jump').length};});
(async()=>{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+base,proof=[];
 const browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE||process.env.MARS_CHECKPOINT_CHROMIUM,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});
 try{
 for(const width of (later?[390,320,1440]:[390])){
  root=first;const old=archive(first),n0=requests.length,err=[],p=await browser.newPage({viewport:{width,height:width===1440?900:720},deviceScaleFactor:width===1440?1:2,isMobile:width!==1440,hasTouch:width!==1440,reducedMotion:'reduce'}),start=Date.parse(old.m.generatedUtc);
  p.on('pageerror',e=>err.push(String(e)));await p.route('**/*',r=>new URL(r.request().url()).origin===new URL(url).origin?r.continue():(denied.push(r.request().url()),r.abort()));await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc},start);
  await p.goto(url);await ready(p,old.id);let f=frame(p);await wait(f,nearest(old.a,start));const opening=await status(f);
  eq(opening.utc,nearest(old.a,start),'exact current row');eq(opening.rollup,'ready');eq(opening.framePins.manifest,old.d.files['data/snapshots/manifest.json'].sha256);eq(opening.framePins.rollups,old.d.files['data/snapshots/rollups/manifest.json'].sha256);
  ok(await evalF(f,()=>document.documentElement.scrollWidth<=innerWidth+1),'width');
  await f.locator('#origin').click();await wait(f,old.m.coverage.startUtcMs);let gen=await status(f);eq(gen.model,old.m.coverage.startModelMs);
  // Real archive transport buttons and timelapse. Must move only to published rows.
  await f.locator('#archive-next').click();await wait(f,day(old.a,old.m,1).utcMs);
  await f.locator('#archive-prev').click();await wait(f,old.m.coverage.startUtcMs);
  if(await f.locator('#rotate').getAttribute('aria-pressed')==='true')await f.locator('#rotate').click();await f.locator('#archive-speed').selectOption('4');await f.locator('#archive-play').click();
  await f.locator('html').evaluate(e=>new Promise((resolve,reject)=>{let t=performance.now(),a=e.dataset.staticFrame;let loop=()=>{if(e.dataset.staticFrame!==a)resolve(true);else if(performance.now()-t>10000)reject(Error('play did not advance'));else setTimeout(loop,50)};loop()}));
  await f.locator('#archive-play').click();const played=await status(f);ok(played.model>gen.model&&old.a.has(played.utc),'timelapse exact row');
  // Day 2/4 exact A-B, complete journal, actual map/resource identity.
  if(await f.locator('#rotate').getAttribute('aria-pressed')==='true')await f.locator('#rotate').click();
  await f.locator('#comparison').evaluate(e=>e.open=true);await seek(f,day(old.a,old.m,2),old.m);await f.locator('#compare-a-capture').click();await seek(f,day(old.a,old.m,4),old.m);await f.locator('#compare-b-capture').click();
  await f.locator('#origin').click();await wait(f,old.m.coverage.startUtcMs);await evalF(f,()=>{window.__canvas=document.querySelector('#globe');window.__resources=window.q223Resources});
  await f.locator('html[data-journal-head="ready"]').waitFor({timeout:25000});const pre=await status(f);ok(pre.compare.frames&&pre.journal>0&&pre.rollup==='ready','A/B and journal ready');
  eq(pre.framePins,opening.framePins,'same source pins');let swap=null;
  if(later){
   const next=archive(later);ok(next.h.retained.includes(old.id),'old pinned edition retained');
   root=later;await p.evaluate(t=>window.testUtc=t,Date.parse(next.m.generatedUtc));const req0=requests.length;
   await p.locator('#refresh').click();await ready(p,next.id);await wait(f,old.m.coverage.startUtcMs);const after=await status(f);
   eq(after.revision,next.id,'new data pin installed');eq(after.framePins,opening.framePins,'old document URL/pins preserved');eq(after.compare,pre.compare,'exact A/B retained');eq(after.table,pre.table,'comparison bytes retained');eq(after.model,gen.model);eq(after.temp,gen.temp);eq(after.pressure,gen.pressure);eq(after.canvasSame,true);eq(after.resourcesSame,true);eq(await p.locator('iframe').count(),1);ok(after.journal>=pre.journal,'new journal available');
   // Force current from recovered server data, then reject a stale rollback pointer.
   await f.locator('#live').click();await wait(f,nearest(next.a,Date.parse(next.m.generatedUtc)));let current=await status(f);eq(current.utc,nearest(next.a,Date.parse(next.m.generatedUtc)));ok(current.utc>old.m.coverage.endUtcMs);eq(current.rollup,'ready');
   root=first;await p.locator('#refresh').click();await p.waitForFunction(()=>document.querySelector('#release-status').textContent.includes('Сохранена прежняя редакция'));eq(await p.locator('html').getAttribute('data-edition'),next.id);root=later;
   swap={active:next.id,previous:old.id,sourceOld:old.d.sourceCommit,sourceNew:next.d.sourceCommit,currentUtc:current.utc,oldCoverage:old.m.coverage.endUtcMs,requests:requests.length-req0,oldPins:opening.framePins,oneFrame:true,compare:after.compare};
  }
  eq(err,[]);await p.close();proof.push({width,opening,played,pre:{utc:pre.utc,compare:pre.compare,journal:pre.journal},swap,requests:requests.length-n0});
 }
 eq(denied,[]);const r={status:'PASS',checks,report:proof,requests:requests.length,bytes:requests.reduce((n,x)=>n+x.bytes,0),denied,browser:browser.version()};fs.writeFileSync(out,JSON.stringify(r,null,2)+'\n');console.log(JSON.stringify({checks,requests:requests.length,denied}));
 }finally{await browser.close();server.close()}
})().catch(e=>{console.error(e);server.close();process.exitCode=1});
