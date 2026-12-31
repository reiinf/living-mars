/** Exact actual static routes under project Pages prefix; no external requests or deployment. */
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),zlib=require('node:zlib'),crypto=require('node:crypto'),{chromium}=require('playwright');
const work=path.resolve(process.argv[2]),out=process.argv[3],base='/living-mars/',full=path.join(work,'full'),candidate=path.join(work,'candidate'),conservative=path.join(work,'conservative');
const types={'.html':'text/html','.js':'text/javascript','.mjs':'text/javascript','.css':'text/css','.json':'application/json','.md':'text/plain','.gz':'application/gzip','.npz':'application/octet-stream','.webp':'image/webp','.jpg':'image/jpeg','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const j=(r,n)=>JSON.parse(fs.readFileSync(path.join(r,n))),digest=b=>crypto.createHash('sha256').update(b).digest('hex');
let root=full,requests=[],external=[],checks=0;
const server=http.createServer((req,res)=>{
 let u=decodeURIComponent(new URL(req.url,'http://127.0.0.1').pathname);if(u.endsWith('/favicon.ico'))return res.writeHead(204).end();
 if(!u.startsWith(base)){requests.push({path:u,status:404});return res.writeHead(404).end()}
 let n=u.slice(base.length)||'index.html';if(n.endsWith('/'))n+='index.html';if(n.includes('..'))return res.writeHead(404).end();
 const f=path.join(root,n);
 if(!fs.existsSync(f)||!fs.statSync(f).isFile()){requests.push({path:n,status:404});return res.writeHead(404,{'Content-Type':'text/plain'}).end('Not found')}
 const b=fs.readFileSync(f);requests.push({path:n,status:200,bytes:b.length,sha256:digest(b)});res.writeHead(200,{'Content-Type':types[path.extname(f)]||'application/octet-stream','Content-Length':b.length,'Cache-Control':'no-store'});res.end(b);
});
const eq=(a,b,m)=>{assert.deepEqual(a,b,m);checks++},ok=(a,m)=>{assert.ok(a,m);checks++};
const wait=ms=>new Promise(r=>setTimeout(r,ms));
const text=(p,s)=>p.locator(s).textContent();
const q21=j(full,'data/checkpoints/index.json'),now=Date.parse(q21.generatedUtc);
function archive(root){const r=path.join(root,'preview/lm09-full'),p=j(r,'active.json'),id=p.active,d=j(r,'releases/'+id+'/release.json'),m=j(r,'releases/'+id+'/data/snapshots/manifest.json'),a=new Map();for(const t of m.tiers)for(const x of t.chunks)for(const v of JSON.parse(zlib.gunzipSync(fs.readFileSync(path.join(r,'shared-chunks',x.sha256+'.json.gz')))).records)a.set(v.utcMs,v);return {p,id,d,m,a}}
const ar=archive(full),day=(n)=>[...ar.a.values()].find(x=>x.modelMs===ar.m.coverage.startModelMs+n*86400000);
const nearest=(a,u)=>[...a.keys()].sort((x,y)=>Math.abs(x-u)-Math.abs(y-u)||x-y)[0];
async function newPage(browser,origin,width=390,clock=now){
 const p=await browser.newPage({viewport:{width,height:width===1440?900:720},deviceScaleFactor:1,reducedMotion:'reduce'}),errors=[];
 p.on('pageerror',e=>errors.push(String(e)));await p.route('**/*',r=>new URL(r.request().url()).origin===origin?r.continue():(external.push(r.request().url()),r.abort()));
 await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc},clock);return {p,errors};
}
function evidenceFrom(n0){const r=requests.slice(n0);return {paths:[...new Set(r.filter(x=>x.status===200).map(x=>x.path))].sort(),missing:[...new Set(r.filter(x=>x.status===404).map(x=>x.path))].sort(),requests:r.length,bytes:r.reduce((n,x)=>n+(x.bytes||0),0)}}
async function legacy(browser,origin){
 const n0=requests.length,{p,errors}=await newPage(browser,origin);
 try{
  await p.goto(origin+base);await p.waitForSelector('html[data-ready=true],html[data-ready=limited]',{timeout:60000});
  const read=()=>p.evaluate(()=>({ready:document.documentElement.dataset.ready,pressure:document.querySelector('#pressure').textContent,temp:document.querySelector('#temperature').textContent,time:document.querySelector('#archive-time').getAttribute('datetime'),width:document.documentElement.scrollWidth,inner:innerWidth}));
  let live=await read();ok(/[0-9]/.test(live.pressure),'legacy current data');ok(live.width<=live.inner+1,'legacy mobile width');
  await p.locator('#origin').click();await p.waitForFunction(()=>document.querySelector('#origin').getAttribute('aria-pressed')==='true'&&/\d/.test(document.querySelector('#pressure').textContent));await wait(250);const genesis=await read();
  await p.locator('#comparison').evaluate(e=>e.open=true);await p.locator('#compare-a-capture').click();await p.locator('#live').click();await p.waitForFunction(()=>document.querySelector('#live').getAttribute('aria-pressed')==='true');await wait(350);await p.locator('#compare-b-capture').click();
  const compare=await p.locator('#compare-table').textContent();ok(compare.length>70,'legacy comparison populated');
  // actual asset links root: existing global map + elevation and exact journal remain reachable.
  await p.locator('[data-layer="elevation"]').click();await p.locator('#height-status').waitFor({state:'attached'});await wait(250);const assets=await p.evaluate(()=>({layer:document.querySelector('#globe').dataset.layer,src:document.querySelector('#height-status').textContent,journal:document.querySelectorAll('.journal-jump').length}));
  eq(errors,[],'legacy JS errors');return {live,genesis,compare,assets,net:evidenceFrom(n0)};
 }finally{await p.close()}
}
async function preview(browser,origin){
 const n0=requests.length,{p,errors}=await newPage(browser,origin,390,Date.parse(ar.m.generatedUtc));
 try{
  await p.goto(origin+base+'preview/lm09-full/');await p.waitForFunction(x=>document.documentElement.dataset.edition===x,ar.id,{timeout:35000});
  const f=p.frameLocator('iframe:not(.candidate)'),waitFrame=t=>f.locator('html[data-static-utc="'+t+'"]').waitFor({timeout:20000}),seek=async n=>{let v=day(n);await f.locator('#archive-range').evaluate((e,s)=>{e.value=s;e.dispatchEvent(new Event('input',{bubbles:true}))},Math.floor((v.modelMs-ar.m.coverage.startModelMs)/1000));await waitFrame(v.utcMs)};
  await waitFrame(nearest(ar.a,Date.parse(ar.m.generatedUtc)));let current=await f.locator('html').evaluate(e=>({utc:+e.dataset.staticUtc,model:+e.dataset.staticFrame,temp:document.querySelector('#temperature').textContent,pressure:document.querySelector('#pressure').textContent}));eq(current.utc,nearest(ar.a,Date.parse(ar.m.generatedUtc)));
  if(await f.locator('#rotate').getAttribute('aria-pressed')==='true')await f.locator('#rotate').click();
  await f.locator('#origin').click();await waitFrame(ar.m.coverage.startUtcMs);await f.locator('#comparison').evaluate(e=>e.open=true);await seek(2);await f.locator('#compare-a-capture').click();await seek(4);await f.locator('#compare-b-capture').click();await f.locator('#origin').click();await waitFrame(ar.m.coverage.startUtcMs);
  const a=await f.locator('html').evaluate(async e=>{let x,t=performance.now();for(;;){try{x=window.q211State.capture();break}catch(e){if(performance.now()-t>10000)throw e;await new Promise(r=>setTimeout(r,70));}}return {utc:+e.dataset.staticUtc,model:+e.dataset.staticFrame,compare:x.compare,table:document.querySelector('#compare-table').textContent,rollup:document.querySelector('#surface-observer').dataset.rollupStatus,resources:!!window.q223Resources}});
  ok(a.compare.frames&&a.rollup==='ready'&&a.resources,'preview actual A/B, rollup and renderer');eq(a.utc,ar.m.coverage.startUtcMs);
  // Old retained descriptor and manifest direct route (no reconstruction).
  const old=ar.p.previous,oldD=j(root,'preview/lm09-full/releases/'+old+'/release.json');
  const pin=await p.evaluate(async x=>{const b=await fetch('releases/'+x.id+'/release.json'),m=await fetch('releases/'+x.id+'/data/snapshots/manifest.json');const h=async r=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',await r.arrayBuffer())),v=>v.toString(16).padStart(2,'0')).join('');return{descriptor:await h(b),manifest:await h(m)}},{id:old});eq(pin.descriptor,old);eq(pin.manifest,oldD.manifestSha256);
  eq(errors,[]);const net=evidenceFrom(n0);ok(!net.paths.some(n=>/(?:^|\/)(?:checkpoints|world\.js|checkpoint-cache\.js|water-replay\.js|hydrology\.js)(?:\/|$)/.test(n)),'new preview no solver/seed');return {current,compare:a,pin,net};
 }finally{await p.close()}
}
async function standalone(browser,origin,kind){
 const n0=requests.length,{p,errors}=await newPage(browser,origin,1440);let proof;
 try{
  if(kind==='Q64'){
   await p.goto(origin+base+'docs/research/Q-64/index.html');await p.locator('#valles').click();await p.locator('#result[data-state="error"]').waitFor({timeout:25000});proof={status:await text(p,'#status'),state:await p.locator('#result').getAttribute('data-state')};ok(proof.status.includes('Fixture unavailable'),'baseline Q64 missing disposable fixture documented');
  }else if(kind==='Q205'){
   await p.goto(origin+base+'docs/research/Q-205/index.html');await p.waitForFunction(()=>document.querySelector('#release-status').textContent.includes('Нет проверенной редакции'));proof={status:await text(p,'#release-status'),iframes:await p.locator('iframe').count()};eq(proof.iframes,0);
  }else if(kind==='Q197chrome'||kind==='Q197node'){
   await p.goto(origin+base+'docs/research/Q-197/index.html'+(kind==='Q197node'?'?edition=node':''));await p.waitForFunction(()=>document.documentElement.dataset.ready==='true',{timeout:30000});
   const read=()=>p.evaluate(()=>({status:document.body.dataset.status,utc:document.querySelector('#frameTime').dataset.utcMs,model:document.querySelector('#frameTime').dataset.modelMs,temp:document.querySelector('#temp').dataset.raw,pressure:document.querySelector('#pressure').dataset.raw,revision:document.querySelector('#revision').textContent}));
   const a=await read();await p.locator('#first').click();await p.waitForFunction(()=>document.body.dataset.status==='ready'&&document.querySelector('#frameTime').dataset.utcMs);const start=await read();
   await p.locator('#next').click();await p.waitForFunction(u=>document.body.dataset.status==='ready'&&document.querySelector('#frameTime').dataset.utcMs!==u,start.utc);const next=await read();
   await p.locator('#last').click();await p.waitForFunction(u=>document.body.dataset.status==='ready'&&document.querySelector('#frameTime').dataset.utcMs!==u,next.utc);const end=await read();
   ok(+end.utc>+next.utc&&+next.utc>+start.utc,'old Q197 archive playback');proof={a,start,next,end};
  }else if(kind==='Q142'){
   await p.goto(origin+base+'docs/research/Q-142/browser-test.html');await p.waitForFunction(()=>window.result!==undefined&&!(window.result instanceof Element)&&(window.result.cases||window.result.complete||window.result.error),null,{timeout:120000});
   proof=await p.evaluate(()=>{let r=window.result;if(r.error)return {error:r.error};return{cases:r.cases.map(x=>({name:x.name,timing:x.timing.map(v=>({parity:v.parity,diagnostic:v.diagnostic}))})),guards:r.guards}});
   ok(!proof.error&&proof.cases.length>0&&proof.guards.length>0,'Q142 actual worker checks');
  }else if(kind==='Q148'){
   await p.goto(origin+base+'docs/research/Q-148/browser-benchmark.html');await p.locator('#go').click();await p.waitForFunction(()=>window.result!==undefined&&!(window.result instanceof Element)&&(window.result.cases||window.result.complete||window.result.error),null,{timeout:180000});
   proof=await p.evaluate(()=>{let r=window.result;if(r.error)return {error:r.error};return{complete:r.complete,stages:r.stages.map(x=>({name:x.name,parity:x.parity})),tests:r.tests,probes:r.probes.map(x=>x.label)}});
   ok(proof.complete&&proof.stages.length>0&&proof.tests.length>0,'Q148 actual worker browser check');
  }else if(kind==='Q184'){
   await p.goto(origin+base+'docs/research/Q-184/browser-test.html');await p.locator('#go').click();await p.waitForFunction(()=>window.result!==undefined&&!(window.result instanceof Element)&&(window.result.cases||window.result.complete||window.result.error),null,{timeout:180000});
   proof=await p.evaluate(()=>{let r=window.result;if(r.error)return {error:r.error};return{complete:r.complete,stages:r.stages.map(x=>({name:x.name,mode:x.mode,missing:x.missing})),tests:r.tests,probes:r.probes.map(x=>x.label)}});
   ok(proof.complete&&proof.stages.length>0&&proof.tests.length>0,'Q184 worker selection checks');
  }
  eq(errors,[],'standalone JS errors '+kind);return {proof,net:evidenceFrom(n0)}
 }finally{await p.close()}
}
async function oldPaths(browser,origin){
 const removed=j(candidate,'research-archive/index.json').entries,cons=new Set(j(conservative,'research-archive/index.json').entries.map(v=>v.path)),sample=removed.find(x=>cons.has(x.path)),script=removed.find(x=>!cons.has(x.path));ok(sample,'actual omitted archive path');
 const {p,errors}=await newPage(browser,origin);try{
  root=full;await p.goto(origin+base+'docs/research/Q-205/index.html');
  const fetchInfo=async n=>p.evaluate(async path=>{const r=await fetch('/living-mars/'+path);let b=await r.arrayBuffer();return {status:r.status,bytes:b.byteLength,sha:Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),v=>v.toString(16).padStart(2,'0')).join(''),type:r.headers.get('Content-Type')}},n);
  const old=await fetchInfo(sample.path);eq(old.status,200);eq(old.bytes,sample.bytes);eq(old.sha,sample.sha256);
  root=candidate;const missing=await fetchInfo(sample.path);eq(missing.status,404,'old direct NPZ path breaks');await p.goto(origin+base+'research-archive/index.html');await p.locator('#query').fill(sample.path);await p.waitForFunction(()=>document.querySelectorAll('#items a').length===1);eq(await p.locator('#items a').getAttribute('href'),sample.downloadUrl,'pinned Git archive link');ok((await text(p,'body')).includes('не сохраняются'),'explicit route migration warning');
  root=conservative;const omitted=await fetchInfo(sample.path);eq(omitted.status,404);
  let keptScript=null;if(script){const v=await fetchInfo(script.path);eq(v.status,200);eq(v.sha,script.sha256);keptScript={path:script.path,bytes:v.bytes,sha:v.sha}}
  // Test local docs, raw report and real terrain/data asset path on both projections.
  const paths=['docs/research/Q-64/README.md','docs/research/Q-142/manifest.json','docs/research/Q-196/chrome-fixture/manifest.json','data/checkpoints/index.json',...fs.readdirSync(path.join(full,'assets')).filter(n=>fs.statSync(path.join(full,'assets',n)).isFile()).slice(0,2).map(n=>'assets/'+n)];
  const kept=[];for(const n of paths){root=full;const a=await fetchInfo(n);root=candidate;const b=await fetchInfo(n);root=conservative;const c=await fetchInfo(n);eq(a,b,'exact kept old path '+n);eq(a,c,'exact conservative route '+n);eq(a.status,200);kept.push({path:n,...a})}
  eq(errors,[]);return{omittedPath:sample,baseline:old,candidate:missing,conservative:omitted,keptScript,kept}
 }finally{await p.close()}
}
(async()=>{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));const origin='http://127.0.0.1:'+server.address().port,result=process.env.Q247_RESUME&&fs.existsSync(out)?JSON.parse(fs.readFileSync(out)):{status:'running',browser:null,runs:{},checks:0};let browser;checks=result.checks||0;
 try{
  browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE||process.env.MARS_CHECKPOINT_CHROMIUM,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});result.browser=browser.version();
  for(const [name,dir] of [['full',full],['candidate',candidate]]){
   root=dir;const v=result.runs[name]||{};result.runs[name]=v;
   const save=()=>{result.checks=checks;fs.writeFileSync(out,JSON.stringify(result,null,2)+'\n')};
   if(!v.legacy){v.legacy=await legacy(browser,origin);console.log(name,'legacy');save()}
   if(!v.preview){v.preview=await preview(browser,origin);console.log(name,'preview');save()}
   for(const kind of ['Q64','Q205','Q197chrome','Q197node','Q142','Q148','Q184']){
    if(v[kind])continue;v[kind]=await standalone(browser,origin,kind);console.log(name,kind,v[kind].net.requests,v[kind].net.missing);save();
   }
  }
  // Existing missing Q64 data + Q205 policy are baseline conditions, not claimed repaired.
  for(const name of Object.keys(result.runs.full)){
   const a=result.runs.full[name],b=result.runs.candidate[name];
   if(name==='legacy'||name==='preview'){for(const n of new Set([...a.net.paths,...b.net.paths])){ok(fs.existsSync(path.join(full,n))&&fs.existsSync(path.join(candidate,n)),'actual path preserved '+n)}}else eq(a.net.paths,b.net.paths,'same actual requested public routes '+name);eq(a.net.missing,b.net.missing,'same existing missing routes '+name);
   if(name==='legacy'){eq(a.live,b.live);eq(a.genesis,b.genesis);eq(a.compare,b.compare)}
   else if(name==='preview'){eq(a.current,b.current);eq(a.compare,b.compare);eq(a.pin,b.pin)}
   else eq(a.proof,b.proof,'same user-visible/numerical result '+name);
  }
  result.oldPaths=await oldPaths(browser,origin);result.external=[...new Set(external)].sort();result.checks=checks;result.status='PASS';fs.writeFileSync(out,JSON.stringify(result,null,2)+'\n');console.log(JSON.stringify({checks,requests:requests.length,external:result.external}));
 }finally{await browser?.close();server.close()}
})().catch(e=>{console.error(e);server.close();process.exitCode=1});
