const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),zlib=require('node:zlib'),{chromium}=require('playwright');
const work=path.resolve(process.argv[2]),out=process.argv[3],base='/living-mars/preview/lm09-full/';
const read=(r,n)=>fs.readFileSync(path.join(r,n)),json=(r,n)=>JSON.parse(read(r,n));
const types={'.html':'text/html','.js':'text/javascript','.mjs':'text/javascript','.css':'text/css','.json':'application/json','.gz':'application/gzip','.jpg':'image/jpeg','.webp':'image/webp','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
let root,selected,ids,requests=[],denied=0,bytes=0,checks=0,delayMap=false,faultAsset='';
const eq=(a,b,m)=>{assert.deepEqual(a,b,m);checks++},ok=(a,m)=>{assert.ok(a,m);checks++};
function rows(r,id){const m=json(r,'releases/'+id+'/data/snapshots/manifest.json'),a=new Map();for(const t of m.tiers)for(const d of t.chunks)for(const x of JSON.parse(zlib.gunzipSync(read(r,'shared-chunks/'+d.sha256+'.json.gz'))).records)a.set(x.utcMs,x);return {m,a};}
const server=http.createServer(async(req,res)=>{
 const pathname=new URL(req.url,'http://127.0.0.1').pathname;if(pathname.endsWith('/favicon.ico'))return res.writeHead(204).end();if(!pathname.startsWith(base)){denied++;return res.writeHead(404).end()}
 const rel=pathname.slice(base.length)||'index.html';function send(b,type='application/json'){requests.push({rel,bytes:b.length});bytes+=b.length;res.writeHead(200,{'Content-Type':type,'Cache-Control':'no-store','Content-Length':b.length});res.end(b)}
 if(rel==='active.json')return send(Buffer.from(JSON.stringify({schema:'living-mars-static-head-v1',active:ids[selected],previous:selected===1?ids[0]:null})))
 const f=path.join(root,rel);if(!fs.existsSync(f)||!fs.statSync(f).isFile()||/(?:^|\/)(?:checkpoints|world\.js|checkpoint-cache\.js|water-replay\.js|hydrology\.js)(?:\/|$)/.test(rel)){denied++;return res.writeHead(404).end();}
 if(delayMap&&rel.includes('/regional-atlas/')&&!rel.endsWith('manifest.json'))await new Promise(r=>setTimeout(r,90));
 let b=fs.readFileSync(f);if(faultAsset&&rel.endsWith(faultAsset)){b=Buffer.from(b);b[0]^=1;}send(b,types[path.extname(f)]||'application/octet-stream');
});
const sleep=ms=>new Promise(r=>setTimeout(r,ms));const frame=p=>p.frameLocator('iframe:not(.candidate)');const ready=(p,id)=>p.waitForFunction(x=>document.documentElement.dataset.edition===x,id,{timeout:35000});
const waitFrame=(f,u)=>f.locator('html[data-static-utc="'+u+'"]').waitFor({timeout:15000});const click=(f,s)=>f.locator(s).click();const evalF=(f,fn,args)=>f.locator('html').evaluate(fn,args);const setClock=(p,t)=>p.evaluate(x=>window.testUtc=x,t);
const setStore=(r)=>{root=r;const h=json(r,'active.json');ids=[h.previous,h.active];selected=0;return ids};
function nearest(a,u){return [...a.keys()].sort((x,y)=>Math.abs(x-u)-Math.abs(y-u)||x-y)[0]}
function snapshotByDay(a,m,n){return [...a.values()].find(x=>x.modelMs===m.coverage.startModelMs+n*86400000)}
async function seek(f,r,m){await f.locator('#archive-range').evaluate((e,s)=>{e.value=s;e.dispatchEvent(new Event('input',{bubbles:true}))},Math.floor((r.modelMs-m.coverage.startModelMs)/1000));await waitFrame(f,r.utcMs)}
async function metrics(cdp,bc){const heap=await cdp.send('Runtime.getHeapUsage'),dom=await cdp.send('Memory.getDOMCounters'),p=await bc.send('SystemInfo.getProcessInfo');let rssKb=0,n=0;for(const x of p.processInfo){try{let v=fs.readFileSync('/proc/'+x.id+'/status','utf-8').match(/^VmRSS:\s+(\d+) kB/m);if(v){rssKb+=Number(v[1]);n++}}catch{}}return {heap,dom,processCount:p.processInfo.length,rssKb,n,cpu:p.processInfo.reduce((a,x)=>a+x.cpuTime,0)}}
async function hashCanvas(f,id){return f.locator('#'+id).evaluate(async c=>{const ctx=c.getContext('2d');const b=ctx.getImageData(0,0,c.width,c.height).data,h=Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),x=>x.toString(16).padStart(2,'0')).join('');return {size:[c.width,c.height],sha256:h};})}
async function setCamera(f,{yaw,tilt,zoom}){
 await f.locator('#globe').scrollIntoViewIfNeeded();
 const old=Number(await f.locator('#globe').getAttribute('data-render-serial'))||0;
 await evalF(f,async(h,c)=>{const a=window.q211State.capture();a.camera={...a.camera,...c,spin:false,probe:null,selected:null};a.scroll=[scrollX,scrollY];await window.q211State.restore(a)}, {yaw,tilt,zoom});
 await f.locator('#globe').scrollIntoViewIfNeeded();
 // The actual renderer may need asynchronous textures; ensure final settled frame.
 await f.locator('#globe').evaluate((c,previous)=>new Promise((resolve,reject)=>{
  const t=performance.now(),poll=()=>{const d=c.dataset;if(Number(d.renderSerial)>previous&&d.renderMode==='settled'&&c.width>1&&d.detailStatus!=='loading'&&Number(d.detailFineInflight||0)===0&&d.detailStatus!=='error')resolve(true);else if(performance.now()-t>25000)reject(Error('globe settle '+JSON.stringify({...d})));else setTimeout(poll,50);};poll()
 }),old);
 await sleep(120);
}
async function globeShot(f,cam,layer='world'){
 await click(f,`button[data-layer="${layer}"]`);if(layer==='elevation')await f.locator('#height-status').waitFor({state:'attached'});
 await setCamera(f,cam);if(layer==='elevation'){await f.locator('#height-status').evaluate(e=>new Promise((resolve,reject)=>{let t=performance.now();let run=()=>{if(e.textContent.includes('СЕТКА'))resolve();else if(performance.now()-t>10000)reject(Error(e.textContent));else setTimeout(run,50)};run()}));await setCamera(f,cam);}
 const d=await f.locator('#globe').evaluate(e=>({...e.dataset}));return {canvas:await hashCanvas(f,'globe'),tier:d.detailLevel,coverage:Number(d.detailFineCoverage),requested:d.detailRequested,layer:d.layer,scale:d.kmPerCssPixel};
}
async function atlasShot(f,i,mode,zoom=2){
 await f.locator('#regional-atlas').scrollIntoViewIfNeeded();await click(f,`[data-atlas-region="${i}"]`);await click(f,`[data-atlas-mode="${mode}"]`);
 await f.locator(`#regional-atlas[data-state="ready"][data-mode="${mode}"]`).waitFor({timeout:25000});await f.locator('#atlas-map').scrollIntoViewIfNeeded();await click(f,'#atlas-home');if(zoom===2)await click(f,'#atlas-plus');
 await f.locator('#atlas-map').evaluate(c=>new Promise((resolve,reject)=>{let t=performance.now();let p=()=>{if(c.width>1)resolve();else if(performance.now()-t>10000)reject(Error('parked atlas'));else setTimeout(p,50)};p()}));await sleep(100);
 const d=await f.locator('#regional-atlas').evaluate(e=>({...e.dataset}));return {canvas:await hashCanvas(f,'atlas-map'),site:d.site,mode:d.mode,zoom:Number(d.zoom),height:await f.locator('#atlas-height').textContent(),profile:await f.locator('#atlas-line').getAttribute('d')};
}
async function ctxShot(f,open=true){
 if(open){await click(f,'#impact-plan-open');await f.locator('#ctx-map[data-state="ready"][data-scenario-state="ready"]').waitFor({timeout:25000});}
 await click(f,'#ctx-reset');await f.locator('#ctx-view[data-ctx-zoom="1"]').waitFor({timeout:10000});await sleep(150);
 const a={canvas:await hashCanvas(f,'ctx-view'),state:await f.locator('#ctx-view').evaluate(e=>({tier:e.dataset.ctxTier,coverage:e.dataset.ctxCoverage,art:e.dataset.ctxScenarioRendered,metres:e.dataset.ctxRequestedMetres}))};
 await click(f,'#ctx-scenario-toggle');await f.locator('#ctx-map[data-scenario-state="off"]').waitFor({timeout:10000});await sleep(100);const b={canvas:await hashCanvas(f,'ctx-view'),state:await f.locator('#ctx-view').evaluate(e=>({tier:e.dataset.ctxTier,coverage:e.dataset.ctxCoverage,art:e.dataset.ctxScenarioRendered,metres:e.dataset.ctxRequestedMetres}))};
 await click(f,'#ctx-scenario-toggle');await f.locator('#ctx-map[data-scenario-state="ready"]').waitFor({timeout:10000});await sleep(100);const c={canvas:await hashCanvas(f,'ctx-view'),state:await f.locator('#ctx-view').evaluate(e=>({tier:e.dataset.ctxTier,coverage:e.dataset.ctxCoverage,art:e.dataset.ctxScenarioRendered,metres:e.dataset.ctxRequestedMetres}))};
 eq(c,a,'art toggles exact');return {art:a,noArt:b};
}
const tileRE=/\/detail(?:-fine)?\/[0-3]-[0-7]\.webp$/;const atlasRE=/\/regional-atlas\/(?:hellas|valles|olympus)-/;const ctxRE=/\/context\/(?:elysium|scenario|detail\/)/;
const assetStats=(from,re)=>{let a=requests.slice(from).filter(r=>r.rel.includes('shared-assets/')&&re.test(r.rel)),freq={};for(const r of a)freq[r.rel.split('shared-assets/').at(-1).split('/').slice(1).join('/')]=(freq[r.rel.split('shared-assets/').at(-1).split('/').slice(1).join('/')]||0)+1;return {requests:a.length,bytes:a.reduce((n,r)=>n+r.bytes,0),unique:Object.keys(freq).length,maxPerURL:Math.max(0,...Object.values(freq)),freq}};
function knownBytes(r){return r.globe.baseBytes+r.globe.overlayBytes+r.globe.heightGridBytes+r.globe.heightTextureBytes+r.globe.geometryBytes+r.globe.imageDataBytes+r.globe.canvasBytes+r.globe.coarse.bytes+r.globe.fine.bytes+r.atlas.bytes+r.atlas.canvasBytes+r.context.baseBytes+r.context.artBytes+r.context.tiles.bytes+r.context.canvasBytes+r.globeCompressed.bytes+r.atlasCompressed.bytes+r.contextCompressed.bytes+(r.assetCatalog?.rawBytes||0);}
function checkBudget(r){
 for(const c of ['globeCompressed','atlasCompressed','contextCompressed']){const p=r[c];ok(p.bytes<=p.limit.bytes&&p.peakBytes<=p.limit.bytes&&p.entries<=p.limit.entries&&p.peakActive<=p.limit.concurrency&&p.peakIncoming<=p.limit.file*p.limit.concurrency&&p.queued<=p.limit.queued,c+' byte cap');}
 ok(r.globe.coarse.cached<=8&&r.globe.fine.cached<=16&&r.globe.decode.peak<=2,'decoded globe cap');ok(r.atlas.count<=2&&r.atlas.peak<=2&&r.atlas.bytes<=2*1200*1200*4&&r.atlas.active<=1&&r.atlas.queued<=1,'atlas cap');ok(r.context.tiles.cached<=12&&r.context.tiles.inflight<=2,'CTX cap');ok(r.globe.overlayBytes===0,'IX duplicate palette absent');ok(r.assetCatalog.loads<=1&&r.assetCatalog.rawBytes<=r.assetCatalog.limit,'one bounded pinned asset catalog');return knownBytes(r);
}
async function runGrace(mode,url){
 setStore(path.join(work,mode));const first=ids[0],m=rows(root,first).m,start=Date.parse(m.generatedUtc),r0=requests.length,c0=checks;
 const browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});let p;
 try{p=await browser.newPage({viewport:{width:390,height:720},deviceScaleFactor:2,isMobile:true,hasTouch:true,reducedMotion:'reduce'});const errors=[],external=[];p.on('pageerror',e=>errors.push(String(e)));await p.route('**/*',r=>new URL(r.request().url()).origin===new URL(url).origin?r.continue():(external.push(r.request().url()),r.abort()));await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc},start);
 await p.goto(url);await ready(p,first);const f=frame(p);await click(f,'#origin');await waitFrame(f,m.coverage.startUtcMs);await sleep(450);
 const cams=[{yaw:-2.7,tilt:.2,zoom:8},{yaw:-1.7,tilt:.3,zoom:8},{yaw:-.7,tilt:-.25,zoom:8},{yaw:.3,tilt:.35,zoom:8},{yaw:1.3,tilt:-.35,zoom:8},{yaw:2.3,tilt:.2,zoom:8}];
 const sample=()=>evalF(f,()=>window.q223Resources.snapshot());
 async function spinCamera(cam){
  const c=f.locator('#globe');await c.scrollIntoViewIfNeeded();const old=Number(await c.getAttribute('data-render-serial'))||0;
  await evalF(f,async(h,cam)=>{const a=window.q211State.capture();a.camera={...a.camera,...cam,spin:true,probe:null,selected:null};a.scroll=[scrollX,scrollY];await window.q211State.restore(a)},cam);
  await c.evaluate((e,old)=>new Promise((res,rej)=>{const t=performance.now();const tick=()=>{const d=e.dataset;if(Number(d.renderSerial)>old&&d.renderSpin==='true'&&d.renderMode==='interactive'&&d.detailStatus!=='loading'&&Number(d.detailFineInflight||0)===0)res();else if(performance.now()-t>25000)rej(Error(JSON.stringify({...d})));else setTimeout(tick,40)};tick()}),old);
 }
 async function stop(){await click(f,'#rotate');await f.locator('#globe[data-render-mode="settled"][data-render-spin="false"]:not([data-detail-status="loading"])').waitFor({timeout:30000});await sleep(100);}
 const sweep=[];for(const cam of cams){await spinCamera(cam);sweep.push(await sample());}
 await stop();const before=await sample();const spare=g=>Math.max(0,g.coarse.cached-Math.min(g.coarse.limit,g.coarse.requested+2))+Math.max(0,g.fine.cached-Math.min(g.fine.limit,g.fine.requested+2));ok(spare(before.globe)>0,'nonvacuous warm neighbor surplus');
 await sleep(1750);const short=await sample();if(mode==='candidate'){eq(short.globe.coarse.evictions,before.globe.coarse.evictions,'no early coarse trim');eq(short.globe.fine.evictions,before.globe.fine.evictions,'no early fine trim');ok(spare(short.globe)>0,'warm grace has actual surplus')}else eq(spare(short.globe),0,'Q228 short-pause trim');
 const beforeReturn=short.globe.decode.finished,netStart=requests.length;await spinCamera(cams[0]);const back=await sample(),returnDecoded=back.globe.decode.finished-beforeReturn;eq(assetStats(netStart,tileRE).requests,0,'revisit uses pinned Blob not new HTTP');
 await stop();await sleep(3400);const end=await sample();eq(spare(end.globe),0,'eventual trim after 3s');for(const s of [...sweep,before,short,back,end])checkBudget(s);eq(errors,[]);eq(external,[]);
 return {mode,checks:checks-c0,requests:requests.length-r0,sweep,before,short,back,end,returnDecoded,surplus:[spare(before.globe),spare(short.globe),spare(end.globe)]};
 }finally{await browser.close()}
}
(async()=>{await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+base;const results=[];
 try{for(const mode of ['baseline','candidate']){console.log('grace',mode);results.push(await runGrace(mode,url));}eq(denied,0);fs.writeFileSync(out,JSON.stringify({results,checks,denied,requests:requests.length,bytes,complete:true},null,2)+'\n');}finally{server.close()}
})().catch(e=>{console.error(e);process.exitCode=1;server.close()});
