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
async function run(mode,width,url,stress=false){
 const startReq=requests.length,startBytes=bytes,startChecks=checks,began=performance.now();const initial=path.join(work,mode);setStore(initial);const first=ids[0],old=rows(root,first),start=Date.parse(old.m.generatedUtc);
 const browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});let p,external=0;
 try{
  const bc=await browser.newBrowserCDPSession();p=await browser.newPage({viewport:{width,height:width===1440?900:720},deviceScaleFactor:width===1440?1:2,isMobile:width!==1440,hasTouch:width!==1440,reducedMotion:'reduce'});const errors=[];
  p.on('pageerror',e=>errors.push(String(e)));await p.route('**/*',r=>new URL(r.request().url()).origin===new URL(url).origin?r.continue():(external++,r.abort()));await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc},start);
  const cd=await p.context().newCDPSession(p);await p.goto(url);await ready(p,first);let f=frame(p);await waitFrame(f,nearest(old.a,start));await click(f,'#origin');await waitFrame(f,old.m.coverage.startUtcMs);
  const candidate=mode==='candidate';ok(await evalF(f,()=>!!window.q223Resources));
  const before=await metrics(cd,bc),hashes={},resources=[],phase=[];let peak=0;
  const observe=async(name)=>{const r=await evalF(f,()=>window.q223Resources.snapshot()),m=await metrics(cd,bc);if(r){const b=candidate?checkBudget(r):knownBytes(r);peak=Math.max(peak,b);resources.push({name,knownBytes:b,...r})}phase.push({name,heap:m.heap,dom:m.dom,rssKb:m.rssKb});return r;};
  await observe('opening');const g0=requests.length;
  const cams=[{yaw:-2.7,tilt:.2,zoom:8},{yaw:-1.7,tilt:.3,zoom:8},{yaw:-.7,tilt:-.25,zoom:8},{yaw:.3,tilt:.35,zoom:8},{yaw:1.3,tilt:-.35,zoom:8},{yaw:2.3,tilt:.2,zoom:8}];
  hashes.globes=[];for(let i=0;i<cams.length;i++){hashes.globes.push(await globeShot(f,cams[i]));await observe('globe-'+i)}
  const sweep=assetStats(g0,tileRE);
  // A real spin toggle followed by a short quiet pause: Q234 should not trim
  // recently decoded warm neighbors before a likely follow-up gesture. The
  // current camera need mask remains pinned in both variants.
  await click(f,'#rotate');await sleep(500);await click(f,'#rotate');await sleep(400);
  const graceBefore=await observe('grace-start');await sleep(1600);const graceShort=await observe('grace-short');await sleep(1800);const graceEnd=await observe('grace-end');
  if(candidate){eq(graceShort.globe.coarse.evictions,graceBefore.globe.coarse.evictions,'no early coarse trim');eq(graceShort.globe.fine.evictions,graceBefore.globe.fine.evictions,'no early fine trim');}
  const grace={start:graceBefore.globe,short:graceShort.globe,end:graceEnd.globe};
  hashes.elevation=await globeShot(f,cams[0],'elevation');await observe('elevation');hashes.thermal=await globeShot(f,cams[0],'thermal');await sleep(1500);await observe('thermal-released-height');
  hashes.low=await globeShot(f,{yaw:0,tilt:.2,zoom:1});await sleep(candidate?3300:1500);const trimmed=await observe('low-trim');if(candidate){ok(trimmed.globe.coarse.cached<=2&&trimmed.globe.fine.cached<=2,'decoded warm trim');eq(trimmed.globe.heightTextureBytes,0);}
  const repeatG=requests.length;hashes.revisit=await globeShot(f,cams[0]);await observe('globe-revisit');eq(hashes.revisit,hashes.globes[0],'globe exact revisit');const globeRepeat=assetStats(repeatG,tileRE);if(candidate)eq(globeRepeat.requests,0,'globe blob revisit no network');
  const a0=requests.length;hashes.atlases=[];for(let i=0;i<3;i++)for(const m of ['relief','overview']){hashes.atlases.push(await atlasShot(f,i,m));await observe('atlas-'+i+'-'+m)}const atlasFirst=assetStats(a0,atlasRE);
  const repeatA=requests.length;hashes.atlasRevisit=await atlasShot(f,0,'relief');eq(hashes.atlasRevisit,hashes.atlases[0],'atlas exact revisit');await observe('atlas-revisit');const atlasRepeat=assetStats(repeatA,atlasRE);if(candidate)eq(atlasRepeat.requests,0,'atlas blob revisit no network');
  // Rapid actual region/mode controls, then exact final map. No extra HTTP once
  // all nine bounded immutable atlas files have been visited.
  const rapidA=requests.length;await evalF(f,()=>{for(let k=0;k<24;k++){document.querySelector(`[data-atlas-region="${k%3}"]`).click();document.querySelector(`[data-atlas-mode="${k%2?'overview':'relief'}"]`).click();}});hashes.atlasRapid=await atlasShot(f,2,'overview');eq(hashes.atlasRapid,hashes.atlases[5],'atlas latest wins');await observe('atlas-rapid');const atlasRapid=assetStats(rapidA,atlasRE);if(candidate)eq(atlasRapid.requests,0,'rapid atlas no retransmit');
  // Actual map scrolled away; retain coordinates and data, release pixel backing.
  await f.locator('#origin').scrollIntoViewIfNeeded();await sleep(1800);const parked=await observe('atlas-park');if(candidate){ok(parked.atlas.parked,'atlas parked');eq(parked.atlas.canvasBytes,4)}
  hashes.atlasReturn=await atlasShot(f,2,'overview');eq(hashes.atlasReturn,hashes.atlases[5],'atlas exact return');await sleep(1800);const pg=await observe('globe-park');if(candidate){ok(pg.globe.parked,'globe parked');eq(pg.globe.geometryBytes,0);eq(pg.globe.imageDataBytes,0);eq(pg.globe.canvasBytes,4)}
  const gReturn=requests.length;hashes.globeReturn=await globeShot(f,cams[0]);eq(hashes.globeReturn,hashes.globes[0],'globe exact after park');if(candidate)eq(assetStats(gReturn,tileRE).requests,0,'parked globe no retransmit');await observe('globe-return');
  const c0=requests.length;hashes.context=await ctxShot(f);await observe('context-open');await click(f,'#ctx-zoom-in');await click(f,'#ctx-zoom-in');await click(f,'#ctx-zoom-in');await f.locator('#ctx-view').evaluate(e=>new Promise((resolve,reject)=>{let t=performance.now();let p=()=>{const d=e.dataset;if(Number(d.ctxZoom)>2&&d.ctxStatus!=='loading'&&Number(d.ctxInflight)===0)resolve();else if(performance.now()-t>25000)reject(Error(JSON.stringify({...d})));else setTimeout(p,80)};p()}));await sleep(100);
  hashes.ctxDetail={canvas:await hashCanvas(f,'ctx-view'),tier:await f.locator('#ctx-view').getAttribute('data-ctx-tier'),coverage:await f.locator('#ctx-view').getAttribute('data-ctx-coverage')};await observe('context-detail');
  await click(f,'#impact-dialog-close');await sleep(200);const closed=await observe('context-closed');if(candidate){eq(closed.context.canvasBytes,4);eq(closed.context.baseBytes,0);eq(closed.context.artBytes,0);eq(closed.context.tiles.bytes,0)}
  const cRepeat=requests.length;hashes.ctxRevisit=await ctxShot(f);eq(hashes.ctxRevisit,hashes.context,'CTX exact reopen');await click(f,'#impact-dialog-close');await sleep(120);await observe('context-reclosed');const contextFirst=assetStats(c0,ctxRE),contextRepeat=assetStats(cRepeat,ctxRE);if(candidate)eq(contextRepeat.requests,0,'CTX compressed repeat no transfer');
  // Keep the actual archive cursor and persistent Canvas across successive
  // immutable data-only releases; no reinitialization of presentation pools.
  await click(f,'#origin');await waitFrame(f,old.m.coverage.startUtcMs);await evalF(f,()=>{window.__sameCanvas=document.getElementById('globe');window.__sameResources=window.q223Resources});
  let comparisonState=null;if(stress){await f.locator('#comparison').evaluate(e=>e.open=true);await seek(f,snapshotByDay(old.a,old.m,2),old.m);await click(f,'#compare-a-capture');await seek(f,snapshotByDay(old.a,old.m,4),old.m);await click(f,'#compare-b-capture');await click(f,'#origin');await waitFrame(f,old.m.coverage.startUtcMs);await sleep(450);comparisonState=await evalF(f,()=>({frames:window.q211State.capture().compare,table:document.querySelector('#compare-table').textContent}));}
  const swapReq=requests.length,swaps=[];const list=stress?[path.join(work,'candidate'),...['gen4'].map(n=>path.join(work,n))]:[initial];
  for(const [j,store] of list.entries()){const h=json(store,'active.json');root=store;ids=[h.previous,h.active];selected=1;const nex=rows(root,h.active),when=Date.parse(nex.m.generatedUtc);await setClock(p,when);await sleep(450);await p.locator('#refresh').click();try{await ready(p,h.active)}catch(e){console.error('swap',mode,width,j,await p.locator('#release-status').textContent());throw e}await waitFrame(f,old.m.coverage.startUtcMs);
   ok(await evalF(f,()=>window.__sameCanvas===document.getElementById('globe')),'persistent renderer');if(candidate)ok(await evalF(f,()=>window.__sameResources===window.q223Resources),'persistent pools');await sleep(500);await observe('swap-'+(j+1));swaps.push({id:h.active,when,records:nex.a.size,model:Number(await f.locator('html').getAttribute('data-static-frame')),utc:Number(await f.locator('html').getAttribute('data-static-utc'))});
   if(stress){eq(await evalF(f,()=>({frames:window.q211State.capture().compare,table:document.querySelector('#compare-table').textContent})),comparisonState,'persistent exact A/B');
    const k=j%6;eq(await globeShot(f,cams[k]),hashes.globes[k],'stress exact high zoom');const a=j%6;eq(await atlasShot(f,Math.floor(a/2),a%2?'overview':'relief'),hashes.atlases[a],'stress exact atlas');
    if(j%2===0){eq(await ctxShot(f),hashes.context,'stress exact CTX');await click(f,'#impact-dialog-close');}await observe('swap-revisit-'+(j+1));
   }
  }
  const swapAssets=assetStats(swapReq,/\/(?:detail|detail-fine|regional-atlas|context)\//);eq(swapAssets.requests,0,'data-only swaps do not fetch map assets');
  if(stress){for(let i=0;i<12;i++){await p.locator('#refresh').click();await p.waitForFunction(()=>!document.querySelector('#refresh').disabled);eq(await p.locator('html').getAttribute('data-edition'),ids[1]);}await observe('twelve-noops');}
  hashes.postSwap=await globeShot(f,cams[0]);eq(hashes.postSwap,hashes.globes[0],'exact pixels after data swaps');await observe('post-swap');
  const end=await metrics(cd,bc);eq(errors,[]);eq(external,0);
  return {mode,width,stress,elapsedMs:performance.now()-began,checks:checks-startChecks,hashes,resources,phase,knownPeakBytes:peak,before,end,grace,assets:{sweep,globeRepeat,atlasFirst,atlasRepeat,atlasRapid,contextFirst,contextRepeat,swapAssets},swaps,requests:requests.length-startReq,bytes:bytes-startBytes};
 }finally{await browser.close()}
}
async function race(url,expected){
 setStore(path.join(work,'candidate'));const first=ids[0],m=rows(root,first).m,start=Date.parse(m.generatedUtc),n0=requests.length,c0=checks;
 const browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});let p;
 try{p=await browser.newPage({viewport:{width:390,height:720},deviceScaleFactor:2,isMobile:true,hasTouch:true,reducedMotion:'reduce'});const errors=[],external=[];p.on('pageerror',e=>errors.push(String(e)));await p.route('**/*',r=>new URL(r.request().url()).origin===new URL(url).origin?r.continue():(external.push(r.request().url()),r.abort()));await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc},start);
 await p.goto(url);await ready(p,first);const f=frame(p);await click(f,'#origin');await waitFrame(f,m.coverage.startUtcMs);
 // Same-length corruption of real terrain grid: SHA must reject before retention.
 faultAsset='/regional-atlas/hellas-mola.bin';await f.locator('#regional-atlas').scrollIntoViewIfNeeded();await f.locator('#regional-atlas[data-state="error"]').waitFor({timeout:20000});
 let bad=await evalF(f,()=>window.q223Resources.snapshot());eq(bad.atlasCompressed.rejected,1);eq(bad.atlas.count,0);eq(bad.atlasCompressed.entries,0);faultAsset='';await click(f,'#atlas-retry');await f.locator('#regional-atlas[data-state="ready"]').waitFor({timeout:20000});
 let recovered=await evalF(f,()=>window.q223Resources.snapshot());ok(recovered.atlas.count===1&&recovered.atlasCompressed.entries===2,'retry verified exact grid/image');
 delayMap=true;await click(f,'[data-atlas-region="0"]');await sleep(25);for(let i=0;i<24;i++){await evalF(f,(e,k)=>{document.querySelector(`[data-atlas-region="${k%3}"]`).click();document.querySelector(`[data-atlas-mode="${k%2?'overview':'relief'}"]`).click();},i);await sleep(12)}
 delayMap=false;const final=await atlasShot(f,2,'overview');eq(final,expected,'latest map exact after cold race');await sleep(300);const resources=await evalF(f,()=>window.q223Resources.snapshot());checkBudget(resources);eq(resources.atlas.desired,final.site+':overview');
 const net=assetStats(n0,atlasRE);ok(net.requests<=10&&net.maxPerURL===2,'only intentional HTTP retry');ok(Object.entries(net.freq).every(([k,n])=>n===1||k.endsWith('hellas-mola.bin')&&n===2),'no corrupted cache/storm');eq(errors,[]);eq(external,[]);
 return {checks:checks-c0,resources,net,atlas:final,recovered,corruption:'same-length bit flip rejected, explicit retry succeeds'};
 }finally{faultAsset='';delayMap=false;await browser.close()}
}
async function decodeProof(url){
 setStore(path.join(work,'candidate'));const first=ids[0],m=rows(root,first).m,start=Date.parse(m.generatedUtc),r0=requests.length,c0=checks;
 const browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});let p;
 try{p=await browser.newPage({viewport:{width:390,height:720},deviceScaleFactor:2,isMobile:true,hasTouch:true});const errors=[],external=[];p.on('pageerror',e=>errors.push(String(e)));await p.route('**/*',r=>new URL(r.request().url()).origin===new URL(url).origin?r.continue():(external.push(r.request().url()),r.abort()));await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc},start);
 await p.goto(url);await ready(p,first);const f=frame(p),d=json(root,'releases/'+first+'/release.json'),bundle=d.sharedAssets.bundle;
 const result=await evalF(f,async(h,bundle)=>{
  const {createFineLoader}=await import(new URL('./src/detail-lod.js',document.baseURI)),{globeBlobs,decodeImage,releaseImage}=await import(new URL('./src/resource-cache.mjs',document.baseURI));
  const loader=createFineLoader(),hash=async a=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',a)),x=>x.toString(16).padStart(2,'0')).join(''),results=[];
  const paths=Array.from({length:8},(_,i)=>'../../shared-assets/'+bundle+'/detail/'+Math.floor(i/4)+'-'+(i%4)+'.webp');
  for(const url of paths){const gray=await loader.coarse(url),blob=await globeBlobs.get(url),image=await decodeImage(blob),c=document.createElement('canvas');c.width=c.height=1536;const ctx=c.getContext('2d',{willReadFrequently:true});ctx.drawImage(image,0,0);const rgba=ctx.getImageData(0,0,1536,1536).data,reference=new Uint8Array(1536**2);for(let i=0;i<reference.length;i++)reference[i]=rgba[4*i];let diff=0;for(let i=0;i<reference.length;i++)diff+=gray[i]!==reference[i];results.push({url,bytes:gray.byteLength,diff,worker:await hash(gray),reference:await hash(reference)});releaseImage(image);c.width=c.height=1;}
  const Worker=window.Worker;let fallback;try{window.Worker=undefined;const l=createFineLoader(),blob=await l.coarse(paths[0]);fallback={sha:await hash(blob),stats:l.stats(),mode:l.mode};}finally{window.Worker=Worker;}
  return {results,stats:loader.stats(),fallback,resource:window.q223Resources.snapshot()};
 },bundle);
 eq(result.results.length,8);for(const r of result.results){eq(r.diff,0);eq(r.worker,r.reference);eq(r.bytes,1536**2)}eq(result.stats.workerCoarse,8);eq(result.stats.mainCoarse,0);eq(result.fallback.sha,result.results[0].reference);eq(result.fallback.mode,'fallback');eq(result.fallback.stats.mainCoarse,1);eq(errors,[]);eq(external,[]);return {checks:checks-c0,requests:requests.length-r0,...result};
 }finally{await browser.close()}
}
(async()=>{await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+base;const results=[];
 try{for(const mode of ['baseline','candidate']){console.log('run',mode,390);const r=await run(mode,390,url,mode==='candidate');results.push(r);fs.writeFileSync(out,JSON.stringify({results,checks,denied,requests:requests.length,bytes},null,2)+'\n');console.log(mode,'done',r.checks,'peak',r.knownPeakBytes)}
 eq(results[0].hashes,results[1].hashes,'all exact settled 390 maps');eq(results[1].swaps.length,2);
 console.log('cold corrupt/rapid atlas');const raceProof=await race(url,results[1].hashes.atlases[5]);console.log('all 8 worker coarse exact');const decoder=await decodeProof(url);
 eq(denied,0);fs.writeFileSync(out,JSON.stringify({results,raceProof,decoder,checks,denied,requests:requests.length,bytes,complete:true},null,2)+'\n');
 }finally{server.close()}
})().catch(e=>{console.error(e);process.exitCode=1;server.close()});
