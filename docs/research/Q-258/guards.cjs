const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),zlib=require('node:zlib'),{chromium}=require('playwright');
const work=path.resolve(process.argv[2]),out=process.argv[3],base='/living-mars/preview/lm09-full/';
const types={'.html':'text/html','.js':'text/javascript','.mjs':'text/javascript','.css':'text/css','.json':'application/json','.gz':'application/gzip','.jpg':'image/jpeg','.webp':'image/webp','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const read=(r,n)=>fs.readFileSync(path.join(r,n)),json=(r,n)=>JSON.parse(read(r,n));let root,ids,selected=0,gate=null,hold=false,requests=[],denied=0,bytes=0,checks=0;
const eq=(a,b,m)=>{assert.deepEqual(a,b,m);checks++},ok=(a,m)=>{assert.ok(a,m);checks++};
function rows(r,id){const m=json(r,'releases/'+id+'/data/snapshots/manifest.json'),a=new Map();for(const t of m.tiers)for(const d of t.chunks)for(const x of JSON.parse(zlib.gunzipSync(read(r,'shared-chunks/'+d.sha256+'.json.gz'))).records)a.set(x.utcMs,x);return {m,a};}
const server=http.createServer(async(req,res)=>{
 const pathname=new URL(req.url,'http://127.0.0.1').pathname;if(pathname.endsWith('/favicon.ico'))return res.writeHead(204).end();if(!pathname.startsWith(base)){denied++;return res.writeHead(404).end()}
 const rel=pathname.slice(base.length)||'index.html';function send(b,type='application/json'){requests.push({rel,bytes:b.length,at:performance.now()});bytes+=b.length;res.writeHead(200,{'Content-Type':type,'Cache-Control':'no-store','Content-Length':b.length});res.end(b)}
 if(rel==='active.json')return send(Buffer.from(JSON.stringify({schema:'living-mars-static-head-v1',active:ids[selected],previous:selected===1?ids[0]:null})))
 if(hold&&rel.startsWith('shared-chunks/')&&!gate)await new Promise(r=>gate=r);
 const f=path.join(root,rel);if(!fs.existsSync(f)||!fs.statSync(f).isFile()||/(?:^|\/)(?:checkpoints|world\.js|checkpoint-cache\.js|water-replay\.js|hydrology\.js)(?:\/|$)/.test(rel)){denied++;return res.writeHead(404).end();}
 send(fs.readFileSync(f),types[path.extname(f)]||'application/octet-stream');
});
const sleep=ms=>new Promise(r=>setTimeout(r,ms));const frame=p=>p.frameLocator('iframe:not(.candidate)');const ready=(p,id)=>p.waitForFunction(x=>document.documentElement.dataset.edition===x,id,{timeout:35000});
const waitFrame=(f,u)=>f.locator('html[data-static-utc="'+u+'"]').waitFor({timeout:15000});const click=(f,s)=>f.locator(s).click();const evalF=(f,fn,args)=>f.locator('html').evaluate(fn,args);const setClock=(p,t)=>p.evaluate(x=>window.testUtc=x,t);
function nearest(a,u){return [...a.keys()].sort((x,y)=>Math.abs(x-u)-Math.abs(y-u)||x-y)[0]}
function day(a,m,n){return [...a.values()].find(x=>x.modelMs===m.coverage.startModelMs+n*86400000)}
async function seek(f,r,m){await f.locator('#archive-range').evaluate((e,s)=>{e.value=s;e.dispatchEvent(new Event('input',{bubbles:true}))},Math.floor((r.modelMs-m.coverage.startModelMs)/1000));await waitFrame(f,r.utcMs)}
const tileRE=/\/detail(?:-fine)?\/[0-3]-[0-7]\.webp$/;
const stat=a=>{const b=[...a].sort((a,b)=>a-b);return {count:b.length,max:b.at(-1)??null,p50:b[Math.floor(b.length/2)]??null,p95:b[Math.max(0,Math.ceil(b.length*.95)-1)]??null}};
async function snapshot(f){return evalF(f,async()=>{const c=document.getElementById('globe'),d=c.dataset,b=c.getContext('2d').getImageData(0,0,c.width,c.height).data,sha=Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),x=>x.toString(16).padStart(2,'0')).join('');return{sha,size:[c.width,c.height],tier:d.detailLevel,coverage:Number(d.detailFineCoverage),status:d.detailStatus,zoom:document.querySelector('#zoom').textContent,coord:document.querySelector('#coord').textContent,utc:Number(document.documentElement.dataset.staticUtc),mode:d.renderMode};});}
async function settle(f,full=true){const c=f.locator('#globe');await c.scrollIntoViewIfNeeded();return c.evaluate((e,full)=>new Promise((res,rej)=>{const t=performance.now();const tick=()=>{const d=e.dataset;if(e.width>1&&d.renderMode==='settled'&&d.renderSpin==='false'&&d.detailStatus!=='loading'&&Number(d.detailFineInflight||0)===0&&(!full||(d.detailStatus==='ready'&&Number(d.detailFineCoverage)>=.999))){res(performance.now());}else if(performance.now()-t>25000)rej(Error('settle '+JSON.stringify({...d})));else setTimeout(tick,20)};tick()}),full);}
async function camera(f,cam){await f.locator('#globe').scrollIntoViewIfNeeded();await sleep(350);const old=Number(await f.locator('#globe').getAttribute('data-render-serial'))||0;
 await evalF(f,async(h,c)=>{const a=window.q211State.capture();a.camera={...a.camera,...c,spin:false,probe:null,selected:null};a.scroll=[scrollX,scrollY];await window.q211State.restore(a)},cam);
 await f.locator('#globe').evaluate((e,old)=>new Promise((res,rej)=>{const t=performance.now();const tick=()=>{if(Number(e.dataset.renderSerial)>old)res();else if(performance.now()-t>25000)rej(Error('new render'));else setTimeout(tick,30)};tick()}),old);
 await settle(f);await sleep(80);
}
async function beginTrace(bc){await bc.send('Tracing.start',{categories:'devtools.timeline,disabled-by-default-devtools.timeline.frame,blink.user_timing,cc,viz,benchmark,v8,disabled-by-default-v8.gc,loading,latencyInfo',transferMode:'ReturnAsStream'});}
async function endTrace(bc){const done=new Promise(r=>bc.once('Tracing.tracingComplete',r));await bc.send('Tracing.end');const {stream}=await done;let parts=[];while(true){const x=await bc.send('IO.read',{handle:stream});parts.push(x.base64Encoded?Buffer.from(x.data,'base64'):Buffer.from(x.data));if(x.eof)break;}await bc.send('IO.close',{handle:stream});return JSON.parse(Buffer.concat(parts).toString('utf8'));}
async function dragBegin(p,f,cd,width){const c=f.locator('#globe');await c.scrollIntoViewIfNeeded();const box=await c.boundingBox(),x=box.x+box.width*.50,y=box.y+box.height*.52,touch=width!==1440;
 if(touch)await cd.send('Input.dispatchTouchEvent',{type:'touchStart',touchPoints:[{x,y,id:0}]});else{await p.mouse.move(x,y);await p.mouse.down();}
 return {box,x,y,touch,async move(xx,yy){if(touch)await cd.send('Input.dispatchTouchEvent',{type:'touchMove',touchPoints:[{x:xx,y:yy,id:0}]});else await p.mouse.move(xx,yy);},async end(){if(touch)await cd.send('Input.dispatchTouchEvent',{type:'touchEnd',touchPoints:[]});else await p.mouse.up();}};
}
async function guardRun(width,url,failWorker=false){
 root=path.join(work,'worker-plain');const h=json(root,'active.json');ids=[h.previous,h.active];selected=0;const first=ids[0],warm=ids[1],old=rows(root,first),next=rows(root,warm),start=Date.parse(old.m.generatedUtc),c0=checks,n0=requests.length;
 const browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});
 try{const p=await browser.newPage({viewport:{width,height:width===1440?900:720},deviceScaleFactor:width===1440?1:2,isMobile:width!==1440,hasTouch:width!==1440,reducedMotion:'reduce'}),errors=[],external=[],blocked=[];p.on('pageerror',e=>errors.push(String(e)));await p.route('**/*',r=>{if(new URL(r.request().url()).origin!==new URL(url).origin){external.push(r.request().url());return r.abort()}if(failWorker&&r.request().url().endsWith('/preview-raster.js')){blocked.push(r.request().url());return r.fulfill({status:503,body:'unavailable'})}return r.continue()});await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc},start);
 const cd=await p.context().newCDPSession(p);await p.goto(url);await ready(p,first);const f=frame(p),g=f.locator('#globe');await waitFrame(f,nearest(old.a,start));await click(f,'#origin');await waitFrame(f,old.m.coverage.startUtcMs);await sleep(450);
 await evalF(f,()=>{window.__sameCanvas=document.getElementById('globe')});eq(await evalF(f,()=>window.q223Resources.snapshot().globe.previewWorker.starts),0,'cold overview worker lazy');
 let current=first,retainedWorkerPath=null;
 if(!failWorker){
  await setClock(p,Date.parse(next.m.generatedUtc));selected=1;await p.locator('#refresh').click();await ready(p,warm);await sleep(350);eq(await evalF(f,()=>window.__sameCanvas===document.getElementById('globe')),true);
  const later=path.join(work,'gen4'),lh=json(later,'active.json');ok(!fs.existsSync(path.join(later,'releases',first)),'initial shell retired');root=later;ids=[lh.previous,lh.active];selected=1;current=lh.active;
  const future=rows(root,current);await setClock(p,Date.parse(future.m.generatedUtc));await p.locator('#refresh').click();await ready(p,current);await sleep(350);eq(await evalF(f,()=>window.__sameCanvas===document.getElementById('globe')),true);
  eq(await evalF(f,()=>window.q223Resources.snapshot().globe.previewWorker.starts),0,'still cold after retirement');
 }
 const active=rows(root,current);await seek(f,day(active.a,active.m,2),active.m);await sleep(450);let zoom=1;for(let i=0;i<17;i++)zoom*=1.13;
 await camera(f,{yaw:.25,tilt:.20,zoom});await sleep(300);
 const before=await evalF(f,()=>window.q223Resources.snapshot());const drag=await dragBegin(p,f,cd,width);
 for(let i=1;i<=16;i++){await drag.move(drag.x+drag.box.width*.44*i/16,drag.y+drag.box.height*.03*Math.sin(Math.PI*i/16));await sleep(55);}
 await drag.end();await settle(f);await sleep(150);
 const after=await evalF(f,()=>window.q223Resources.snapshot()),natural=await snapshot(f);
 if(failWorker){ok(blocked.length>0,'actual preview worker script intentional HTTP failure');ok(after.globe.previewWorker.starts>0&&after.globe.previewWorker.terminated>0,'worker failure releases');eq(after.globe.previewWorker.painted,0,'no failed worker result painted');eq(after.globe.previewWorker.finalPainted,0);}
 else{ok(after.globe.previewWorker.painted>0,'actual moving worker frames');retainedWorkerPath='releases/'+current+'/src/preview-raster.js';ok(requests.slice(n0).some(x=>x.rel===retainedWorkerPath),'lazy worker from actual retained edition');}
 // Deterministic exact world view before and after real scroll parking, only
 // existing Canvas. Park must clear worker and geometry explicitly.
 await camera(f,{yaw:.10,tilt:.20,zoom});const exact=await snapshot(f);await sleep(100);
 const prePark=await evalF(f,()=>window.q223Resources.snapshot());
 await f.locator('#regional-atlas').scrollIntoViewIfNeeded();await sleep(1700);const parked=await evalF(f,()=>window.q223Resources.snapshot());
 ok(parked.globe.parked,'globe actually parked');eq(parked.globe.geometryBytes,0);eq(parked.globe.canvasBytes,4);eq(parked.globe.previewWorker.worker,false);eq(parked.globe.previewWorker.extraBytes,0);eq(parked.globe.previewWorker.promotionHeldBytes,0);
 const net0=requests.length;await camera(f,{yaw:.10,tilt:.20,zoom});const returned=await snapshot(f);eq(exact,returned,'exact after park');eq(requests.slice(net0).filter(x=>tileRE.test(x.rel)).length,0,'warm Blob restore no HTTP');
 eq(await evalF(f,()=>window.__sameCanvas===document.getElementById('globe')),true);eq(await p.locator('iframe').count(),1);eq(errors,[]);eq(external,[]);
 return {width,failWorker,before,after,prePark,parked,natural,exact,returned,retainedWorkerPath,blocked:blocked.map(x=>new URL(x).pathname),checks:checks-c0,requests:requests.length-n0};
 }finally{await browser.close()}
}
async function staleRun(url){
 root=path.join(work,'worker-plain');const h=json(root,'active.json');ids=[h.previous,h.active];selected=0;const old=rows(root,ids[0]),start=Date.parse(old.m.generatedUtc),c0=checks,n0=requests.length;
 const browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});
 try{const p=await browser.newPage({viewport:{width:390,height:720},deviceScaleFactor:2,isMobile:true,hasTouch:true,reducedMotion:'reduce'}),errors=[],external=[];p.on('pageerror',e=>errors.push(String(e)));await p.route('**/*',r=>new URL(r.request().url()).origin===new URL(url).origin?r.continue():(external.push(r.request().url()),r.abort()));await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc;
  const Native=window.Worker;window.Worker=class extends Native{constructor(u,o){super(u,o);this.preview=String(u).includes('preview-raster.js');if(this.preview)this.addEventListener('message',e=>{if(e.data?.id===window.__q246DelayedId&&e.data?.type==='frame')window.__q246DelayedReply=true;});}postMessage(x,...rest){if(this.preview&&x?.type==='frame'&&window.__q246DelayNext){window.__q246DelayNext=false;window.__q246DelayedId=x.id;setTimeout(()=>super.postMessage(x,...rest),75);return;}return super.postMessage(x,...rest);}};
 },start);const cd=await p.context().newCDPSession(p);
 await p.goto(url);await ready(p,ids[0]);const f=frame(p);await waitFrame(f,nearest(old.a,start));await click(f,'#origin');await waitFrame(f,old.m.coverage.startUtcMs);await seek(f,day(old.a,old.m,2),old.m);await sleep(450);let zoom=1;for(let i=0;i<17;i++)zoom*=1.13;
 await camera(f,{yaw:.25,tilt:.20,zoom});await sleep(300);
 await evalF(f,()=>{window.__q246DelayNext=true;window.__q246PaintIds=[];const c=document.getElementById('globe');new MutationObserver(()=>{if(c.dataset.previewRenderer==='worker')window.__q246PaintIds.push(Number(c.dataset.previewWorkerId));}).observe(c,{attributes:true,attributeFilter:['data-preview-worker-id']});});
 const before=await evalF(f,()=>window.q223Resources.snapshot().globe.previewWorker),drag=await dragBegin(p,f,cd,390);await drag.move(drag.x+drag.box.width*.08,drag.y);
 await f.locator('html').evaluate(()=>new Promise((res,rej)=>{const a=performance.now(),tick=()=>{if(window.__q246DelayedId)res();else if(performance.now()-a>3000)rej(Error('no actual delayed worker job'));else setTimeout(tick,10)};tick()}));
 // Actual archive input changes data WHILE old worker message is deliberately delayed.
 await seek(f,day(old.a,old.m,4),old.m);
 await f.locator('html').evaluate(()=>new Promise((res,rej)=>{const a=performance.now(),tick=()=>{if(window.__q246DelayedReply)res();else if(performance.now()-a>1200)rej(Error('no actual delayed worker response'));else setTimeout(tick,10)};tick()}));
 for(let i=1;i<=8;i++){await drag.move(drag.x+drag.box.width*(.08+.36*i/8),drag.y);await sleep(55);}
 await drag.end();await settle(f);await sleep(150);
 const proof=await evalF(f,()=>({id:window.__q246DelayedId,reply:window.__q246DelayedReply,paintIds:window.__q246PaintIds,worker:window.q223Resources.snapshot().globe.previewWorker,utc:Number(document.documentElement.dataset.staticUtc),solar:Number(document.getElementById('globe').dataset.solarInstant)}));
 ok(proof.reply,'actual deliberately delayed worker response received');ok(!proof.paintIds.includes(proof.id),'stale old-time worker id never painted');ok(proof.worker.discarded>before.discarded,'actual generation discard');eq(proof.utc,day(old.a,old.m,4).utcMs);eq(proof.solar,day(old.a,old.m,4).modelMs);eq(errors,[]);eq(external,[]);return{before,...proof,expected:{utc:day(old.a,old.m,4).utcMs,solar:day(old.a,old.m,4).modelMs},checks:checks-c0,requests:requests.length-n0};
 }finally{await browser.close()}
}
async function transportRun(url){
 root=path.join(work,'worker-plain');const h=json(root,'active.json');ids=[h.previous,h.active];selected=0;const old=rows(root,ids[0]),start=Date.parse(old.m.generatedUtc),c0=checks,n0=requests.length;
 const browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});
 try{const p=await browser.newPage({viewport:{width:390,height:720},deviceScaleFactor:2,isMobile:true,hasTouch:true}),errors=[],external=[];p.on('pageerror',e=>errors.push(String(e)));await p.route('**/*',r=>new URL(r.request().url()).origin===new URL(url).origin?r.continue():(external.push(r.request().url()),r.abort()));await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc},start);await p.goto(url);await ready(p,ids[0]);const f=frame(p),d=json(root,'releases/'+ids[0]+'/release.json');
 const result=await evalF(f,async(h,bundle)=>{
  const {createPreviewRaster}=await import(new URL('./src/preview-raster.js',document.baseURI)),{createFineLoader}=await import(new URL('./src/detail-lod.js',document.baseURI));
  const loader=createFineLoader(),hash=async a=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',a)),x=>x.toString(16).padStart(2,'0')).join(''),prefix='../../shared-assets/'+bundle+'/';
  // Decode the original unmodified JPEG, exact Q240 palette formula (QA only).
  const img=new Image();img.src=prefix+'mars-viking.jpg';await img.decode();const mw=img.naturalWidth,mh=img.naturalHeight,c=document.createElement('canvas');c.width=mw;c.height=mh;const ctx=c.getContext('2d',{willReadFrequently:true});ctx.drawImage(img,0,0);const map=ctx.getImageData(0,0,mw,mh).data,base=new Uint8ClampedArray(map.length);
  for(let i=0;i<map.length;i+=4){const lum=.31*map[i]+.56*map[i+1]+.13*map[i+2];base[i]=((.75*map[i]+.25*lum-74)*1.1+74)*1.18;base[i+1]=((.75*map[i+1]+.25*lum-74)*1.1+74)*.98;base[i+2]=((.75*map[i+2]+.25*lum-74)*1.1+74)*.92;}c.width=c.height=1;img.removeAttribute('src');
  const changes=[];for(const id of [1,2])changes.push({level:0,id,data:await loader.coarse(prefix+'detail/'+Math.floor(id/4)+'-'+(id%4)+'.webp')});for(const id of [11,12])changes.push({level:1,id,data:await loader.load(id)});
  const local=createPreviewRaster();local.sync({base,mw,mh,changes});const w=new Worker(new URL('./src/preview-raster.js',document.baseURI),{type:'module'}),results=[];
  const message=x=>new Promise((ok,no)=>{const timer=setTimeout(()=>no(Error('worker transport timeout')),15000);w.onmessage=e=>{clearTimeout(timer);ok(e.data)};w.onerror=e=>{clearTimeout(timer);no(Error('worker transport error'))};w.postMessage(x);});
  const loaded=[new Set([1,2]),new Set([11,12])];
  try{for(const [i,yaw,tilt]of [[0,.20,.20],[1,165.4*Math.PI/180,8.3*Math.PI/180]]){
   const zoom=7.986077845281649,width=356,height=314,screenR=Math.min(width*.447,height*.45)*zoom,input={final:true,prefetch:true,w:712,h:628,width,height,screenR,r:screenR*(712/width),yaw,tilt,zoom,sun:{lat:8.1,lon:-70.5},impactTint:[123,82,61],trace:false};
   let planned=null,a=local.render(input,p=>{planned=p;return false;}),b=await message({type:'frame',id:i+1,input,base:i?null:base,mw,mh,changes:i?[]:changes}),demand=null;
   if(b.type==='demand'){
    demand={id:b.id,maskA:Array.from(planned.needed),maskB:Array.from(b.needed),fineA:Array.from(planned.fineNeeded),fineB:Array.from(b.fineNeeded),missing:b.missing,memory:b.memory};
    const arrived=[];for(const [level,mask]of [[0,b.needed],[1,b.fineNeeded]])for(let id=0;id<mask.length;id++)if(mask[id]&&!loaded[level].has(id)){
      const data=level?await loader.load(id):await loader.coarse(prefix+'detail/'+Math.floor(id/4)+'-'+(id%4)+'.webp');arrived.push({level,id,data});loaded[level].add(id);
    }
    local.sync({changes:arrived});a=local.render(input);b=await message({type:'resume',id:i+1,changes:arrived});demand.arrived=arrived.map(x=>[x.level,x.id]);demand.resumedId=b.id;
   }
   const ax=new Uint8ClampedArray(a.pixels),bx=new Uint8ClampedArray(b.pixels);let diffs=0;for(let j=0;j<ax.length;j++)diffs+=ax[j]!==bx[j];results.push({id:i+1,bytes:ax.length,diffs,shaA:await hash(ax),shaB:await hash(bx),coarseA:Array.from(a.needed),coarseB:Array.from(b.needed),fineA:Array.from(a.fineNeeded),fineB:Array.from(b.fineNeeded),scarA:a.scarPixels,scarB:b.scarPixels,memory:b.memory,renderPeak:b.renderPeak,final:b.final,demand});
  }}finally{w.terminate();}
  return{mw,mh,results,decoder:loader.stats()};
 },d.sharedAssets.bundle);
 for(const r of result.results){eq(r.diffs,0);eq(r.shaA,r.shaB);eq(r.coarseA,r.coarseB);eq(r.fineA,r.fineB);eq(r.scarA,r.scarB);eq(r.final,true);eq(r.memory.geometryBytes,0);eq(r.memory.imageBytes,0);eq(r.renderPeak.geometryBytes,712*628*32);}ok(result.results[1].scarA>0,'actual scar render');ok(result.results.some(x=>x.demand),'actual paused worker transport');for(const r of result.results)if(r.demand){eq(r.demand.maskA,r.demand.maskB);eq(r.demand.fineA,r.demand.fineB);eq(r.demand.arrived.length,r.demand.missing);eq(r.demand.id,r.demand.resumedId);}eq(errors,[]);eq(external,[]);return{...result,checks:checks-c0,requests:requests.length-n0};
 }finally{await browser.close()}
}
async function promotionRace(kind,url){
 root=path.join(work,'worker-plain');const h=json(root,'active.json');ids=[h.previous,h.active];selected=0;const old=rows(root,ids[0]),start=Date.parse(old.m.generatedUtc),c0=checks,n0=requests.length;
 const browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});
 try{let tileGateEnabled=false,tileGate=null;const p=await browser.newPage({viewport:{width:390,height:720},deviceScaleFactor:2,isMobile:true,hasTouch:true,reducedMotion:'reduce'}),errors=[],external=[];p.on('pageerror',e=>errors.push(String(e)));await p.route('**/*',async r=>{if(new URL(r.request().url()).origin!==new URL(url).origin){external.push(r.request().url());return r.abort()}if(kind==='tile'&&tileGateEnabled&&!tileGate&&r.request().url().includes('/detail-fine/'))await new Promise(res=>tileGate=res);return r.continue()});await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc;
  const Native=window.Worker;window.Worker=class extends Native{
   constructor(u,o){super(u,o);this.preview=String(u).includes('preview-raster.js');}
   set onmessage(fn){super.onmessage=e=>{if(this.preview&&e.data?.final&&window.__holdFinal){window.__holdFinal=false;window.__heldFinalId=e.data.id;window.__heldFinalBytes=e.data.pixels.byteLength;
    if(window.__readyCancel){fn.call(this,e);const g=window.q223Resources.snapshot().globe;window.__heldProof={id:e.data.id,bytes:e.data.pixels.byteLength,busy:(()=>{try{window.q211State.capture();return false;}catch(e){return String(e).includes('Завершите движение карты перед обновлением');}})(),worker:g.previewWorker,quality:document.getElementById('globe').dataset.renderMode,decoded:g.decode.finished,fineCached:g.fine.cached};window.__releaseFinal=()=>{};const el=document.querySelector('#archive-range');el.value=window.__readyCancel;el.dispatchEvent(new Event('input',{bubbles:true}));}
    else window.__releaseFinal=()=>fn.call(this,e);return;}fn.call(this,e);};}
  };
 },start);const cd=await p.context().newCDPSession(p);
 await p.goto(url);await ready(p,ids[0]);const f=frame(p);await waitFrame(f,nearest(old.a,start));await click(f,'#origin');await waitFrame(f,old.m.coverage.startUtcMs);await seek(f,day(old.a,old.m,2),old.m);await sleep(450);let zoom=1;for(let i=0;i<17;i++)zoom*=1.13;
 await camera(f,{yaw:.25,tilt:.20,zoom});await sleep(300);
 await evalF(f,()=>{window.__holdFinal=true;window.__paintedFinal=[];const c=document.getElementById('globe');new MutationObserver(()=>{if(c.dataset.previewRenderer==='worker-final')window.__paintedFinal.push(Number(c.dataset.previewWorkerId));}).observe(c,{attributes:true,attributeFilter:['data-preview-worker-id']});});
 if(kind==='ready')await evalF(f,(_,v)=>window.__readyCancel=v,Math.floor((day(old.a,old.m,4).modelMs-old.m.coverage.startModelMs)/1000));
 const before=await evalF(f,()=>window.q223Resources.snapshot().globe.previewWorker);tileGateEnabled=true;
 if(kind==='refresh'){const next=rows(root,ids[1]);await setClock(p,Date.parse(next.m.generatedUtc));selected=1;hold=true;await p.locator('#refresh').evaluate(e=>e.click());for(let i=0;i<120&&!gate;i++)await sleep(20);ok(gate,'actual gated package before drag');}
 const drag=await dragBegin(p,f,cd,390);
 for(let i=1;i<=9;i++){await drag.move(drag.x+drag.box.width*.44*i/9,drag.y);await sleep(55);}await drag.end();
 const waitHold=()=>evalF(f,()=>new Promise((res,rej)=>{const a=performance.now(),tick=()=>{if(window.__heldFinalId)res();else if(performance.now()-a>3000)rej(Error('no actual final worker response'));else setTimeout(tick,5)};tick()}));await waitHold();
 const held=await evalF(f,()=>window.__heldProof||({id:window.__heldFinalId,bytes:window.__heldFinalBytes,busy:(()=>{try{window.q211State.capture();return false;}catch(e){return String(e).includes('Завершите движение карты перед обновлением');}})(),worker:window.q223Resources.snapshot().globe.previewWorker,quality:document.getElementById('globe').dataset.renderMode,decoded:window.q223Resources.snapshot().globe.decode.finished,fineCached:window.q223Resources.snapshot().globe.fine.cached}));
 ok(held.busy&&held.quality==='interactive'&&held.worker.promotionActive,'actual held final response retains lease and prior preview');
 if(kind==='time')await seek(f,day(old.a,old.m,4),old.m);
 else if(kind==='ready'){ok(held.worker.readyPromotion&&held.worker.promotionHeldBytes===held.bytes,'actual ready full buffer held before commit');await waitFrame(f,day(old.a,old.m,4).utcMs);}
 else if(kind==='layer')await click(f,'button[data-layer="thermal"]');
 else if(kind==='pointer'){const d2=await dragBegin(p,f,cd,390);await d2.move(d2.x-d2.box.width*.05,d2.y);await sleep(40);await evalF(f,()=>window.__releaseFinal());await d2.end();}
 else if(kind==='tile'){ok(tileGate,'actual new fine tile gated during cold pan');tileGateEnabled=false;tileGate();tileGate=null;
  await evalF(f,(_,n)=>new Promise((res,rej)=>{const a=performance.now(),tick=()=>{const g=window.q223Resources.snapshot().globe;if(g.decode.finished>n.decoded&&g.fine.cached>n.fineCached)res();else if(performance.now()-a>3000)rej(Error('no actual new tile decode'));else setTimeout(tick,5)};tick()}),held);}
 else if(kind==='refresh'){hold=false;const g=gate;gate=null;g();await p.waitForFunction(()=>!document.querySelector('#refresh').disabled&&document.querySelector('#release-status').textContent.includes('Сохранена прежняя редакция'),null,{timeout:35000});eq(await p.locator('html').getAttribute('data-edition'),ids[0]);}
 else if(kind==='timeout')await sleep(550);
 if(kind!=='pointer')await evalF(f,()=>window.__releaseFinal());
 await settle(f,kind!=='layer');await sleep(150);
 const result=await evalF(f,()=>({id:window.__heldFinalId,paintIds:window.__paintedFinal,worker:window.q223Resources.snapshot().globe.previewWorker,utc:Number(document.documentElement.dataset.staticUtc),solar:Number(document.getElementById('globe').dataset.solarInstant),layer:document.getElementById('globe').dataset.layer,quality:document.getElementById('globe').dataset.renderMode,fineCached:window.q223Resources.snapshot().globe.fine.cached}));
 if(kind!=='refresh'){ok(!result.paintIds.includes(held.id),'stale held final id never painted');ok(result.worker.finalCanceled>before.finalCanceled,'final cancel recorded');}
 else {const exact=await snapshot(f);await p.locator('#refresh').click();await ready(p,ids[1]);await settle(f);eq(await snapshot(f),exact,'exact final refresh retry');result.retry=true;}eq(result.worker.promotionHeldBytes,0);eq(result.quality,'settled');if(kind==='time'||kind==='ready'){eq(result.utc,day(old.a,old.m,4).utcMs);eq(result.solar,day(old.a,old.m,4).modelMs);}if(kind==='layer')eq(result.layer,'thermal');if(kind==='timeout')ok(result.worker.timeouts>before.timeouts,'actual final deadline fallback');
 eq(errors,[]);eq(external,[]);return{kind,before,held,result,exact:await snapshot(f),checks:checks-c0,requests:requests.length-n0};
 }finally{if(gate){hold=false;gate();gate=null;}await browser.close()}
}
async function capRun(mode,url){
 root=path.join(work,mode);const h=json(root,'active.json');ids=[h.previous,h.active];selected=0;const old=rows(root,ids[0]),start=Date.parse(old.m.generatedUtc),c0=checks,n0=requests.length;
 const browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});
 try{const p=await browser.newPage({viewport:{width:1800,height:1100},deviceScaleFactor:2,reducedMotion:'reduce'}),errors=[],external=[];p.on('pageerror',e=>errors.push(String(e)));await p.route('**/*',r=>new URL(r.request().url()).origin===new URL(url).origin?r.continue():(external.push(r.request().url()),r.abort()));await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc},start);
 const cd=await p.context().newCDPSession(p);await p.goto(url);await ready(p,ids[0]);const f=frame(p);await waitFrame(f,nearest(old.a,start));await click(f,'#origin');await waitFrame(f,old.m.coverage.startUtcMs);await seek(f,day(old.a,old.m,2),old.m);await sleep(450);let zoom=1;for(let i=0;i<17;i++)zoom*=1.13;
 await camera(f,{yaw:.25,tilt:.20,zoom});await click(f,'#fullscreen');await sleep(400);await settle(f);await sleep(300);const before=await evalF(f,()=>window.q223Resources.snapshot().globe.previewWorker);
 const drag=await dragBegin(p,f,cd,1440);for(let i=1;i<=9;i++){await drag.move(drag.x+drag.box.width*.44*i/9,drag.y);await sleep(55);}await drag.end();await settle(f);const after=await evalF(f,()=>window.q223Resources.snapshot().globe.previewWorker),natural=await snapshot(f);
 ok(natural.size[0]*natural.size[1]>600000,'actual original full extent exceeds promotion cap');if(mode==='worker-plain'){ok(after.promotionCapRejects>before.promotionCapRejects,'actual full cap fallback');eq(after.finalPainted,before.finalPainted);eq(after.demandAccepted,before.demandAccepted);}
 const exact=natural;eq(errors,[]);eq(external,[]);return{mode,before,after,natural,exact,checks:checks-c0,requests:requests.length-n0};
 }finally{await browser.close()}
}
async function safetyRun(kind,width,url){
 root=path.join(work,'safe-plain');const h=json(root,'active.json');ids=[h.previous,h.active];selected=0;const old=rows(root,ids[0]),start=Date.parse(old.m.generatedUtc),c0=checks,n0=requests.length;
 const browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});
 try{const p=await browser.newPage({viewport:{width,height:width===1440?900:720},deviceScaleFactor:width===1440?1:2,isMobile:width!==1440,hasTouch:width!==1440,reducedMotion:'reduce'}),errors=[],external=[];p.on('pageerror',e=>errors.push(String(e)));await p.route('**/*',r=>new URL(r.request().url()).origin===new URL(url).origin?r.continue():(external.push(r.request().url()),r.abort()));await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc;
  const Native=window.Worker;window.Worker=class extends Native{
   constructor(u,o){super(u,o);this.preview=String(u).includes('preview-raster.js');}
   set onmessage(fn){super.onmessage=e=>{if(this.preview&&e.data?.final&&window.__faultKind==='wire'){window.__faultKind=null;window.__faultedId=e.data.id;fn.call(this,{data:{...e.data,pixels:new ArrayBuffer(4)}});return;}fn.call(this,e);};}
  };
  const old=CanvasRenderingContext2D.prototype.putImageData;CanvasRenderingContext2D.prototype.putImageData=function(im,...rest){if(this.canvas.id==='globe'&&im.width*im.height>360000&&window.__faultKind==='canvas'){window.__faultKind=null;window.__faultedId=Number(this.canvas.dataset.previewWorkerId||0);window.__faultCanvas=true;throw Error('intentional one-shot full Canvas fault');}return old.call(this,im,...rest);};
 },start);const cd=await p.context().newCDPSession(p);
 await p.goto(url);await ready(p,ids[0]);const f=frame(p);await waitFrame(f,nearest(old.a,start));await click(f,'#origin');await waitFrame(f,old.m.coverage.startUtcMs);await seek(f,day(old.a,old.m,2),old.m);await sleep(450);let zoom=1;for(let i=0;i<17;i++)zoom*=1.13;
 if(kind==='normal'){await camera(f,{yaw:.10,tilt:.20,zoom});await camera(f,{yaw:.17,tilt:.20,zoom});}
 await camera(f,{yaw:.25,tilt:.20,zoom});await sleep(300);
 const before=await evalF(f,()=>window.q223Resources.snapshot().globe.previewWorker),drag=await dragBegin(p,f,cd,width);
 await evalF(f,(_,kind)=>{window.__faultKind=kind==='normal'?null:kind;window.__opaque=[];window.__sampling=true;const c=document.getElementById('globe'),tick=()=>{if(!window.__sampling)return;window.__opaque.push(c.getContext('2d').getImageData(Math.floor(c.width/2),Math.floor(c.height/2),1,1).data[3]);requestAnimationFrame(tick)};requestAnimationFrame(tick)},kind);
 for(let i=1;i<=9;i++){await drag.move(drag.x+drag.box.width*.44*i/9,drag.y);await sleep(55);}await drag.end();await settle(f);await sleep(100);
 const result=await evalF(f,()=>{window.__sampling=false;return{worker:window.q223Resources.snapshot().globe.previewWorker,faultedId:window.__faultedId||0,faultCanvas:!!window.__faultCanvas,opaque:window.__opaque,renderer:document.getElementById('globe').dataset.previewRenderer}}),natural=await snapshot(f);
 ok(result.opaque.length>5&&result.opaque.every(x=>x===255),'no blank presented Canvas center during fault/settled');
 if(kind==='normal')ok(result.worker.finalPainted>before.finalPainted&&result.renderer==='worker-final','normal safe final commit');
 else{ok(result.faultedId>0&&result.worker.finalCanceled>before.finalCanceled,'actual fault exact fallback');eq(result.worker.finalPainted,before.finalPainted);eq(result.renderer,'main');if(kind==='canvas')ok(result.faultCanvas&&result.worker.finalReady>before.finalReady,'actual deferred Canvas put failure');}
 await camera(f,{yaw:.10,tilt:.20,zoom});const exact=await snapshot(f);eq(errors,[]);eq(external,[]);return{kind,width,before,result,natural,exact,checks:checks-c0,requests:requests.length-n0};
 }finally{await browser.close()}
}
async function maskRace(kind,url){
 root=path.join(work,'worker-plain');const h=json(root,'active.json');ids=[h.previous,h.active];selected=0;const old=rows(root,ids[0]),start=Date.parse(old.m.generatedUtc),c0=checks,n0=requests.length;
 const browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});
 try{let tileGateEnabled=false,tileGate=null;const p=await browser.newPage({viewport:{width:1440,height:900},deviceScaleFactor:1,reducedMotion:'reduce'}),errors=[],external=[],gated=[];
 p.on('pageerror',e=>errors.push(String(e)));await p.route('**/*',async r=>{if(new URL(r.request().url()).origin!==new URL(url).origin){external.push(r.request().url());return r.abort()}if(tileGateEnabled&&!tileGate&&r.request().url().includes('/detail-fine/')){gated.push(r.request().url());await new Promise(res=>tileGate=res);}return r.continue()});
 await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc;
  const Native=window.Worker;window.Worker=class extends Native{
   constructor(u,o){super(u,o);this.preview=String(u).includes('preview-raster.js');}
   set onmessage(fn){super.onmessage=e=>{if(this.preview&&e.data?.type==='demand'){window.__lastMask={id:e.data.id,missing:e.data.missing,loaded:e.data.loaded,needed:Array.from(e.data.needed),fineNeeded:Array.from(e.data.fineNeeded),memory:e.data.memory};}if(this.preview&&e.data?.type==='demand'&&window.__holdMask){window.__holdMask=false;window.__heldMask=window.__lastMask;window.__releaseMask=()=>fn.call(this,e);return;}fn.call(this,e);};}
  };
 },start);const cd=await p.context().newCDPSession(p);
 await p.goto(url);await ready(p,ids[0]);const f=frame(p);await waitFrame(f,nearest(old.a,start));await click(f,'#origin');await waitFrame(f,old.m.coverage.startUtcMs);await seek(f,day(old.a,old.m,2),old.m);await sleep(450);let zoom=1;for(let i=0;i<12;i++)zoom*=1.13;
 // Real 433% full radius crosses fine threshold while original <=600px moving radius cannot.
 // Latitude25° avoids four-way tile corner; yaw34°→~16° crosses one new longitude tile.
 await camera(f,{yaw:.60,tilt:25*Math.PI/180,zoom});await sleep(300);
 const stale=['pointer','time','layer'].includes(kind);await evalF(f,(_,v)=>{window.__holdMask=v;window.__finalIds=[];const c=document.getElementById('globe');new MutationObserver(()=>{if(c.dataset.previewRenderer==='worker-final')window.__finalIds.push(Number(c.dataset.previewWorkerId));}).observe(c,{attributes:true,attributeFilter:['data-preview-worker-id']});},stale);
 const before=await evalF(f,()=>window.q223Resources.snapshot().globe.previewWorker);
 if(kind==='refresh'){const next=rows(root,ids[1]);await setClock(p,Date.parse(next.m.generatedUtc));selected=1;hold=true;await p.locator('#refresh').evaluate(e=>e.click());for(let i=0;i<120&&!gate;i++)await sleep(20);ok(gate,'actual gated package before pan');}
 tileGateEnabled=!stale;
 const drag=await dragBegin(p,f,cd,1440);for(let i=1;i<=42;i++){await drag.move(drag.x+drag.box.width*.44*i/42,drag.y);await sleep(55);}await drag.end();
 if(stale){
  await evalF(f,()=>new Promise((res,rej)=>{const a=performance.now(),tick=()=>{if(window.__heldMask)res();else if(performance.now()-a>3000)rej(Error('no actual full demand mask'));else setTimeout(tick,5)};tick()}));
  const held=await evalF(f,()=>({mask:window.__heldMask,worker:window.q223Resources.snapshot().globe.previewWorker,busy:(()=>{try{window.q211State.capture();return false;}catch(e){return String(e).includes('Завершите движение карты перед обновлением')}})()}));
  ok(held.busy&&held.mask.missing>0&&held.mask.missing<=2&&held.worker.promotionActive,'actual held exact mask/lease');
  let d2=null;if(kind==='pointer'){d2=await dragBegin(p,f,cd,1440);}else if(kind==='time')await seek(f,day(old.a,old.m,4),old.m);else await click(f,'button[data-layer="thermal"]');
  // Wait actual cancellation before delivering old queued callback.
  await evalF(f,(_,id)=>new Promise((res,rej)=>{const a=performance.now(),tick=()=>{const q=window.q223Resources.snapshot().globe.previewWorker;if(!q.promotionActive||q.finalCanceled>0)res();else if(performance.now()-a>2000)rej(Error('demand generation not canceled'));else setTimeout(tick,5)};tick()}),held.mask.id);
  const delivered=await evalF(f,()=>{const a=window.q223Resources.snapshot().globe.previewWorker;window.__releaseMask();const b=window.q223Resources.snapshot().globe.previewWorker;return{receivedBefore:a.demandReceived,receivedAfter:b.demandReceived,acceptedBefore:a.demandAccepted,acceptedAfter:b.demandAccepted};});
  eq(delivered.receivedAfter,delivered.receivedBefore,'old stale mask never reaches new generation');eq(delivered.acceptedAfter,delivered.acceptedBefore,'stale mask cannot enqueue demand');
  if(d2){await d2.move(d2.x-d2.box.width*.05,d2.y);await d2.end();}
  await settle(f,kind!=='layer');const result=await evalF(f,()=>({worker:window.q223Resources.snapshot().globe.previewWorker,ids:window.__finalIds,solar:Number(document.getElementById('globe').dataset.solarInstant),layer:document.getElementById('globe').dataset.layer}));ok(!result.ids.includes(held.mask.id),'old demand id never painted');if(kind==='time')eq(result.solar,day(old.a,old.m,4).modelMs);if(kind==='layer')eq(result.layer,'thermal');eq(errors,[]);eq(external,[]);return{kind,before,held,delivered,result,exact:await snapshot(f),checks:checks-c0,requests:requests.length-n0};
 }
 // Actual accepted mask: pause the single verified fine tile request.
 for(let i=0;i<200&&!tileGate;i++)await sleep(5);ok(tileGate,'actual mask-triggered new fine HTTP gated');
 await evalF(f,()=>new Promise((res,rej)=>{const a=performance.now(),tick=()=>{if(window.q223Resources.snapshot().globe.previewWorker.demandWaiting)res();else if(performance.now()-a>2000)rej(Error('no actual accepted demand'));else setTimeout(tick,5)};tick()}));
 const held=await evalF(f,()=>({mask:window.__lastMask,worker:window.q223Resources.snapshot().globe.previewWorker,busy:(()=>{try{window.q211State.capture();return false;}catch(e){return String(e).includes('Завершите движение карты перед обновлением')}})(),quality:document.getElementById('globe').dataset.renderMode}));
 ok(held.busy&&held.worker.demandWaiting&&held.worker.awaitingDemand&&held.worker.demandStats.accepted>before.demandStats.accepted,'actual demand accepted while full geometry retained and lease busy');eq(held.quality,'interactive');eq(gated.length,1);const target=gated[0].match(/detail-fine\/(\d+)-(\d+)\.webp$/);ok(target&&held.mask.fineNeeded[Number(target[1])*8+Number(target[2])]>0,'actual gated tile belongs to exact full mask');
 if(kind==='refresh'){hold=false;const g=gate;gate=null;g();await p.waitForFunction(()=>!document.querySelector('#refresh').disabled&&document.querySelector('#release-status').textContent.includes('Сохранена прежняя редакция'),null,{timeout:35000});eq(await p.locator('html').getAttribute('data-edition'),ids[0]);}
 else if(kind==='late'){await evalF(f,(_,n)=>new Promise((res,rej)=>{const a=performance.now(),tick=()=>{const q=window.q223Resources.snapshot().globe.previewWorker;if(q.demandStats.deadline>n&&q.demandResumed>0)res();else if(performance.now()-a>3000)rej(Error('actual demand deadline did not resume'));else setTimeout(tick,5)};tick()}),before.demandStats.deadline);}
 else if(kind==='ready'){/* release immediately before bounded deadline */}
 tileGateEnabled=false;tileGate();tileGate=null;
 await settle(f);await sleep(100);const exact=await snapshot(f),result=await evalF(f,()=>({worker:window.q223Resources.snapshot().globe.previewWorker,ids:window.__finalIds,solar:Number(document.getElementById('globe').dataset.solarInstant),layer:document.getElementById('globe').dataset.layer}));
 eq(result.worker.demandLease,false);eq(result.worker.demandWaiting,false);eq(exact.coverage,1);if(kind==='late')ok(result.worker.demandStats.deadline>before.demandStats.deadline,'bounded wait expired, late verified refinement exact');
 if(kind==='refresh'){await p.locator('#refresh').click();await ready(p,ids[1]);await settle(f);eq(await snapshot(f),exact,'exact refresh retry after demand lease');result.retry=true;}
 if(kind==='ready')ok(result.worker.demandStats.allReady>before.demandStats.allReady&&result.worker.demandResumed>before.demandResumed,'single paused job resumed with actual new verified tile');
 eq(errors,[]);eq(external,[]);return{kind,before,held,result,gated:gated.map(x=>new URL(x).pathname),exact,checks:checks-c0,requests:requests.length-n0};
 }finally{if(gate){hold=false;gate();gate=null;}await browser.close()}
}
async function layerRun(mode,width,url){
 root=path.join(work,mode);const h=json(root,'active.json');ids=[h.previous,h.active];selected=0;const old=rows(root,ids[0]),start=Date.parse(old.m.generatedUtc),c0=checks,n0=requests.length;
 const browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});
 try{const p=await browser.newPage({viewport:{width,height:width===1440?900:720},deviceScaleFactor:width===1440?1:2,isMobile:width!==1440,hasTouch:width!==1440,reducedMotion:'reduce'}),errors=[],external=[];p.on('pageerror',e=>errors.push(String(e)));await p.route('**/*',r=>new URL(r.request().url()).origin===new URL(url).origin?r.continue():(external.push(r.request().url()),r.abort()));await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc},start);
 await p.goto(url);await ready(p,ids[0]);const f=frame(p);await waitFrame(f,nearest(old.a,start));await click(f,'#origin');await waitFrame(f,old.m.coverage.startUtcMs);await seek(f,day(old.a,old.m,2),old.m);await sleep(450);
 let zoom=1;for(let i=0;i<17;i++)zoom*=1.13;
 const views=[];for(const layer of ['world','elevation','thermal','environment']){await click(f,'button[data-layer="'+layer+'"]');if(layer==='elevation')await f.locator('#height-status').filter({hasText:'СЕТКА'}).waitFor({timeout:15000});await camera(f,{yaw:.10,tilt:.20,zoom});views.push({layer,...await snapshot(f)});}
 eq(errors,[]);eq(external,[]);return{mode,width,views,checks:checks-c0,requests:requests.length-n0};
 }finally{await browser.close()}
}
(async()=>{await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+base;
 const prior=process.env.Q258_RESUME&&fs.existsSync(out)?JSON.parse(fs.readFileSync(out)):null;
 const guards=prior?.guards??[],layers=prior?.layers??[],races=prior?.races??[],caps=prior?.caps??[],safety=prior?.safety??[],maskRaces=prior?.maskRaces??[];let stale=prior?.stale??null,transport=prior?.transport??null;
 if(prior){checks=prior.checks;denied=prior.denied;bytes=prior.bytes;}
 const save=(complete=false)=>fs.writeFileSync(out,JSON.stringify({guards,layers,stale,transport,races,caps,safety,maskRaces,checks,denied,requests:(prior?.requests||0)+requests.length,bytes,complete},null,2)+'\n');
 try{for(const width of [390,320,1440])if(!guards.some(x=>x.width===width&&!x.failWorker)){guards.push(await guardRun(width,url,false));console.log(width,'retention + park exact');save();}
 if(!guards.some(x=>x.failWorker)){guards.push(await guardRun(390,url,true));console.log('actual worker failure fallback exact');save();}
 for(const width of [390,320,1440])if(!layers.some(x=>x.width===width)){const a=await layerRun('oracle',width,url),b=await layerRun('worker-plain',width,url);eq(a.views,b.views,'all four exact settled layer pixels '+width);layers.push(a,b);console.log(width,'four exact layers');save();}
 if(!stale){stale=await staleRun(url);console.log('actual delayed stale worker rejected');save();}
 if(!transport){transport=await transportRun(url);console.log('actual full worker transfer exact + scar');save();}
 for(const kind of ['time','ready','layer','pointer','tile','refresh','timeout'])if(!races.some(x=>x.kind===kind)){races.push(await promotionRace(kind,url));console.log('final race',kind,'exact fallback');save();}
 for(const mode of ['oracle','worker-plain'])if(!caps.some(x=>x.mode===mode)){caps.push(await capRun(mode,url));save();}
 eq(caps[0].exact,caps[1].exact,'actual cap full extent parity');console.log('actual cap fallback exact');
 for(const [kind,width] of [['normal',390],['normal',320],['normal',1440],['wire',390],['canvas',390]])if(!safety.some(x=>x.kind===kind&&x.width===width)){safety.push(await safetyRun(kind,width,url));console.log('separate fail closed hardening',kind,width);save();}
 for(const kind of ['pointer','time','layer','ready','late','refresh'])if(!maskRaces.some(x=>x.kind===kind)){maskRaces.push(await maskRace(kind,url));console.log('actual mask lease',kind);save();}
 eq(denied,0);save(true);
 }finally{server.close()}
})().catch(e=>{console.error(e);process.exitCode=1;server.close()});
