const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),zlib=require('node:zlib'),crypto=require('node:crypto'),{chromium}=require('playwright');
const work=path.resolve(process.argv[2]),out=process.argv[3],base='/living-mars/preview/lm09-full/';
const types={'.html':'text/html','.js':'text/javascript','.mjs':'text/javascript','.css':'text/css','.json':'application/json','.gz':'application/gzip','.jpg':'image/jpeg','.webp':'image/webp','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
let root,ids,selected=0,later=false,fault='',gate=null,requests=[],denied=0,bytes=0,checks=0;
const read=(r,n)=>fs.readFileSync(path.join(r,n)),json=(r,n)=>JSON.parse(read(r,n));
const eq=(a,b,m)=>{assert.deepEqual(a,b,m);checks++},ok=(a,m)=>{assert.ok(a,m);checks++};
function rows(r,id){const m=json(r,'releases/'+id+'/data/snapshots/manifest.json'),a=new Map();for(const t of m.tiers)for(const d of t.chunks)for(const x of JSON.parse(zlib.gunzipSync(read(r,'shared-chunks/'+d.sha256+'.json.gz'))).records)a.set(x.utcMs,x);return {m,a};}
const server=http.createServer(async(req,res)=>{
 const pathname=new URL(req.url,'http://127.0.0.1').pathname;
 if(pathname.endsWith('/favicon.ico'))return res.writeHead(204).end();
 if(!pathname.startsWith(base)){denied++;return res.writeHead(404).end()}
 let rel=pathname.slice(base.length)||'index.html';const r=later?path.join(work,'gen4'):root;let alias=null,aliasBytes=null;
 if(fault==='shell'){const d=json(r,'releases/'+ids[selected]+'/release.json');d.files['src/app.js'].sha256='f'.repeat(64);aliasBytes=Buffer.from(JSON.stringify(d));alias=crypto.createHash('sha256').update(aliasBytes).digest('hex')}
 function send(b,type='application/json'){requests.push({rel,bytes:b.length});bytes+=b.length;res.writeHead(200,{'Content-Type':type,'Cache-Control':'no-store','Content-Length':b.length});res.end(b)}
 if(rel==='active.json'){
  if(fault==='offline'){requests.push({rel,bytes:0});return res.writeHead(503).end()}
  if(fault==='bad-pointer')return send(Buffer.from('{"schema":"living-mars-static-head-v1","active":"../bad"}'));
  return send(Buffer.from(JSON.stringify({schema:'living-mars-static-head-v1',active:alias||ids[selected],previous:selected===1?ids[0]:null})))
 }
 if(alias&&rel==='releases/'+alias+'/release.json')return send(aliasBytes);
 if(alias&&rel.startsWith('releases/'+alias+'/'))rel=rel.replace(alias,ids[selected]);
 if(fault==='bad-descriptor'&&rel==='releases/'+ids[selected]+'/release.json')return send(Buffer.from('{}'));
 if(fault==='chunk'&&rel.startsWith('shared-chunks/'))return send(Buffer.from('bad'),'application/gzip');
 if(fault==='rollup'&&rel==='releases/'+ids[selected]+'/data/snapshots/rollups/manifest.json')return res.writeHead(404).end();
 if(fault==='race'&&rel.startsWith('shared-chunks/')&&!gate){await new Promise(r=>gate=r)}
 const f=path.join(r,rel);if(!fs.existsSync(f)||!fs.statSync(f).isFile()||/(?:^|\/)(?:checkpoints|world\.js|checkpoint-cache\.js|water-replay\.js|hydrology\.js)(?:\/|$)/.test(rel)){
  denied++;return res.writeHead(404).end();
 }
 send(fs.readFileSync(f),types[path.extname(f)]||'application/octet-stream');
});
const sleep=ms=>new Promise(r=>setTimeout(r,ms));
const ready=(p,id)=>p.waitForFunction(x=>document.documentElement.dataset.edition===x,id,{timeout:35000});
const status=(p,x)=>p.waitForFunction(s=>!document.querySelector('#refresh').disabled&&document.querySelector('#release-status').textContent.includes(s),x,{timeout:35000});
const frame=p=>p.frameLocator('iframe:not(.candidate)');const waitFrame=(f,u)=>f.locator('html[data-static-utc="'+u+'"]').waitFor({timeout:15000});
const click=(f,s)=>f.locator(s).click();const select=(f,s,v)=>f.locator(s).selectOption(String(v));
async function metrics(cdp,bc){
 const m=await cdp.send('Performance.getMetrics'),heap=await cdp.send('Runtime.getHeapUsage'),dom=await cdp.send('Memory.getDOMCounters'),p=await bc.send('SystemInfo.getProcessInfo');let rssKb=0,n=0;
 for(const x of p.processInfo){try{let v=fs.readFileSync('/proc/'+x.id+'/status','utf-8').match(/^VmRSS:\s+(\d+) kB/m);if(v){rssKb+=Number(v[1]);n++}}catch{}}
 return {heap,dom,processCount:p.processInfo.length,rssKb,n,cpu:p.processInfo.reduce((a,x)=>a+x.cpuTime,0),metrics:Object.fromEntries(m.metrics.filter(x=>['TaskDuration','ScriptDuration','JSHeapUsedSize','JSHeapTotalSize','Nodes','LayoutDuration','RecalcStyleDuration'].includes(x.name)).map(x=>[x.name,x.value]))};
}
async function state(f){return f.locator('html').evaluate(()=>{
 const x=window.q211State.capture();delete x.revision;delete x.focus;if(x.camera.spin)x.camera.yaw=0;
 return {state:x,journal:[...document.querySelectorAll('.journal-jump')].map(e=>[e.dataset.journalKey,e.dataset.ms]),compare:document.querySelector('#compare-table').textContent,pressure:document.querySelector('#pressure').textContent,temp:document.querySelector('#temperature').textContent,renderSerial:document.querySelector('#globe').dataset.renderSerial,utc:Number(document.documentElement.dataset.staticUtc),model:Number(document.documentElement.dataset.staticFrame),interval:document.querySelector('#interval').dataset.endModelMs,rollup:document.querySelector('#surface-observer').dataset.rollupStatus,marker:window.__sentinel||null,canvasSame:window.__canvas===document.querySelector('#globe')};
});}
const publicState=x=>{let s=structuredClone(x);delete s.renderSerial;delete s.marker;delete s.canvasSame; s.state.scroll=[0,0];return s};
function nearest(a,u){return [...a.keys()].sort((x,y)=>Math.abs(x-u)-Math.abs(y-u)||x-y)[0]}
function snapshotByDay(a,m,n){return [...a.values()].find(x=>x.modelMs===m.coverage.startModelMs+n*86400000)}
async function seek(f,r,m){await f.locator('#archive-range').evaluate((e,s)=>{e.value=s;e.dispatchEvent(new Event('input',{bubbles:true}))},Math.floor((r.modelMs-m.coverage.startModelMs)/1000));await waitFrame(f,r.utcMs)}
async function setClock(p,t){await p.evaluate(x=>window.testUtc=x,t)}
async function failure(p,mode,kind){const f=frame(p),b=await state(f);fault=kind;await p.locator('#refresh').click();await status(p,'Сохранена прежняя редакция');fault='';eq(await p.locator('html').getAttribute('data-edition'),ids[0],kind);eq(await p.locator('iframe').count(),1);const a=await state(f);eq(publicState(a),publicState(b),kind);eq(a.marker,b.marker);eq(a.canvasSame,b.canvasSame);return kind;}
const stat=a=>{const b=[...a].sort((a,b)=>a-b);return {count:b.length,max:b.at(-1)??null,p50:b[Math.floor(b.length/2)]??null,p95:b[Math.max(0,Math.ceil(b.length*.95)-1)]??null}};
async function settle(f){await sleep(300);const c=f.locator('#globe');await c.locator('xpath=.').waitFor();await f.locator('#globe[data-render-mode="settled"][data-render-spin="false"]:not([data-detail-status="loading"])').waitFor({timeout:30000});await c.evaluate(e=>new Promise((res,rej)=>{const t=performance.now();const tick=()=>{if(e.width>1&&e.dataset.renderMode==='settled'&&e.dataset.detailStatus!=='loading'&&Number(e.dataset.detailFineInflight||0)===0)res();else if(performance.now()-t>25000)rej(Error('settle after park'));else setTimeout(tick,50)};tick()}));await sleep(75);eq(await c.getAttribute('data-render-mode'),'settled','settled frame');}
async function snap(f){return f.locator('#globe').evaluate(async e=>{if(e.width<=1||e.dataset.renderMode!=='settled')throw Error('capture not settled');const raw=e.getContext('2d').getImageData(0,0,e.width,e.height).data,sha=Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',raw))).map(v=>v.toString(16).padStart(2,'0')).join('');const meta={};for(const k of ['layer','detailLevel','detailRequested','detailFineCoverage','detailFineWeight','detailStatus','kmPerCssPixel','centerIncidence','impactOverlay','impactVisible','impactDiameterPx','impactX','impactY','impactPixels','centerThermalC','thermalKernel','solarInstant','renderWidth','renderHeight'])meta[k]=e.dataset[k]??null;return {sha,width:e.width,height:e.height,meta,coord:document.querySelector('#coord').textContent,zoom:document.querySelector('#zoom').textContent,previewVisible:[...e.parentElement.children].some(n=>n.textContent==='Быстрый просмотр · чёткая карта после остановки'&&!n.hidden)};});}
async function home(f,presses){const c=f.locator('#globe');await c.scrollIntoViewIfNeeded();await c.press('Home');for(let j=0;j<presses;j++)await c.press('+');await settle(f);}
async function dragBegin(p,f,cd,width){const c=f.locator('#globe');await c.scrollIntoViewIfNeeded();const box=await c.boundingBox(),x=box.x+box.width*.50,y=box.y+box.height*.52,touch=width!==1440;
 if(touch)await cd.send('Input.dispatchTouchEvent',{type:'touchStart',touchPoints:[{x,y,id:0}]});else{await p.mouse.move(x,y);await p.mouse.down();}
 return {box,x,y,touch,async move(xx,yy){if(touch)await cd.send('Input.dispatchTouchEvent',{type:'touchMove',touchPoints:[{x:xx,y:yy,id:0}]});else await p.mouse.move(xx,yy);},async end(){if(touch)await cd.send('Input.dispatchTouchEvent',{type:'touchEnd',touchPoints:[]});else await p.mouse.up();}};
}
async function timed(p,f,cd,width,kind){const c=f.locator('#globe'),b0=bytes,r0=requests.length,m0=await cd.send('Performance.getMetrics');let sampled;
 const resourcesBefore=await c.evaluate(()=>{window.__q234Observer?.disconnect();window.__q234Long=[];if(PerformanceObserver.supportedEntryTypes.includes('longtask')){window.__q234Observer=new PerformanceObserver(ls=>{for(const e of ls.getEntries())if(window.__q234Long.length<256)window.__q234Long.push(e.duration)});window.__q234Observer.observe({type:'longtask'});}return window.q223Resources.snapshot();});
 const sample=()=>c.evaluate(e=>new Promise(resolve=>{let ts=performance.now(),last=ts,serial=e.dataset.renderSerial,gaps=[],rows=[];function go(t){if(e.dataset.renderSerial!==serial){serial=e.dataset.renderSerial;const d=e.dataset;rows.push({ms:+d.renderMs,geometry:+d.geometryMs,raster:+d.rasterMs,ui:+d.uiMs,blit:+d.blitMs,width:+d.renderWidth,height:+d.renderHeight,quality:d.renderMode,preview:[...e.parentElement.children].some(n=>n.textContent==='Быстрый просмотр · чёткая карта после остановки'&&!n.hidden),previewLimit:+(d.previewLimit??0),previewOriginal:+(d.previewOriginalLimit??0)})}gaps.push(t-last);last=t;if(t-ts>=2500){resolve({elapsed:t-ts,gaps,rows})}else requestAnimationFrame(go)}requestAnimationFrame(go)}));
 if(kind==='spin'){await click(f,'#rotate');sampled=await sample();await click(f,'#rotate');}
 else{const drag=await dragBegin(p,f,cd,width),sampling=sample();let moves=0;const t0=performance.now();for(let i=1;i<=42;i++){const t=i*2*Math.PI/21;await sleep(Math.max(0,t0+i*55-performance.now()));await drag.move(drag.x+drag.box.width*.19*Math.sin(t),drag.y+drag.box.height*.13*Math.sin(t*2));moves++;}await drag.end();sampled=await sampling;sampled.moves=moves;}
 const m1=await cd.send('Performance.getMetrics'),heap=await cd.send('Runtime.getHeapUsage');const longTasks=await c.evaluate(()=>{window.__q234Observer?.disconnect();return window.__q234Long});await settle(f);const s=await snap(f);eq(s.previewVisible,false,'preview badge clears');const {rows,gaps,elapsed,moves}=sampled;const metric=(m,k)=>m.metrics.find(x=>x.name===k)?.value??null;
 return {kind,elapsed,moves:moves??null,gaps:stat(gaps),gapRows:gaps,draws:stat(rows.map(r=>r.ms)),raster:stat(rows.map(r=>r.raster)),geometry:stat(rows.map(r=>r.geometry)),ui:stat(rows.map(r=>r.ui)),blit:stat(rows.map(r=>r.blit)),edge:stat(rows.map(r=>Math.max(r.width,r.height))),previewRows:rows.filter(r=>r.quality==='interactive').length,badgeRows:rows.filter(r=>r.preview).length,reducedRows:rows.filter(r=>r.previewLimit>0&&r.previewLimit<r.previewOriginal&&r.quality==='interactive').length,rows,taskCpuDelta:metric(m1,'TaskDuration')-metric(m0,'TaskDuration'),scriptCpuDelta:metric(m1,'ScriptDuration')-metric(m0,'ScriptDuration'),heap,resourcesBefore,longTasks,resources:await c.evaluate(()=>window.q223Resources.snapshot()),additionalBytes:bytes-b0,additionalRequests:requests.length-r0,settledDims:[s.width,s.height]};
}
async function bench(p,f,cd,width,mode){const observed=[];for(const presses of [0,5,17]){await home(f,presses);const settled=await snap(f),spin=await timed(p,f,cd,width,'spin');await home(f,presses);const drag=await timed(p,f,cd,width,'drag');observed.push({presses,settled,spin,drag});console.log('motion',mode,width,settled.zoom,spin.gaps.p95,drag.gaps.p95)}
 await click(f,'#world-impact-focus');await f.locator('#globe').scrollIntoViewIfNeeded();await settle(f);const overlays=[];
 for(const layer of ['world','elevation','thermal','environment']){await click(f,'button[data-layer="'+layer+'"]');await f.locator('#globe').scrollIntoViewIfNeeded();await f.locator('#globe[data-layer="'+layer+'"]').waitFor();if(layer==='elevation')await f.locator('#height-status').filter({hasText:'СЕТКА'}).waitFor();await settle(f);overlays.push(await snap(f));}
 await click(f,'button[data-layer="world"]');await home(f,0);return {observed,overlays};}
async function raceGate(p){fault='race';await p.locator('#refresh').evaluate(e=>e.click());for(let i=0;i<100&&!gate;i++)await sleep(50);ok(gate,'async candidate read began');}
async function releaseRace(p){const release=gate;fault='';release();gate=null;await status(p,'Сохранена прежняя редакция');eq(await p.locator('html').getAttribute('data-edition'),ids[0],'race retains old');eq(await p.locator('iframe').count(),1);}
async function gestureGuards(p,f,cd,width){const outcomes=[];const c=f.locator('#globe');await c.scrollIntoViewIfNeeded();await settle(f);
 // Same refresh entrypoint while active contact: synthetic click merely avoids releasing the real test pointer.
 let drag=await dragBegin(p,f,cd,width);await drag.move(drag.x+drag.box.width*.10,drag.y+drag.box.height*.08);await f.locator('#globe:not([data-render-pointers="0"])').waitFor();
 await p.locator('#refresh').evaluate(e=>e.click());await status(p,'Сохранена прежняя редакция');eq(await p.locator('html').getAttribute('data-edition'),ids[0],'active pointer retains old');eq(await p.locator('iframe').count(),1);await drag.end();await settle(f);outcomes.push('active drag');
 // In-flight package fetch: start and end real drag before releasing the candidate network.
 await raceGate(p);drag=await dragBegin(p,f,cd,width);await drag.move(drag.x-drag.box.width*.14,drag.y+drag.box.height*.13);await drag.move(drag.x-drag.box.width*.15,drag.y+drag.box.height*.12);await drag.end();await settle(f);const changed=await state(f);await releaseRace(p);const after=await state(f);eq(after.state.camera,changed.state.camera,'drag race preserves current camera');eq(after.utc,changed.utc);eq(after.canvasSame,true);outcomes.push('drag race');
 // Wheel event is an independent lease event. Two inverse wheel commands can restore the same zoom but must not authorize stale prepared data.
 await raceGate(p);await c.scrollIntoViewIfNeeded();const box=await c.boundingBox();await p.mouse.move(box.x+box.width*.50,box.y+box.height*.50);const oldZoom=await f.locator('#zoom').textContent();await p.mouse.wheel(0,-120);await sleep(150);const newZoom=await f.locator('#zoom').textContent();ok(oldZoom!==newZoom,'real wheel moves zoom');await p.mouse.wheel(0,120);await settle(f);const wheeled=await state(f);await releaseRace(p);const a=await state(f);eq(a.state.camera,wheeled.state.camera,'wheel race preserves camera');eq(a.utc,wheeled.utc);eq(a.canvasSame,true);outcomes.push('wheel inverse race');return outcomes;
}
async function run(mode,width,url,extra,repeat){
 root=path.join(work,mode==='adaptive'?'candidate':'baseline');let head=json(root,'active.json');ids=[head.previous,head.active];selected=0;later=false;fault='';gate=null;
 const old=rows(root,ids[0]),next=rows(root,ids[1]),start=Date.parse(old.m.generatedUtc),end=Date.parse(next.m.generatedUtc),n0=requests.length,b0=bytes,c0=checks;
 const browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});let p,external=0;
 try{
  const bc=await browser.newBrowserCDPSession();p=await browser.newPage({viewport:{width,height:width===1440?900:720},deviceScaleFactor:width===1440?1:2,isMobile:width!==1440,hasTouch:width!==1440,reducedMotion:'reduce'});const errors=[];
  p.on('pageerror',e=>errors.push(String(e)));await p.route('**/*',r=>new URL(r.request().url()).origin===new URL(url).origin?r.continue():(external++,r.abort()));
  await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc},start);
  const cd=await p.context().newCDPSession(p);await cd.send('Performance.enable');const t0=performance.now();await p.goto(url);await ready(p,ids[0]);const initMs=performance.now()-t0;let f=frame(p);await waitFrame(f,nearest(old.a,start));await f.locator('#globe[data-render-serial]').waitFor();await sleep(300);
  const init=await metrics(cd,bc),initialNetwork={requests:requests.length-n0,bytes:bytes-b0};ok(await f.locator('html').evaluate(e=>e.scrollWidth<=innerWidth+1),'width');
  const motion=await bench(p,f,cd,width,mode);
  if(repeat===2){eq(errors,[]);eq(external,0);return {mode,width,repeat,motion,checks:checks-c0,initMs,initialNetwork,init,end:await metrics(cd,bc)};}
  // Existing real map and UI controls, including lazy atlas and exact A/B.
  if(await f.locator('#rotate').getAttribute('aria-pressed')==='true')await click(f,'#rotate');
  await click(f,'[data-layer="environment"]');await select(f,'#environment-field','ice');await select(f,'#inspect-region',2);
  await f.locator('#globe').press('ArrowRight');for(let k=0;k<17;k++)await f.locator('#globe').press('+');await f.locator('#globe').press('Enter');await settle(f);await f.locator('#probe-clear').waitFor({state:'visible'});
  await click(f,'#origin');await waitFrame(f,old.m.coverage.startUtcMs);let journal=(await state(f)).journal.length;
  await f.locator('#comparison').evaluate(e=>e.open=true);await f.locator('#compare-water-details').evaluate(e=>e.open=true);await select(f,'#compare-region',0);
  await seek(f,snapshotByDay(old.a,old.m,2),old.m);await click(f,'#compare-a-capture');await seek(f,snapshotByDay(old.a,old.m,4),old.m);await click(f,'#compare-b-capture');await click(f,'#compare-swap');
  await f.locator('#interval').evaluate(e=>e.open=true);await select(f,'#interval-site',2);await f.locator('#depth-probe').evaluate(e=>{e.value='23';e.dispatchEvent(new Event('input',{bubbles:true}))});
  await click(f,'[data-window="7"]');await click(f,'[data-magnify="10"]');await select(f,'#archive-speed',4);await click(f,'[data-atlas-mode="overview"]');await f.locator('#regional-atlas').scrollIntoViewIfNeeded();await f.locator('#regional-atlas[data-state="ready"]').waitFor({timeout:20000});await click(f,'#atlas-plus');await sleep(450);
  await f.locator('html').evaluate(()=>{window.__sentinel='persist';window.__canvas=document.querySelector('#globe')});
  const pre=await state(f);eq(pre.journal.length,journal);ok(pre.state.compare.frames);eq(pre.state.speed,'4');eq(pre.rollup,'ready');
  await setClock(p,end);selected=1;let guards=[];
  if(mode==='adaptive')guards.push(...await gestureGuards(p,f,cd,width));
  if(extra&&mode==='adaptive'){
   for(const kind of ['offline','bad-pointer','bad-descriptor','chunk','rollup','shell'])guards.push(await failure(p,mode,kind));
   // Make one actual synchronous render call fail after it has begun painting. Catch must restore old source, cursor, status and visible values.
   await f.locator('#pressure').evaluate(el=>{const d=Object.getOwnPropertyDescriptor(Node.prototype,'textContent');Object.defineProperty(el,'textContent',{configurable:true,get(){return d.get.call(this)},set(){delete this.textContent;window.__q217Injected=true;throw Error('injected single paint failure')}})});
   guards.push(await failure(p,mode,'paint'));ok(await f.locator('html').evaluate(()=>window.__q217Injected===true),'paint injection exercised');
   // Corruption/missing old A/B: choose a recent fine record no longer represented in the new archive.
   const omitted=[...old.a.values()].find(x=>x.utcMs<start&&!next.a.has(x.utcMs));ok(omitted,'old unique frame');
   await seek(f,omitted,old.m);await click(f,'#compare-a-capture');await seek(f,snapshotByDay(old.a,old.m,4),old.m);await sleep(450);await state(f);await p.locator('#refresh').click();await status(p,'Сохранена прежняя редакция');eq(await p.locator('html').getAttribute('data-edition'),ids[0]);ok((await p.locator('#release-status').textContent()).includes('снимок')||(await p.locator('#release-status').textContent()).includes('кадр'),'omitted exact capture guard, not motion busy');guards.push('omitted A/B');
   await seek(f,snapshotByDay(old.a,old.m,4),old.m);await click(f,'#compare-a-capture');await seek(f,snapshotByDay(old.a,old.m,2),old.m);await click(f,'#compare-b-capture');await seek(f,snapshotByDay(old.a,old.m,4),old.m);
   // Deliberately pause candidate chunk, interact with old view, then complete network reads.
   await f.locator('#globe').scrollIntoViewIfNeeded();await settle(f);await state(f);
   fault='race';await p.locator('#refresh').click();for(let i=0;i<100&&!gate;i++)await sleep(50);ok(gate,'async candidate read began');await f.locator('#globe').press('+');await settle(f);const changed=await state(f);const release=gate;fault='';release();gate=null;await status(p,'Сохранена прежняя редакция');eq((await state(f)).state.camera.zoom,changed.state.camera.zoom);guards.push('interaction race');
  }
  await f.locator('#globe').scrollIntoViewIfNeeded();await settle(f);const beforePixels=await snap(f),before=await state(f),mem0=await metrics(cd,bc),r0=requests.length,bb0=bytes;
  const samples=[];let measuring=true,maxFrames=1;
  const measurement=(async()=>{while(measuring){try{samples.push(await metrics(cd,bc));maxFrames=Math.max(maxFrames,await p.locator('iframe').count())}catch{}await sleep(50)}})();
  const ts=performance.now();await p.locator('#refresh').click();try{await ready(p,ids[1])}catch(e){console.error(mode,width,await p.locator('#release-status').textContent());throw e}const swapMs=performance.now()-ts;await sleep(600);measuring=false;await measurement;
  f=frame(p);const after=await state(f),mem1=await metrics(cd,bc);eq(publicState(after),publicState(before),'UI and exact selected data');ok(Math.abs(after.state.scroll[1]-before.state.scroll[1])<=2,'scroll preserved');eq(await p.locator('iframe').count(),1);
  eq(after.marker,'persist');eq(after.canvasSame,true);eq(maxFrames,1);eq(await f.locator('html').getAttribute('data-q217-revision'),ids[1]);await settle(f);const afterPixels=await snap(f);eq(afterPixels,beforePixels,'same exact settled pixels across edition');
  const switchNetwork={requests:requests.length-r0,bytes:bytes-bb0};
  // Newly available future frame comes from new edition, not old cached state.
  const newTime=old.m.coverage.endUtcMs+3600000;await setClock(p,newTime);await click(f,'#live');await waitFrame(f,nearest(next.a,newTime));let live=await state(f);eq(live.utc,nearest(next.a,newTime));eq(live.rollup,'ready');ok(live.utc>old.m.coverage.endUtcMs);eq(await f.locator('#archive-time').getAttribute('datetime'),new Date(live.utc).toISOString());
  // Existing React-free renderer keeps identity; later old shell retirement checked separately.
  if(extra&&mode==='adaptive'&&fs.existsSync(path.join(work,'gen4'))){
   const lt=path.join(work,'gen4'),lh=json(lt,'active.json'),future=rows(lt,lh.active),t=Date.parse(future.m.generatedUtc);
   selected=0;await p.locator('#refresh').click();await status(p,'Сохранена прежняя редакция');eq(await p.locator('html').getAttribute('data-edition'),ids[1]);selected=1;guards.push('rollback pointer');
   // Skip two generations: original iframe's HTML path is gone; shared art and dynamic worker live.
   ok(!fs.existsSync(path.join(lt,'releases',ids[0])),'old shell retired');later=true;ids=[ids[1],lh.active];selected=1;
   await setClock(p,t);await sleep(500);await p.locator('#refresh').click();await ready(p,ids[1]);f=frame(p);eq(await f.locator('html').evaluate(()=>window.__canvas===document.querySelector('#globe')),true);eq(await f.locator('html').evaluate(()=>window.q217WorkerUrl.includes(document.documentElement.dataset.q217Revision)),true);
   await click(f,'#live');await waitFrame(f,nearest(future.a,t));eq((await state(f)).utc,nearest(future.a,t));guards.push('retired shell path');
   // Fine detail worker must be started for the first time from the CURRENT retained edition, not evicted original.
   await click(f,'[data-layer="world"]');for(let i=0;i<18;i++)await f.locator('#globe').press('+');
   await f.locator('#globe[data-detail-worker="worker"]').waitFor({timeout:30000});await f.locator('#globe').evaluate(e=>e.scrollIntoView());
   await p.waitForFunction(()=>Number(document.querySelector('iframe').contentDocument.querySelector('#globe').dataset.detailFineTiles)>0,null,{timeout:30000});
   ok(requests.some(r=>r.rel.includes('/detail-fine/')),'fine assets');guards.push('retired existing worker and shared assets');later=false;
  }
  const peak=samples.reduce((a,b)=>a.rssKb>=b.rssKb?a:b,mem0),peakBacking=samples.reduce((a,b)=>Math.max(a,b.heap.backingStorageSize||0),mem0.heap.backingStorageSize||0);
  eq(errors,[]);eq(external,0);
  return {mode,width,repeat,motion,beforePixels,afterPixels,checks:checks-c0,initMs,initialNetwork,swapMs,switchNetwork,maxFrames,init,mem0,mem1,peak,peakBacking,samples:samples.length,guards,unchangedCanvas:after.canvasSame,scrollDelta:after.state.scroll[1]-before.state.scroll[1],start,end};
 }finally{if(gate){gate();gate=null}await browser.close()}
}
(async()=>{await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+base;const existing=process.env.Q234_RESUME&&fs.existsSync(out)?JSON.parse(fs.readFileSync(out)):null,results=existing?.results??[],priorRequests=existing?.requests??0;if(existing){checks=existing.checks;denied=existing.denied;bytes=existing.bytes;}
 try{for(const width of [390,320,1440]){const order=width===320?['adaptive','baseline','baseline','adaptive']:['baseline','adaptive','adaptive','baseline'];for(let i=0;i<4;i++){const mode=order[i],repeat=i<2?1:2;if(results.some(x=>x.width===width&&x.mode===mode&&x.repeat===repeat))continue;console.log('run',mode,width,repeat);const r=await run(mode,width,url,repeat===1&&mode==='adaptive'&&width===1440,repeat);results.push(r);fs.writeFileSync(out,JSON.stringify({results,checks,denied,requests:priorRequests+requests.length,bytes},null,2)+'\n');console.log(mode,width,repeat,'done',r.checks)}}
 for(const width of [390,320,1440]){const group=results.filter(x=>x.width===width),a=group[0];for(const b of group.slice(1)){eq(a.motion.observed.map(x=>x.settled),b.motion.observed.map(x=>x.settled),'exact 3 zoom parity '+width);eq(a.motion.overlays,b.motion.overlays,'exact 4 layer parity '+width);}}
 eq(denied,0);fs.writeFileSync(out,JSON.stringify({results,checks,denied,requests:priorRequests+requests.length,bytes,complete:true},null,2)+'\n');}finally{server.close()}
})().catch(e=>{console.error(e);process.exitCode=1;server.close()});
