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
async function profile(p,f,cd,bc,width,scenario,old,next,camStart,camEnd,tag){
 const n0=requests.length,b0=bytes,initial=await evalF(f,()=>window.q223Resources.snapshot());
 await evalF(f,()=>{performance.clearMeasures();performance.clearMarks();window.q240Tracing=true;window.q240Frames=[];window.q240Input=[];window.q240Long=[];window.q240Run=true;
  const c=document.getElementById('globe');for(const type of ['pointerdown','pointermove','pointerup','pointercancel'])c.addEventListener(type,e=>{if(window.q240Run&&window.q240Input.length<256)window.q240Input.push({type,t:performance.now(),eventTime:e.timeStamp,x:e.clientX,y:e.clientY})});
  if(PerformanceObserver.supportedEntryTypes.includes('longtask')){window.q240Observer=new PerformanceObserver(ls=>{for(const e of ls.getEntries())if(window.q240Long.length<256)window.q240Long.push({start:e.startTime,duration:e.duration})});window.q240Observer.observe({type:'longtask'});}
  const pump=t=>{if(!window.q240Run)return;const d=c.dataset;if(window.q240Frames.length<2048)window.q240Frames.push({t,now:performance.now(),serial:Number(d.renderSerial),quality:d.renderMode,status:d.detailStatus,coverage:Number(d.detailFineCoverage),fineWeight:Number(d.detailFineWeight||0),width:c.width,height:c.height,ms:Number(d.renderMs),geo:Number(d.geometryMs),raster:Number(d.rasterMs),ui:Number(d.uiMs),blit:Number(d.blitMs),renderer:d.previewRenderer||'main',workerId:Number(d.previewWorkerId||0),workerLatency:Number(d.previewWorkerLatency||0),solarInstant:Number(d.solarInstant),staticFrame:Number(document.documentElement.dataset.staticFrame),previewLimit:Number(d.previewLimit||0),previewOriginal:Number(d.previewOriginalLimit||0),badge:[...c.parentElement.children].some(n=>n.textContent==='Быстрый просмотр · чёткая карта после остановки'&&!n.hidden)});requestAnimationFrame(pump)};requestAnimationFrame(pump);});
 await beginTrace(bc);let trace=null,refreshStarted=false;
 try{
  if(scenario==='package'){
   await setClock(p,Date.parse(next.m.generatedUtc));selected=1;hold=true;await p.locator('#refresh').evaluate(e=>e.click());
   for(let i=0;i<120&&!gate;i++)await sleep(20);ok(gate,'candidate chunk actual gated before contact');refreshStarted=true;
  }
  await evalF(f,()=>{performance.mark('q240:pan-start');window.q240PanStart=performance.now()});
  const drag=await dragBegin(p,f,cd,width),t0=performance.now(),moves=[];
  for(let i=1;i<=42;i++){
   await sleep(Math.max(0,t0+i*55-performance.now()));
   // Same monotonic cross-seam motion, all widths; no artificial heavy JS.
   await drag.move(drag.x+drag.box.width*.44*i/42,drag.y+drag.box.height*.07*Math.sin(Math.PI*i/42));moves.push(performance.now()-t0);
   if(scenario==='package'&&i===8){await evalF(f,()=>performance.mark('q240:release-package'));hold=false;const g=gate;gate=null;g();}
   if(scenario==='package'&&i===18){const rec=day(old.a,old.m,2);await f.locator('#archive-range').evaluate((e,s)=>{performance.mark('q240:chart-input');e.value=s;e.dispatchEvent(new Event('input',{bubbles:true}));},Math.floor((rec.modelMs-old.m.coverage.startModelMs)/1000));}
  }
  await drag.end();await evalF(f,()=>{performance.mark('q240:pan-end');window.q240PanEnd=performance.now()});
  await settle(f);await evalF(f,()=>{performance.mark('q240:detail-restored');window.q240Restored=performance.now()});await sleep(100);
  if(scenario==='package'){await p.waitForFunction(()=>!document.querySelector('#refresh').disabled&&document.querySelector('#release-status').textContent.includes('Сохранена прежняя редакция'),null,{timeout:35000});eq(await p.locator('html').getAttribute('data-edition'),ids[0],'active pan/chart lease rejected old remains');await waitFrame(f,day(old.a,old.m,2).utcMs);}
  const observations=await evalF(f,()=>{window.q240Tracing=false;window.q240Run=false;window.q240Observer?.disconnect();return{start:window.q240PanStart,end:window.q240PanEnd,restored:window.q240Restored,frames:window.q240Frames,input:window.q240Input,longtasks:window.q240Long,measures:performance.getEntriesByType('measure').filter(x=>x.name.startsWith('q240:')||x.name.startsWith('q246:')||x.name.startsWith('q252:')||x.name.startsWith('q258:')).map(x=>({name:x.name,start:x.startTime,duration:x.duration})),marks:performance.getEntriesByType('mark').filter(x=>x.name.startsWith('q240:')).map(x=>({name:x.name,start:x.startTime}))};});
  trace=await endTrace(bc);const tracePath=path.join(work,'trace-'+tag+'.json.gz');fs.writeFileSync(tracePath,zlib.gzipSync(Buffer.from(JSON.stringify(trace))));
  const after=await evalF(f,()=>window.q223Resources.snapshot()),network=requests.slice(n0).map(x=>({rel:x.rel,bytes:x.bytes,at:x.at})),natural=await snapshot(f),naturalCamera=await evalF(f,()=>window.q211State.capture().camera);
  // Deterministic exact camera after the measured natural endpoint; all scenes
  // finish on the same stored day and compare the entire settled RGBA.
  await seek(f,day(old.a,old.m,2),old.m);await camera(f,camEnd);const exact=await snapshot(f);eq(exact.utc,day(old.a,old.m,2).utcMs);eq(exact.mode,'settled');eq(exact.coverage,1);
  let swap=null;if(scenario==='package'){await p.locator('#refresh').click();await ready(p,ids[1]);await settle(f);const afterSwap=await snapshot(f);eq(afterSwap,exact,'exact settled hot retry');eq(await p.locator('iframe').count(),1);swap={afterSwap,status:await p.locator('#release-status').textContent()};}
  return {scenario,width,tag,observations,moves,initial,after,network,bytes:bytes-b0,natural,naturalCamera,exact,swap,tracePath:tracePath.split('/').at(-1)};
 }finally{if(gate){const g=gate;gate=null;hold=false;g();}if(!trace)try{await endTrace(bc)}catch{}}
}
async function run(mode,width,scenario,rep,url){
 root=path.join(work,mode);const h=json(root,'active.json');ids=[h.previous,h.active];selected=0;hold=false;gate=null;const old=rows(root,ids[0]),next=rows(root,ids[1]),start=Date.parse(old.m.generatedUtc),c0=checks,n0=requests.length,tag=[mode,width,scenario,rep].join('-');
 const browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});let p;
 try{const bc=await browser.newBrowserCDPSession();p=await browser.newPage({viewport:{width,height:width===1440?900:720},deviceScaleFactor:width===1440?1:2,isMobile:width!==1440,hasTouch:width!==1440,reducedMotion:'reduce'});const errors=[],external=[];p.on('pageerror',e=>errors.push(String(e)));await p.route('**/*',r=>new URL(r.request().url()).origin===new URL(url).origin?r.continue():(external.push(r.request().url()),r.abort()));await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc},start);const cd=await p.context().newCDPSession(p);
 await p.goto(url);await ready(p,ids[0]);const f=frame(p);await waitFrame(f,nearest(old.a,start));await click(f,'#origin');await waitFrame(f,old.m.coverage.startUtcMs);
 if(scenario!=='package')await seek(f,day(old.a,old.m,2),old.m);await sleep(450);
 let zoom=1;const tier=process.env.Q258_TIER_TEST==='1';for(let i=0;i<(tier?12:17);i++)zoom*=1.13;
 const camStart=tier?{yaw:.60,tilt:25*Math.PI/180,zoom}:{yaw:.25,tilt:.20,zoom},camEnd=tier?{yaw:.25,tilt:25*Math.PI/180,zoom}:{yaw:.10,tilt:.20,zoom};
 if(scenario==='oracle'){await camera(f,camEnd);const exact=await snapshot(f);eq(errors,[]);eq(external,[]);return{mode,width,scenario,rep,exact,checks:checks-c0,requests:requests.length-n0};}
 if(scenario!=='cold'){await camera(f,camEnd);await camera(f,{yaw:.17,tilt:.20,zoom});}
 await camera(f,camStart);
 const r=await profile(p,f,cd,bc,width,scenario,old,next,camStart,camEnd,tag);eq(errors,[]);eq(external,[]);return{mode,rep,...r,checks:checks-c0,requests:requests.length-n0};
 }finally{if(gate){hold=false;gate();gate=null;}await browser.close()}
}
(async()=>{await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+base;const prev=process.env.Q240_RESUME&&fs.existsSync(out)?JSON.parse(fs.readFileSync(out)):null,results=prev?.results??[],priorRequests=prev?.requests??0;if(prev){checks=prev.checks;denied=prev.denied;bytes=prev.bytes}
 try{const pilot=process.env.Q240_PILOT;const modes=(process.env.Q240_MODES||'control').split(',');for(const width of (pilot?[Number(process.env.Q258_PILOT_WIDTH||390)]:process.env.Q258_WIDTHS?process.env.Q258_WIDTHS.split(',').map(Number):[390,320,1440]))for(let rep=1;rep<=(pilot?1:3);rep++)for(const scenario of (pilot||process.env.Q258_TIER_TEST==='1'?['cold']:rep===1?['steady','package','cold']:rep===2?['cold','steady','package']:['package','cold','steady']))for(const mode of (rep===2?[...modes].reverse():modes)){
 if(results.some(x=>x.mode===mode&&x.width===width&&x.scenario===scenario&&x.rep===rep))continue;console.log('run',mode,width,scenario,rep);const r=await run(mode,width,scenario,rep,url);results.push(r);fs.writeFileSync(out,JSON.stringify({results,checks,denied,requests:priorRequests+requests.length,bytes},null,2)+'\n');console.log('done',r.tag,r.observations.restored-r.observations.end,'tileHTTP',r.network.filter(x=>tileRE.test(x.rel)).length);
 }
 if(!pilot&&fs.existsSync(path.join(work,'oracle'))){for(const width of (process.env.Q258_TIER_TEST==='1'?[1440]:[390,320,1440])){if(results.some(x=>x.width===width&&x.scenario==='oracle'))continue;const r=await run('oracle',width,'oracle',1,url);results.push(r);}}
 for(const width of [390,320,1440]){const r=results.filter(x=>x.width===width);if(r.length)for(const x of r.slice(1))eq(x.exact,r[0].exact,'all exact settled pixels same '+width);}
 eq(denied,0);fs.writeFileSync(out,JSON.stringify({results,checks,denied,requests:priorRequests+requests.length,bytes,complete:true},null,2)+'\n');
 }finally{server.close()}
})().catch(e=>{console.error(e);process.exitCode=1;server.close()});
