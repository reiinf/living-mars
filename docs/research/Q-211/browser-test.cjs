const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),zlib=require('node:zlib'),{chromium}=require('playwright');
const stage=path.resolve(process.argv[2]),out=process.argv[3],isFixed=process.argv[4]==='fixed',head=JSON.parse(fs.readFileSync(path.join(stage,'active.json'))),ids=[head.previous,head.active];
const read=p=>fs.readFileSync(path.join(stage,p)),json=p=>JSON.parse(read(p));
const manifests=ids.map(id=>json('releases/'+id+'/data/snapshots/manifest.json'));
const releases=ids.map(id=>json('releases/'+id+'/release.json'));
const rows=ids.map((id,i)=>{const a=new Map();for(const t of manifests[i].tiers)for(const d of t.chunks)for(const r of JSON.parse(zlib.gunzipSync(read('releases/'+id+'/data/snapshots/'+d.href))).records)a.set(r.utcMs,r);return a});
let selected=0,fault='',pause=null,req=[],denied=0,bytes=0;
const types={'.html':'text/html','.js':'text/javascript','.mjs':'text/javascript','.css':'text/css','.json':'application/json','.gz':'application/gzip','.jpg':'image/jpeg','.webp':'image/webp','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const server=http.createServer(async(r,res)=>{
 const rel=new URL(r.url,'http://127.0.0.1').pathname.slice(1)||'index.html';
 const send=(b,type='application/json')=>{bytes+=b.length;req.push({rel,bytes:b.length});res.writeHead(200,{'Content-Type':type,'Cache-Control':'no-store','Content-Length':b.length});res.end(b)};
 if(rel==='active.json'){if(fault==='offline'){req.push({rel,bytes:0});return res.writeHead(503).end()}return send(Buffer.from(JSON.stringify({schema:'living-mars-static-head-v1',active:ids[selected],previous:selected===1?ids[0]:null})))}
 if(rel.startsWith('releases/')){
 const [,id,...rest]=rel.split('/'),suffix=rest.join('/'),i=ids.indexOf(id);
 if(i<0||(!(suffix in releases[i].files)&&suffix!=='release.json')){denied++;return res.writeHead(404).end()}
 if(i===1&&fault==='chunk'&&suffix.startsWith('data/snapshots/chunks/'))return send(Buffer.from('bad'),'application/gzip');
 if(i===1&&fault==='delay'&&suffix==='index.html'){await new Promise(r=>pause=r)}
 }else if(!['index.html','switcher.mjs','policy.json','favicon.ico'].includes(rel)){denied++;return res.writeHead(404).end()}
 if(rel==='favicon.ico')return res.writeHead(204).end();
 const f=path.join(stage,rel);if(!fs.existsSync(f)||!fs.statSync(f).isFile()){denied++;return res.writeHead(404).end()}send(fs.readFileSync(f),types[path.extname(f)]||'application/octet-stream');
});
let browser,checks=0;
const eq=(a,b,m)=>{assert.deepEqual(a,b,m);checks++},ok=(a,m)=>{assert.ok(a,m);checks++};
const waitReady=async(p,id)=>p.waitForFunction(x=>document.documentElement.dataset.edition===x,id,{timeout:35000});
const status=async(p,part)=>{try{return await p.waitForFunction(x=>document.querySelector('#release-status').textContent.includes(x),part,{timeout:35000})}catch(e){console.error('Expected',part,'got',await p.locator('#release-status').textContent());throw e}};
const frame=p=>p.frameLocator('iframe:not(.candidate)'),start=Date.parse('2026-12-31T07:00:00Z'),next=Date.parse('2027-01-01T07:00:00Z');
const waitFrame=(f,ms)=>f.locator('html[data-static-utc="'+ms+'"]').waitFor({timeout:15000});
const click=(f,s)=>f.locator(s).click();
const select=(f,s,v)=>f.locator(s).selectOption(String(v));
const evalFrame=(f,fn,args)=>f.locator('html').evaluate(fn,args);
const refresh=p=>p.locator('#refresh').click();
const sleep=ms=>new Promise(r=>setTimeout(r,ms));
async function seek(f,u){let r=[...rows[0].values(),...rows[1].values()].find(x=>x.utcMs===u);await f.locator('#archive-range').evaluate((e,s)=>{e.value=s;e.dispatchEvent(new Event('input',{bubbles:true}))},Math.floor((r.modelMs-manifests[0].coverage.startModelMs)/1000));await waitFrame(f,u)}
async function snapshot(f){
 return evalFrame(f,()=>({
  layer:document.querySelector('[data-layer][aria-pressed=true]').dataset.layer,
  zoom:document.querySelector('#zoom').textContent,
  coords:document.querySelector('#coord').textContent,
  compareA:document.querySelector('#compare-a-time').dataset.ms,
  compareB:document.querySelector('#compare-b-time').dataset.ms,
  comparison:document.querySelector('#comparison').open,
  compareRegion:document.querySelector('#compare-region').value,
  comparisonRows:document.querySelector('#compare-table').textContent,
  region:document.querySelector('#inspect-region').value,
  field:document.querySelector('#environment-field').value,
  scroll:scrollY,interval:document.querySelector('#interval').open,
  intervalSite:document.querySelector('#interval-site').value,
  depth:document.querySelector('#depth-probe').value,
  speed:document.querySelector('#archive-speed').value,
  surface:[...document.querySelectorAll('[data-magnify][aria-pressed=true],[data-window][aria-pressed=true]')].map(e=>e.dataset.magnify||e.dataset.window),
  atlas:{mode:document.querySelector('#regional-atlas').dataset.mode,zoom:document.querySelector('#regional-atlas').dataset.zoom},
  journal:document.querySelectorAll('.journal-jump').length,mode:document.documentElement.dataset.staticMode,frame:document.documentElement.dataset.staticFrame
 }));
}
async function metrics(cdp,bc){
 const m=await cdp.send('Performance.getMetrics'),heap=await cdp.send('Runtime.getHeapUsage'),dom=await cdp.send('Memory.getDOMCounters');
 const p=await bc.send('SystemInfo.getProcessInfo');
 let rssKb=0,n=0;
 for(const x of p.processInfo){try{let t=fs.readFileSync('/proc/'+x.id+'/status','utf-8'),v=t.match(/^VmRSS:\s+(\d+) kB/m);if(v){rssKb+=Number(v[1]);n++}}catch{}}
 return {metrics:Object.fromEntries(m.metrics.filter(x=>['TaskDuration','ScriptDuration','JSHeapUsedSize','JSHeapTotalSize','Nodes','LayoutDuration','RecalcStyleDuration'].includes(x.name)).map(x=>[x.name,x.value])),heap,dom,processCount:p.processInfo.length,processCpuSeconds:p.processInfo.reduce((a,x)=>a+x.cpuTime,0),rssKb,n};
}
(async()=>{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+'/';
 browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});
 const bc=await browser.newBrowserCDPSession(); let runs=[];
 for(const width of [1440,390,320]){console.log('start width',width,isFixed);
   selected=0;fault='';const p=await browser.newPage({viewport:{width,height:width===1440?900:720},deviceScaleFactor:width===1440?1:2,isMobile:width!==1440,hasTouch:width!==1440,reducedMotion:'reduce'}),errors=[],beginReq=req.length,beginBytes=bytes;
   p.on('pageerror',e=>errors.push(String(e)));
   await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc;window.__long=[];try{new PerformanceObserver(list=>window.__long.push(...list.getEntries().map(e=>e.duration))).observe({type:'longtask',buffered:true})}catch{}},start);
   const cd=await p.context().newCDPSession(p);await cd.send('Performance.enable');
   const empty=await metrics(cd,bc),t0=performance.now();await p.goto(url);await waitReady(p,ids[0]);const initMs=performance.now()-t0;
   let f=frame(p);await waitFrame(f,start);await f.locator('#globe[data-render-serial]').waitFor();await sleep(600);
   const init=await metrics(cd,bc),initNetwork={requests:req.length-beginReq,bytes:bytes-beginBytes};ok(await evalFrame(f,()=>document.documentElement.scrollWidth<=innerWidth+1),'width');
   const n0=(await snapshot(f)).journal;
   // Actual globe keyboard, layer, zoom and compare/rollup controls.
   await click(f,'[data-layer="environment"]');await select(f,'#environment-field','ice');await select(f,'#inspect-region',2);
   await f.locator('#globe').press('ArrowRight');await f.locator('#globe').press('+');await f.locator('#globe').press('+');
   if(width!==1440){await f.locator('#globe').scrollIntoViewIfNeeded();const point=await f.locator('#globe').evaluate(e=>{const r=e.getBoundingClientRect();for(const [x,y] of [[.5,.5],[.4,.5],[.6,.5],[.5,.4],[.5,.6],[.4,.4],[.6,.6]]){if(document.elementFromPoint(r.left+r.width*x,r.top+r.height*y)===e)return {x:r.width*x,y:r.height*y};}throw Error('No visible globe tap point')});await f.locator('#globe').tap({position:point});if(await f.locator('#probe-clear').isVisible())await click(f,'#probe-clear');}
   await f.locator('#globe').press('Enter');await f.locator('#probe-clear').waitFor({state:'visible'});
   await sleep(350);const map=await metrics(cd,bc);
   const canvas=await f.locator('#globe').evaluate(e=>({...e.dataset}));
   // Pick two exact archive frames from different days common across releases.
   const epoch=manifests[0].coverage.startUtcMs, day4=[...rows[0].values()].find(x=>x.modelMs===manifests[0].coverage.startModelMs+4*86400000);
   const day2=[...rows[0].values()].find(x=>x.modelMs===manifests[0].coverage.startModelMs+2*86400000);
   await click(f,'#origin');await waitFrame(f,epoch);const genesisN=(await snapshot(f)).journal;if(isFixed)eq(genesisN,n0,'stable known journal');
   await f.locator('#comparison').evaluate(e=>e.open=true);await f.locator('#compare-water-details').evaluate(e=>e.open=true);
   await select(f,'#compare-region',0);
   await seek(f,day2.utcMs);await click(f,'#compare-a-capture');await seek(f,day4.utcMs);await click(f,'#compare-b-capture');await click(f,'#compare-swap');
   await f.locator('#interval').evaluate(e=>e.open=true);await select(f,'#interval-site',2);
   await f.locator('#depth-probe').evaluate(e=>{e.value='23';e.dispatchEvent(new Event('input',{bubbles:true}))});
   await click(f,'[data-window="7"]');await click(f,'[data-magnify="10"]');await select(f,'#archive-speed',4);
   await click(f,'[data-atlas-mode="overview"]');await f.locator('#regional-atlas').scrollIntoViewIfNeeded();
   await f.locator('#regional-atlas[data-state="ready"]').waitFor({timeout:20000});await click(f,'#atlas-plus');await sleep(350);
   let pre=await snapshot(f);const preCamera=isFixed?await evalFrame(f,()=>window.q211State.capture().camera):null;ok(pre.compareA&&pre.compareB,'A/B populated');eq(pre.speed,'4');eq(pre.atlas.zoom,'2');
   // Candidate loads under ordinary user data at time of refresh. Fail corruption first and preserve exact old state.
   await p.evaluate(t=>top.testUtc=t,next);selected=1;
   if(isFixed&&width===1440){
     // Old A/B record omitted from new recent tier; old remains when exact comparison cannot be restored.
     const omitted=[...rows[0].values()].find(x=>x.utcMs<start&&!rows[1].has(x.utcMs));ok(omitted,'old unique comparison record');
     await seek(f,omitted.utcMs);await click(f,'#compare-a-capture');await seek(f,day4.utcMs);await refresh(p);await p.waitForFunction(()=>!document.querySelector('#refresh').disabled);
     await status(p,'Сохранена прежняя редакция');ok((await p.locator('#release-status').textContent()).includes('Точный снимок A/B'),'A/B missing guard');
     eq(await p.locator('html').getAttribute('data-edition'),ids[0]);
     // Restore the original common A/B and local scroll before other fault tests.
     await click(f,'#compare-a-capture');await evalFrame(f,(_,scroll)=>scrollTo(0,scroll),pre.scroll);await sleep(350);pre=await snapshot(f);
   }
   for(const failure of ['offline','chunk']){
    fault=failure;await refresh(p);await p.waitForFunction(()=>!document.querySelector('#refresh').disabled);await status(p,'Сохранена прежняя редакция');console.log('failure done',failure,await p.locator('#release-status').textContent());eq(await p.locator('html').getAttribute('data-edition'),ids[0]);eq(await snapshot(f),pre);
   }
   fault='delay';await refresh(p);console.log('delay refresh',await p.locator('#release-status').textContent());await status(p,'Проверяем новую редакцию');await p.locator('iframe.candidate').waitFor({state:'attached'});
   const bothLoading=await metrics(cd,bc);let peak=bothLoading,done=false;const sampling=(async()=>{for(let k=0;k<50&&!done;k++){try{let m=await metrics(cd,bc);if(m.rssKb>peak.rssKb)peak=m}catch{}await sleep(120)}})();const swapStart=performance.now();while(!pause)await sleep(10);pause();pause=null;fault='';
   let swapState;if(isFixed){
    await waitReady(p,ids[1]);f=frame(p);await sleep(400);const post=await snapshot(f);swapState=post;
    for(const k of ['layer','zoom','compareA','compareB','comparison','compareRegion','comparisonRows','region','field','interval','intervalSite','depth','speed','surface','atlas','mode','frame'])eq(post[k],pre[k],k);
    ok(Math.abs(post.scroll-pre.scroll)<=2,'scroll retained '+pre.scroll+' -> '+post.scroll);eq(await p.locator('iframe').count(),1);eq(await evalFrame(f,()=>window.q211State.capture().camera),preCamera,'camera internal');await f.locator('#globe').scrollIntoViewIfNeeded();for(let i=0;i<30&&await f.locator('#coord').textContent()!==pre.coords;i++)await sleep(100);eq(await f.locator('#coord').textContent(),pre.coords,'camera painted center');
    // Verified keyboard open A and then B must still seek exact frame. No stale snapshot object.
    await click(f,'#compare-a-open');await waitFrame(f,day4.utcMs);await click(f,'#compare-b-open');await waitFrame(f,day2.utcMs);
   }else{await waitReady(p,ids[1]);f=frame(p);await sleep(400);}
   done=true;await sampling;const swapMs=performance.now()-swapStart;
   const post=swapState??await snapshot(f);
   const final=await metrics(cd,bc),performanceLong=await evalFrame(f,()=>({count:window.__long.length,max:Math.max(0,...window.__long),total:window.__long.reduce((a,b)=>a+b,0)}));
   const controlStatus=await evalFrame(f,()=>({unavailable:[...document.querySelectorAll('[data-static-unavailable]')].map(e=>e.id),total:document.querySelectorAll('button,input,select,summary,[tabindex="0"],a[href]').length,controls:[...document.querySelectorAll('button,input,select')].map(e=>({id:e.id||null,text:e.textContent.trim().slice(0,100),data:{...e.dataset},disabled:e.disabled,hidden:!e.getClientRects().length})),unavailableControls:[...document.querySelectorAll('[data-static-unavailable] button,[data-static-unavailable] select')].map(e=>e.id)}));
   eq(controlStatus.unavailable.sort(),['cycles','polar-lab']);
   eq(errors,[],'page errors');eq(denied,0,'unexpected network');
   runs.push({width,mobileEmulated:width!==1440,initMs,initNetwork,empty,init,map,bothLoading,peak,swapMs,final,performanceLong,canvas,pre,post,journal:{live:n0,genesis:genesisN},controlStatus,totalReq:req.length-beginReq,totalBytes:bytes-beginBytes});
   await p.close();
 }
 fs.writeFileSync(out,JSON.stringify({isFixed,checks,denied,bytes,requestCount:req.length,runs},null,2)+'\n');console.log('PASS',checks,out);
})().catch(e=>{console.error(e);process.exitCode=1}).finally(async()=>{await browser?.close();server.close()});
