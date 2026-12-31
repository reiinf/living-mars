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
async function runLayers(mode,width,url){
 root=path.join(work,mode);const h=json(root,'active.json');ids=[h.previous,h.active];selected=0;const old=rows(root,ids[0]),start=Date.parse(old.m.generatedUtc),c0=checks,n0=requests.length;
 const browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});
 try{const p=await browser.newPage({viewport:{width,height:width===1440?900:720},deviceScaleFactor:width===1440?1:2,isMobile:width!==1440,hasTouch:width!==1440,reducedMotion:'reduce'}),errors=[],external=[];p.on('pageerror',e=>errors.push(String(e)));await p.route('**/*',r=>new URL(r.request().url()).origin===new URL(url).origin?r.continue():(external.push(r.request().url()),r.abort()));await p.addInitScript(ts=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc},start);
 await p.goto(url);await ready(p,ids[0]);const f=frame(p);await waitFrame(f,nearest(old.a,start));await click(f,'#origin');await waitFrame(f,old.m.coverage.startUtcMs);await seek(f,day(old.a,old.m,2),old.m);await sleep(450);
 let zoom=1;for(let i=0;i<17;i++)zoom*=1.13;
 const views=[];for(const layer of ['world','elevation','thermal','environment']){await click(f,'button[data-layer="'+layer+'"]');if(layer==='elevation')await f.locator('#height-status').filter({hasText:'СЕТКА'}).waitFor({timeout:15000});await camera(f,{yaw:.10,tilt:.20,zoom});views.push({layer,...await snapshot(f)});}
 eq(errors,[]);eq(external,[]);return{mode,width,views,checks:checks-c0,requests:requests.length-n0};
 }finally{await browser.close()}
}
(async()=>{await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+base;const results=[];
 try{for(const width of [390,320,1440]){const a=await runLayers('oracle',width,url),b=await runLayers('fix-plain',width,url);eq(a.views,b.views,'all four exact settled layer pixels '+width);results.push(a,b);console.log(width,'four exact layers');}eq(denied,0);fs.writeFileSync(out,JSON.stringify({results,checks,denied,requests:requests.length,bytes,complete:true},null,2)+'\n');}finally{server.close()}
})().catch(e=>{console.error(e);process.exitCode=1;server.close()});
