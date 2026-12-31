const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),{chromium}=require('playwright');
const stage=path.resolve(process.argv[2]),out=process.argv[3],head=JSON.parse(fs.readFileSync(path.join(stage,'active.json')));
const types={'.html':'text/html','.js':'text/javascript','.mjs':'text/javascript','.css':'text/css','.json':'application/json','.gz':'application/gzip','.jpg':'image/jpeg','.webp':'image/webp','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
let bytes=0,requests=0;
const server=http.createServer((r,res)=>{const rel=new URL(r.url,'http://127.0.0.1').pathname.slice(1)||'index.html';if(rel==='active.json'){res.writeHead(200,{'Content-Type':'application/json','Cache-Control':'no-store'});return res.end(JSON.stringify({schema:head.schema,active:head.previous,previous:null}))}const f=path.join(stage,rel);if(!f.startsWith(stage+'/')||!fs.existsSync(f)||!fs.statSync(f).isFile())return res.writeHead(404).end();const b=fs.readFileSync(f);bytes+=b.length;requests++;res.writeHead(200,{'Content-Type':types[path.extname(f)]||'application/octet-stream','Cache-Control':'no-store'});res.end(b);});
let browser;
(async()=>{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+'/';
 browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});
 const runs=[];
 for(const width of [1440,390,320]){
  const p=await browser.newPage({viewport:{width,height:width===1440?900:720},deviceScaleFactor:width===1440?1:2,isMobile:width!==1440,hasTouch:width!==1440,reducedMotion:'reduce'}),cd=await p.context().newCDPSession(p);
  await cd.send('Performance.enable');await p.addInitScript(ts=>{Date.now=()=>ts},Date.parse('2026-12-31T07:00:00Z'));
  await p.goto(url);await p.waitForFunction(id=>document.documentElement.dataset.edition===id,head.previous);const f=p.frameLocator('iframe:not(.candidate)'),c=f.locator('#globe');
  await c.scrollIntoViewIfNeeded();await c.locator('xpath=.').waitFor();
  const run=[];
  for(const presses of [0,5,12]){
   const b0=bytes,r0=requests;
   for(let j=0;j<presses;j++)await c.press('+');
   await p.waitForTimeout(600);const settled=await c.evaluate(e=>({...e.dataset}));
   const m0=await cd.send('Performance.getMetrics'),t0=performance.now();
   await f.locator('#rotate').click();
   const spin=await c.evaluate(e=>new Promise(resolve=>{let ts=performance.now(),last=ts,serial=e.dataset.renderSerial,gaps=[],draws=[];function go(t){if(e.dataset.renderSerial!==serial){serial=e.dataset.renderSerial;draws.push(+e.dataset.renderMs)}gaps.push(t-last);last=t;if(t-ts>=2000){resolve({elapsed:t-ts,gaps,draws,final:{...e.dataset}})}else requestAnimationFrame(go)}requestAnimationFrame(go)}));
   await f.locator('#rotate').click();const m1=await cd.send('Performance.getMetrics'),heap=await cd.send('Runtime.getHeapUsage');
   const metric=(m,k)=>m.metrics.find(x=>x.name===k)?.value??null,stat=a=>({count:a.length,max:Math.max(0,...a),p50:[...a].sort((a,b)=>a-b)[Math.floor(a.length/2)]??null,p95:[...a].sort((a,b)=>a-b)[Math.max(0,Math.ceil(a.length*.95)-1)]??null});
   const zoom=await f.locator('#zoom').textContent();run.push({zoom,settled,spin:{elapsed:spin.elapsed,gaps:stat(spin.gaps),draws:stat(spin.draws),final:spin.final},wallMs:performance.now()-t0,taskCpuDelta:metric(m1,'TaskDuration')-metric(m0,'TaskDuration'),scriptCpuDelta:metric(m1,'ScriptDuration')-metric(m0,'ScriptDuration'),heap,additionalBytes:bytes-b0,additionalRequests:requests-r0});
  }
  runs.push({width,runs:run});await p.close();
 }
 fs.writeFileSync(out,JSON.stringify({runs},null,2)+'\n');console.log('PASS',out);
})().catch(e=>{console.error(e);process.exitCode=1}).finally(async()=>{await browser?.close();server.close()});
