const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),{chromium}=require('playwright');
const stage=path.resolve(process.argv[2]),out=process.argv[3],head=JSON.parse(fs.readFileSync(path.join(stage,'active.json'))),ids=[head.previous,head.active];
let selected=0;
const types={'.html':'text/html','.js':'text/javascript','.mjs':'text/javascript','.css':'text/css','.json':'application/json','.gz':'application/gzip','.jpg':'image/jpeg','.webp':'image/webp','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const server=http.createServer((r,res)=>{const rel=new URL(r.url,'http://127.0.0.1').pathname.slice(1)||'index.html';if(rel==='active.json'){res.writeHead(200,{'Content-Type':'application/json','Cache-Control':'no-store'});return res.end(JSON.stringify({schema:head.schema,active:ids[selected],previous:selected===1?ids[0]:null}))}const f=path.join(stage,rel);if(!f.startsWith(stage+'/')||!fs.existsSync(f)||!fs.statSync(f).isFile())return res.writeHead(404).end();res.writeHead(200,{'Content-Type':types[path.extname(f)]||'application/octet-stream','Cache-Control':'no-store'});res.end(fs.readFileSync(f));});
const oldNow=Date.parse('2026-12-31T07:00:00Z'),newNow=Date.parse('2027-01-01T07:00:00Z');
let browser,checks=0;
const eq=(a,b)=>{assert.deepEqual(a,b);checks++},ok=x=>{assert.ok(x);checks++};
(async()=>{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+'/';
 browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});
 const runs=[];
 for(const width of [1440,390,320]){console.log('width',width);
  selected=0;const p=await browser.newPage({viewport:{width,height:790},deviceScaleFactor:width===1440?1:2,isMobile:width!==1440,hasTouch:width!==1440,reducedMotion:'reduce'}),errors=[];
  p.on('pageerror',e=>errors.push(String(e)));
  await p.addInitScript(({ts,newId})=>{if(window===top)window.testUtc=ts;Date.now=()=>top.testUtc;if(window!==top){let actual;Object.defineProperty(window,'q211State',{configurable:true,get:()=>actual,set:x=>{actual=x;const restore=x.restore;x.restore=async saved=>{window.restoreStarted=true;await new Promise(r=>window.finishRestore=r);return restore(saved)}}})}},{ts:oldNow,newId:ids[1]});
  await p.goto(url);await p.waitForFunction(id=>document.documentElement.dataset.edition===id,ids[0]);const f=p.frameLocator('iframe:not(.candidate)');
  await f.locator('#origin').click();await f.locator('html[data-static-mode=archive]').waitFor();
  await p.evaluate(t=>top.testUtc=t,newNow);selected=1;
  const refresh=async()=>{await p.evaluate(()=>document.querySelector('#refresh').click());await p.waitForFunction(()=>!document.querySelector('#refresh').disabled,{},{timeout:35000});return p.locator('#release-status').textContent()};
  const same=async()=>{eq(await p.locator('html').getAttribute('data-edition'),ids[0]);eq(await p.locator('iframe').count(),1)};
  // Candidate guard only after full initial readiness, doesn't touch modal in old.
  await f.locator('#impact-plan-open').click();await f.locator('#impact-dialog[open]').waitFor();
  const modal=await refresh();console.log(modal);ok(modal.includes('Закройте'));await same();eq(await f.locator('#impact-dialog').evaluate(e=>e.open),true);
  await f.locator('#impact-dialog-close').click();
  await f.locator('#fullscreen').click();await f.locator('#fullscreen[aria-pressed=true]').waitFor({state:'attached'});
  const fullscreen=await refresh();console.log(fullscreen);ok(fullscreen.includes('Закройте'));await same();eq(await f.locator('#fullscreen').getAttribute('aria-pressed'),'true');
  await f.locator('#fullscreen-exit').click();await f.locator('#fullscreen[aria-pressed=false]').waitFor({state:'attached'});await p.waitForTimeout(500);
  // Restore starts and is explicitly paused by test instrumentation; change old view in this interval.
  await p.evaluate(()=>document.querySelector('#refresh').click());try{await p.waitForFunction(()=>document.querySelector('iframe.candidate')?.contentWindow.restoreStarted===true,{},{timeout:15000});}catch(e){console.error('race status',await p.locator('#release-status').textContent(),await p.locator('iframe').count());throw e}
  const zoom=await f.locator('#zoom').textContent();await f.locator('#plus').click();ok(await f.locator('#zoom').textContent()!==zoom);
  await p.evaluate(()=>document.querySelector('iframe.candidate').contentWindow.finishRestore());await p.waitForFunction(()=>!document.querySelector('#refresh').disabled);
  const race=await p.locator('#release-status').textContent();ok(race.includes('Вид изменился'));await same();eq(errors,[]);
  runs.push({width,modal,fullscreen,race,remainingZoom:await f.locator('#zoom').textContent()});await p.close();
 }
 fs.writeFileSync(out,JSON.stringify({status:'PASS',checks,runs},null,2)+'\n');console.log('PASS',checks,out);
})().catch(e=>{console.error(e);process.exitCode=1}).finally(async()=>{await browser?.close();server.close()});
