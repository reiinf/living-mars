/** Browser proof on sealed preview: actual network, no visitor solver,
 * exact current/day100 rows and elapsed-only controls, first globe before pointer. */
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),z=require('node:zlib'),crypto=require('node:crypto');
const [site,iso,expected,playwright,exe,rowsFile,mode='redirect']=process.argv.slice(2),{chromium}=require(playwright);
const rows=JSON.parse(z.gunzipSync(fs.readFileSync(rowsFile))),t=Date.parse(iso),epoch=rows[0].ms,DAY=86400000;
const sha=x=>crypto.createHash('sha256').update(JSON.stringify(x)).digest('hex');
const server=http.createServer((req,res)=>{try{const u=new URL(req.url,'http://127.0.0.1');assert(u.pathname.startsWith('/living-mars/'));let f=path.resolve(site,'.'+decodeURIComponent(u.pathname.slice('/living-mars'.length)));assert(f.startsWith(path.resolve(site)+path.sep)||f===path.resolve(site));if(fs.statSync(f).isDirectory())f=path.join(f,'index.html');const ext=path.extname(f),type={'.html':'text/html','.js':'text/javascript','.mjs':'text/javascript','.css':'text/css','.json':'application/json','.bin':'application/octet-stream','.png':'image/png','.webp':'image/webp','.svg':'image/svg+xml','.jpg':'image/jpeg'}[ext]||'application/octet-stream';res.writeHead(200,{'Content-Type':type,'Content-Length':fs.statSync(f).size,'Cache-Control':'no-store'});fs.createReadStream(f).pipe(res)}catch{res.writeHead(404);res.end('missing')}});
(async()=>{await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port;let browser;
try{
 browser=await chromium.launch({executablePath:exe,headless:true,args:['--no-sandbox','--disable-dev-shm-usage','--enable-unsafe-swiftshader']});
 const results=[];
 for(const width of [320,390,1360]){
  const context=await browser.newContext({viewport:{width,height:820},serviceWorkers:'block'}),page=await context.newPage(),errors=[],requests=[];let releasePointer;const held=new Promise(r=>releasePointer=r);page.on('pageerror',e=>errors.push(String(e)));page.on('response',x=>{if(x.status()>=400)errors.push(x.status()+' '+x.url())});
  await context.addInitScript(now=>Date.now=()=>now,t);
  await page.route('**/*',async route=>{const target=route.request().url();if(!target.startsWith(url+'/'))return route.abort();const p=target.slice(url.length);requests.push(p);if(p.endsWith('/active.json'))await held;return route.continue()});
  await page.goto(url+'/living-mars/',{waitUntil:'domcontentloaded'});
  await page.locator('#q318-reference').waitFor({state:'visible',timeout:15000});assert.equal(new URL(page.url()).pathname,mode==='direct'?'/living-mars/':'/living-mars/docs/research/Q-308/view/');
  await page.waitForFunction(()=>document.getElementById('q318-reference').naturalWidth>0);assert(await page.locator('#planet').evaluate(el=>el.hidden));assert(!requests.some(x=>x.includes('/pool/')||x.endsWith('/mars-viking.jpg')),'no data/map before held pointer');
  await page.waitForFunction(()=>document.documentElement.dataset.q317Bootstrap==='verified',null,{timeout:15000});
  assert.equal(await page.locator('#q317-last-stamp').isVisible(),true);assert.equal(await page.evaluate(()=>+document.documentElement.dataset.q317SnapshotUtc),t);
  const earlyRect=await page.locator('#scope').boundingBox();
  if(process.env.Q318_SCREENSHOT_DIR&&width===390)await page.screenshot({path:process.env.Q318_SCREENSHOT_DIR+'/held-390.png'});
  releasePointer();
  await page.waitForFunction(()=>document.documentElement.dataset.ready==='true'&&window.q308Initial?.().phase==='verified',{},{timeout:60000});
  async function snapshot(){
   const a=await page.evaluate(async()=>{const d=document.documentElement.dataset,ms=+d.staticFrame,utc=+d.staticUtc,x=await window.q266Resident.exactRow(ms,utc),fmt=(x,n)=>x.toLocaleString('ru-RU',{minimumFractionDigits:n,maximumFractionDigits:n}).replace('-','−'),s=x.s;return{modelMs:ms,utcMs:utc,row:x,values:['temperature','pressure','water','life','oxygen'].map(id=>document.getElementById(id).textContent),expected:[fmt(s.temp,2),fmt(s.pressure,3),fmt(100*s.wet,2),fmt(100*s.living,2),fmt(s.oxygenPct,4)],mode:d.staticMode,range:+document.getElementById('archive-range').max,rangeValue:+document.getElementById('archive-range').value,nextDisabled:document.getElementById('archive-next').disabled,initial:q308Initial(),iframe:document.querySelectorAll('iframe').length}});
   const ref=rows.find(x=>x.ms===a.modelMs&&x.utc===a.utcMs);assert(ref,'exact row available');assert.equal(sha(a.row),ref.sha256);assert.deepEqual(a.values,a.expected);assert.equal(a.iframe,0);assert(a.utcMs<=t);delete a.row;return {...a,rowSHA:ref.sha256};
  }
  await page.waitForFunction(()=>document.documentElement.dataset.q318Preview==='handed-off'&&document.documentElement.dataset.q317Bootstrap==='handed-off',null,{timeout:15000});
  if(process.env.Q318_SCREENSHOT_DIR&&width===390)await page.screenshot({path:process.env.Q318_SCREENSHOT_DIR+'/ready-390.png'});
  const readyRect=await page.locator('#scope').boundingBox();const slotStable=await page.locator('#q318-stable-slot').count()>0;const slotDelta=slotStable?Math.max(...['x','y','width','height'].map(k=>Math.abs(earlyRect[k]-readyRect[k]))):null;if(slotStable)assert(slotDelta<=2,'scope moved at handoff: '+slotDelta);
  const current=await snapshot();assert.equal(current.initial.release,expected);assert.equal(current.utcMs,t);assert.equal(current.range,Math.floor((current.modelMs-epoch)/1000));assert.equal(current.rangeValue,current.range);assert(current.nextDisabled);
  await page.waitForFunction(()=>window.q266Resident.stats().historyReady,null,{timeout:60000});
  const future=rows.find(r=>r.utc>t);assert(future);assert(await page.evaluate(async r=>{try{await q266Resident.exactRow(r.ms,r.utc);return false}catch{return true}},future));
  const n=requests.length;await page.locator('#archive-day').fill('100');await page.locator('#archive-day').press('Enter');await page.waitForFunction(ms=>+document.documentElement.dataset.staticFrame===ms,epoch+99*DAY);
  const old=await snapshot();assert.equal(old.modelMs,epoch+99*DAY);assert(!requests.slice(n).some(x=>x.includes('/pool/group-')),'archive already resident');
  let comparison=null;if(width===1360){await page.locator('#comparison > summary').click();await page.locator('#compare-a-capture').click();await page.locator('#archive-day').fill('120');await page.locator('#archive-day').press('Enter');await page.waitForFunction(ms=>+document.documentElement.dataset.staticFrame===ms,epoch+119*DAY);const b=await snapshot();await page.locator('#compare-b-capture').click();const frames=await page.evaluate(()=>q211State.capture().compare.frames);assert.equal(frames.a.ms,old.modelMs);assert.equal(frames.b.ms,b.modelMs);const values=await page.evaluate(async({a,b})=>({a:(await q266Resident.exactRow(a.ms,a.utc)).s,b:(await q266Resident.exactRow(b.ms,b.utc)).s}),{a:{ms:old.modelMs,utc:old.utcMs},b:{ms:b.modelMs,utc:b.utcMs}});assert.deepEqual(frames.a.s,values.a);assert.deepEqual(frames.b.s,values.b);comparison={a:old.rowSHA,b:b.rowSHA,exact:true};await page.locator('#compare-a-open').click();await page.waitForFunction(ms=>+document.documentElement.dataset.staticFrame===ms,old.modelMs)}
  await page.locator('#archive-now').click();await page.waitForFunction(ms=>+document.documentElement.dataset.staticFrame===ms,current.modelMs);const back=await snapshot();assert.equal(back.rowSHA,current.rowSHA);
  if(slotStable)assert(!requests.some(x=>x.includes('/Q-308/view/style.css')),'duplicate CSS request');
  assert(!requests.some(x=>/(?:^|\/)src\/(?:world|checkpoint-cache|water-replay|geochemistry|hydrology-coupled|long-cycle-[^)\/]+)\.js(?:\?|$)/.test(x)),'visitor solver module network');assert.equal(errors.length,0,errors.join('\n'));
  if(mode==='direct'&&width===1360){await page.locator('#compare-shortcut').click();await page.waitForFunction(()=>location.hash==='#comparison');assert.equal(new URL(page.url()).pathname,'/living-mars/');assert.equal(await page.evaluate(()=>document.baseURI.endsWith('/living-mars/docs/research/Q-308/view/')),true);}
  const legacy=await page.request.get(url+'/living-mars/legacy-index.html');assert.equal(legacy.status(),200);assert((await legacy.body()).equals(fs.readFileSync(path.join(site,'legacy-index.html'))));
  results.push({width,current,day100:old,returnCurrent:back.rowSHA,requests:requests.length,comparison,slotStable,slotDelta,earlyRect,readyRect,directRoot:mode==='direct',firstReferenceBeforePointer:true,verifiedInlineCurrentBeforePointer:true,exactHandoff:true,futureRejected:true,archiveNoExtraGroup:true,legacyExact:true,errors});await context.close()
 }
 console.log(JSON.stringify({status:'PASS',current:results[0].current,cases:results}));
}finally{await browser?.close();server.close()}})().catch(e=>{console.error(e);process.exitCode=1});
