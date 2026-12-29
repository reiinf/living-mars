// IX end-to-end, actual production world config. Never substitutes model bytes.
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),{chromium}=require('playwright');
const root=path.resolve(__dirname,'..'),types={'.html':'text/html','.js':'application/javascript','.css':'text/css','.json':'application/json','.jpg':'image/jpeg','.webp':'image/webp','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(!u.pathname.startsWith('/living-mars/'))return res.writeHead(404).end();
 const f=path.resolve(root,u.pathname.slice('/living-mars/'.length)||'index.html');if(!f.startsWith(root+path.sep)||!fs.existsSync(f)||!types[path.extname(f)])return res.writeHead(404).end();
 res.writeHead(200,{'Content-Type':types[path.extname(f)],'Cache-Control':'no-store'});fs.createReadStream(f).pipe(res);});
let browser;
(async()=>{
 const {createWorld,DAY}=await import('../src/world.js'),{createObservationClock}=await import('../src/observation-clock.js'),{massLabel}=await import('../src/ground-section.js');
 const read=f=>JSON.parse(fs.readFileSync(path.join(root,f))),spec=read('data/world.json'),w=createWorld(spec),epoch=w.epoch,clock=createObservationClock(epoch,read('data/observation-clock.json'));
 assert.equal(spec.historyRevision,'coupled-water-genesis-v1');
 await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+'/living-mars/';
 browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE||undefined,headless:true,args:['--disable-dev-shm-usage']});
 let passed=0;
 for(const width of [1440,390]){
  const page=await browser.newPage({viewport:{width,height:900},reducedMotion:'reduce'}),errors=[];
  page.on('pageerror',e=>errors.push(String(e)));await page.route('**/*',r=>r.request().url().startsWith(url)?r.continue():r.abort());
  const now=clock.firstUtc(epoch+98.762171875*DAY);
  await page.addInitScript(ts=>{Date.now=()=>ts},now);await page.goto(url);await page.waitForSelector('html[data-ready=true],html[data-ready=limited]',{timeout:60000});
  page.setDefaultTimeout(15000);const t=id=>page.locator('#'+id).textContent(),loc=id=>page.locator('#'+id),seek=async age=>{
   await loc('archive-range').evaluate((e,v)=>{e.value=String(v);e.dispatchEvent(new Event('input',{bubbles:true}))},age*86400);
   await page.waitForFunction(v=>Number(document.querySelector('#archive-time').dataset.modelMs)===v,epoch+age*DAY);
  },check=(a,b)=>{assert.equal(a,b);passed++};
  assert.match(await t('history-revision'),/IX.*фазовые переходы/);assert.match(await t('rule-tag'),/IX/);
  const a=98.75;await seek(a);await page.locator('#hydro-sites [data-region="1"]').click();
  const c=w.sample(epoch+a*DAY).hydrology.sites[1];assert(c.liquid>16&&c.liquid<17);
  check(await t('depth-inside'),massLabel(c.diagnostics.poreRetainedKgM2));check(await t('depth-outside'),massLabel(c.diagnostics.exposedLiquidKgM2));check(await t('depth-ice'),massLabel(c.ice));
  assert.match(await t('depth-inventory'),/24 кг H₂O/);
  await loc('cause-region').selectOption('1');assert.match(await t('regional-condition'),/Тепло и фазы рассчитаны до этого момента при постоянной границе суток/);
  await loc('comparison').locator('summary').first().click();await loc('compare-a-capture').click();await seek(0);check(await t('depth-inside'),'0 г');check(await t('depth-ice'),'24 кг');await loc('compare-b-capture').click();
  const table=await t('compare-water-details');assert.match(table,/Жидкая/);await loc('compare-swap').click();assert.match(await t('compare-water-details'),/Жидкая/);
  await seek(a);check(await t('depth-outside'),massLabel(c.diagnostics.exposedLiquidKgM2));await loc('archive-now').click();
  await page.waitForFunction(()=>Number(document.querySelector('#archive-time').dataset.modelMs)>Date.parse('2026-12-25T17:18:24.945Z')+98.75*86400000);
  assert.deepEqual(errors,[]);await page.close();
 }
 console.log(JSON.stringify({version:spec.historyRevision,verifiedTextComparisons:passed,viewports:[1440,390],journey:'now → partial age 98.75 → compare → genesis → B/A → back → now'}));
})().catch(e=>{console.error(e);process.exitCode=1;}).finally(async()=>{if(browser)await browser.close();server.close();});
