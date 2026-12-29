// Frozen VIII golden scenario on the current production UI; actual IX is verified separately.
// Real project page, workers, #cycles and archive sliders. Real web entry, no test model injected.
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),{chromium}=require('playwright');
const root=path.resolve(__dirname,'..'),types={'.html':'text/html','.js':'application/javascript','.css':'text/css','.json':'application/json','.jpg':'image/jpeg','.webp':'image/webp','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(!u.pathname.startsWith('/living-mars/'))return res.writeHead(404).end();
 const rel=u.pathname.slice('/living-mars/'.length)||'index.html',f=path.resolve(root,rel==='data/world.json'?'docs/research/frozen-v8/data/world.json':rel);if(!f.startsWith(root+path.sep)||!fs.existsSync(f)||!types[path.extname(f)])return res.writeHead(404).end();
 res.writeHead(200,{'Content-Type':types[path.extname(f)],'Cache-Control':'no-store'});fs.createReadStream(f).pipe(res);});
let browser;
(async()=>{await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+'/living-mars/';
 const spec=JSON.parse(fs.readFileSync(path.join(root,'docs/research/frozen-v8/data/world.json'))),v8=spec.chapters[0].engine==='climate-v8',epoch=Date.parse(spec.epoch),day=86400000,utc=epoch+44.5*day/30;
 browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE||undefined,headless:true,args:['--disable-dev-shm-usage']});
 let passed=0;
 for(const width of [1440,390,320]){
  const page=await browser.newPage({viewport:{width,height:900},reducedMotion:'reduce'}),errors=[];
  page.on('pageerror',e=>errors.push(String(e)));await page.addInitScript(ts=>{window.observerUtc=ts;Date.now=()=>window.observerUtc;},utc);
  const el=id=>page.locator('#'+id),txt=id=>el(id).innerText(),attr=(id,p)=>el(id).getAttribute(p);
  const ok=(x,m)=>{assert.ok(x,m);passed++;},eq=(x,y)=>{assert.equal(x,y);passed++;};const done=()=>page.waitForFunction(()=>document.querySelector('#cycles')?.dataset.state==='done');
  const settledInput=async d=>{const e=el('archive-day');await e.fill(String(d+1));await e.press('Enter');await e.press('Tab');};
  await page.goto(url+(width===320?'#cycles':''));await page.waitForSelector('html[data-ready=true]');
  if(width!==320){eq(await attr('cycles','open'),null);eq(await attr('cycles','data-runs'),null);if(width===390){await el('cycle-shortcut').click();ok(page.url().endsWith('#cycles'),'shortcut');}else await page.locator('#cycles>summary').click();}
  await done();
  ok((await txt('cycle-frame')).includes('День 45'),'selected frame');
  ok((await txt('cycle-frost')).includes('°C')&&(await txt('cycle-pressure')).includes('мбар'),'threshold from current live frame');
  eq(await el('cycle-bands').locator('dt').count(),2);eq(await el('cycle-bands').locator('.cycle-track').count(),2);eq(await attr('cycle-result','data-region'),'1');
  eq(await page.locator('[data-measure="ns"] td').first().innerText(),v8?'24,54 г':'22,81 г');eq(await page.locator('[data-measure="sn"] td').first().innerText(),'0 г');
  eq(await page.locator('[data-measure="all"] td').allTextContents().then(x=>x.join('|')),'24 кг|24 кг');
  ok((await txt('cycle-base')).includes('12:00 модели'),'fractional start before computing');
  if(process.env.CYCLE_QA_IMAGES){fs.mkdirSync(process.env.CYCLE_QA_IMAGES,{recursive:true});await el('cycles').screenshot({path:path.join(process.env.CYCLE_QA_IMAGES,'cycles-'+width+'.png')});}
  const geom=await page.evaluate(()=>({overflow:document.documentElement.scrollWidth-innerWidth,wide:[...document.querySelectorAll('#cycles select,#cycles button,#cycles table')].map(e=>[e.id,e.getBoundingClientRect().left,e.getBoundingClientRect().right])}));
  ok(geom.overflow<=1&&geom.wide.every(([_,l,r])=>l>=-1&&r<=width+1),'width '+width+' '+JSON.stringify(geom));
  await el('cycle-duration').selectOption('687');await done();eq(await attr('cycle-result','data-days'),'687');
  const runs=await attr('cycles','data-runs'),base=await attr('cycle-result','data-base-ms');
  await page.evaluate(()=>{window.observerUtc+=6000});await page.waitForFunction(b=>document.querySelector('#cycles').dataset.selectedMs!==b,base);
  eq(await attr('cycles','data-runs'),runs);eq(await attr('cycle-result','data-base-ms'),base); // unchanged long preview, refresh only frozen label
  await settledInput(0);await page.waitForFunction(()=>document.querySelector('#cycle-result').hidden&&document.querySelector('#cycle-frame').textContent.includes('Архив'));
  eq(await attr('cycles','data-runs'),runs);eq(await txt('cycle-pressure'),'6,059 мбар');eq(await txt('cycle-liquid'),'0 г');
  await el('cycle-run').click();await done();eq(await attr('cycle-result','data-base-ms'),String(epoch));eq(await attr('cycle-result','data-days'),'687');
  await el('cycle-duration').selectOption('1');await done();await el('cycle-region').selectOption('2');await done();
  eq(await attr('cycle-result','data-region'),'2');eq(await page.locator('[data-measure="all"] td').first().innerText(),'2 кг');
  await el('cycle-region').selectOption('0');await done();eq(await page.locator('[data-measure="all"] td').first().innerText(),'8 кг');
  // Change to new archive position, ensure short run uses the new frame even when selected while panel laid out below viewport.
  await settledInput(44);await page.waitForFunction(ts=>!document.querySelector('#cycle-result').hidden&&+document.querySelector('#cycle-result').dataset.baseMs===ts,epoch+44*day);
  await page.locator('#cycles>summary').click();await page.waitForFunction(()=>!document.querySelector('#cycles').open);
  const count=await attr('cycles','data-runs');await settledInput(3);await page.waitForTimeout(330);eq(await attr('cycles','data-runs'),count);
  eq(errors.length,0);await page.close();
 }
 console.log('Cycle panel: '+passed+' browser checks, 1440/390/320 px, live/archive/worker/hash');})().catch(err=>{console.error(err);process.exitCode=1;}).finally(async()=>{await browser?.close();server.close();});
