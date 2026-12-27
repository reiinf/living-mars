// End-to-end through the actual archive slider, day input, A/B and Now button.
// The only substituted input is the observer's real UTC. Local assets only.
const assert=require('node:assert/strict'),http=require('node:http'),path=require('node:path'),fs=require('node:fs');
const {chromium}=require('playwright');
const root=path.resolve(__dirname,'..'),types={'.html':'text/html','.js':'application/javascript','.css':'text/css','.json':'application/json','.jpg':'image/jpeg','.webp':'image/webp','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const server=http.createServer((req,res)=>{
 const pathname=new URL(req.url,'http://127.0.0.1').pathname;
 if(!pathname.startsWith('/living-mars/'))return res.writeHead(404).end();
 const name=pathname.slice('/living-mars/'.length)||'index.html',file=path.resolve(root,name);
 if(req.method!=='GET'||!file.startsWith(root+path.sep)||!(/^(?:(?:src|assets|data)\/|(?:index\.html|style\.css)$)/).test(name)||!types[path.extname(name)]||!fs.existsSync(file))return res.writeHead(404).end();
 res.writeHead(200,{'Content-Type':types[path.extname(name)],'Cache-Control':'no-store'});fs.createReadStream(file).pipe(res);
});

async function run(){
 const [{DAY,createWorld},{createObservationClock}]=await Promise.all([import('../src/world.js'),import('../src/observation-clock.js')]);
 const old=JSON.parse(fs.readFileSync(path.join(__dirname,'pre-energy-world.json'))),spec={...old,chapters:[...old.chapters,{...old.chapters.at(-1),id:'selective-escape',engine:'climate-v6',fromDay:42}]},w=createWorld(spec),epoch=w.epoch;
 const B=spec.chapters.find(c=>c.engine==='climate-v6')?.fromDay;if(!B)throw Error('Use an unpublished test copy with a future VI chapter first');
 const clock=createObservationClock(epoch,JSON.parse(fs.readFileSync(path.join(root,'data/observation-clock.json'))));
 await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+'/living-mars/';
 const browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE||undefined,headless:true,args:['--disable-dev-shm-usage']});
 let passed=0;
 try{for(const width of [1440,390,320]){
  const page=await browser.newPage({viewport:{width,height:900},reducedMotion:'reduce'}),errors=[];
  page.on('pageerror',err=>errors.push(String(err)));
  page.on('requestfailed',r=>!['net::ERR_ABORTED'].includes(r.failure()?.errorText)&&errors.push(r.url()+' '+r.failure()?.errorText));
  const utc=clock.firstUtc(epoch+B*DAY);
  await page.addInitScript(ts=>{window.observerUtc=ts;Date.now=()=>window.observerUtc;},utc-1);
  await page.route('**/data/world.json*',r=>r.fulfill({status:200,contentType:'application/json',body:JSON.stringify(spec)}));
  await page.goto(url);await page.waitForSelector('html[data-ready=true]');
  async function live(t){
   await page.evaluate(ts=>{window.observerUtc=ts;document.querySelector('#origin').click();document.querySelector('#archive-now').click();},t);
   await page.waitForFunction(t=>Number(document.getElementById('archive-time').dataset.modelMs)===t,clock.modelAtUtc(t));
  }
  async function day(d){const el=page.locator('#archive-day');await el.fill(String(d+1));await el.press('Enter');await el.press('Tab');}
  const text=id=>page.locator('#'+id).textContent();
  const dayTag=()=>text('rule-tag'),methodKey='li[data-journal-key="method-selective-escape"]';
  assert.match(await dayTag(),/Модель V ·/);assert.equal(await page.locator(methodKey).count(),0);
  assert.match(await text('oxygen-escape-label'),/Уход O₂/);passed++;
  await live(utc);assert.match(await dayTag(),/Модель VI/);assert.equal(await page.locator(methodKey).count(),1);
  assert.match(await text('rate-pressure-escape'),/−.+×10/);assert.match(await text('rate-oxygen-escape'),/[+−].+×10/);
  assert.match(await text('oxygen-escape-label'),/других газов/);assert.match(await text('pressure-escape-label'),/учтённые/);
  assert.match(await text('air-flow-note'),/кг\/с/);assert.match(await text('air-flow-table'),/не рассчитан/);
  assert.equal(await page.locator('#energy-budget').getAttribute('data-basis'),'co2-partial-pressure');passed++;
  await page.locator('#interval > summary').click();assert.doesNotMatch(await text('interval-air-bal'),/части одного интервала/);
  await live(clock.firstUtc(epoch+(B+1)*DAY));assert.match(await text('interval-air-bal'),/части одного интервала/);
  assert.match(await text('interval-air-bal'),/прямой уход O₂ не рассчитан/);passed++;
  await page.locator('#compare-shortcut').click();await day(B-1);await page.locator('#compare-a-capture').click();
  assert.match(await dayTag(),/Модель V ·/);assert.match(await text('oxygen-escape-label'),/Уход O₂/);
  await page.locator('#archive-now').click();await page.locator('#compare-b-capture').click();
  assert.match(await text('compare-air-method'),/давления сопоставимы/);
  assert.equal(await page.locator('#compare-gases tr[data-status=comparable]').count(),4);passed++;
  await page.locator('#compare-a-open').click();assert.match(await dayTag(),/Модель V ·/);await page.locator('#compare-b-open').click();assert.match(await dayTag(),/Модель VI/);passed++;
  await live(clock.firstUtc(epoch+(B+31)*DAY));assert.match(await text('interval-air-bal'),/только по учтённым/);assert.doesNotMatch(await text('interval-air-bal'),/по прежнему правилу/);
  assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1),false);assert.deepEqual(errors,[]);passed++;
  await page.close();
 }}finally{await browser.close();server.close();}
 console.log('Verified '+passed+' cut/legacy labels, gas budget, physical UI, archive, journal, A/B and rolling real-day checks at three viewports');
}
run().catch(e=>{console.error(e);server.close();process.exitCode=1;});
