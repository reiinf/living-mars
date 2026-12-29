// Frozen VIII golden scenario on the current production UI; actual IX is verified separately.
// End-to-end through the actual archive slider, day input, A/B and Now button.
// The only substituted input is the observer's real UTC. Local assets only.
const assert=require('node:assert/strict'),http=require('node:http'),path=require('node:path'),fs=require('node:fs');
const {chromium}=require('playwright');
const root=path.resolve(__dirname,'..'),types={'.html':'text/html','.js':'application/javascript','.css':'text/css','.json':'application/json','.jpg':'image/jpeg','.webp':'image/webp','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const server=http.createServer((req,res)=>{
 const pathname=new URL(req.url,'http://127.0.0.1').pathname;
 if(!pathname.startsWith('/living-mars/'))return res.writeHead(404).end();
 const name=pathname.slice('/living-mars/'.length)||'index.html',file=path.resolve(root,name==='data/world.json'?'docs/research/frozen-v8/data/world.json':name);
 if(req.method!=='GET'||!file.startsWith(root+path.sep)||!(/^(?:(?:src|assets|data)\/|(?:index\.html|style\.css)$)/).test(name)||!types[path.extname(name)]||!fs.existsSync(file))return res.writeHead(404).end();
 res.writeHead(200,{'Content-Type':types[path.extname(name)],'Cache-Control':'no-store'});fs.createReadStream(file).pipe(res);
});
async function run(){
 const {createWorld,DAY}=await import('../src/world.js'),{createObservationClock}=await import('../src/observation-clock.js');
 const spec=JSON.parse(fs.readFileSync(path.join(root,'docs/research/frozen-v8/data/world.json'))),v8=spec.chapters[0].engine==='climate-v8',w=createWorld(spec),e=w.epoch;
 const c=createObservationClock(e,JSON.parse(fs.readFileSync(path.join(root,'data/observation-clock.json'))));
 await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+'/living-mars/';
 const b=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE||undefined,headless:true,args:['--disable-dev-shm-usage']});
 let passed=0;
 try{for(const width of [1440,390,320]){
  const page=await b.newPage({viewport:{width,height:900},reducedMotion:'reduce'}),errors=[];
  page.on('pageerror',err=>errors.push(String(err)));
  page.on('requestfailed',r=>!['net::ERR_ABORTED'].includes(r.failure()?.errorText)&&errors.push(r.url()+' '+r.failure()?.errorText));
  const now=c.firstUtc(e+1000*DAY)+457;
  await page.addInitScript(ts=>{window.testObserverNow=ts;Date.now=()=>window.testObserverNow;},now);
  await page.goto(url);await page.waitForSelector('html[data-ready=true]');const panel=page.locator('#interval');
  const get=async()=>page.evaluate(()=>{
   const q=id=>document.getElementById(id),p=q('interval'),box=p.getBoundingClientRect();
   return {open:p.open,m:Number(p.dataset.endModelMs),a:Number(p.dataset.startModelMs),
    endUtc:Date.parse(q('interval-end').dateTime),startUtc:Date.parse(q('interval-start').dateTime),main:Number(q('archive-time').dataset.modelMs),
    head:q('interval-preview').textContent,info:q('interval-status').textContent,dates:q('interval-age').textContent,net:q('interval-air-net').textContent,
    water:q('interval-water-net').textContent,range:q('interval-water-range').textContent,flows:q('interval-water-flow').textContent,gases:q('interval-gases').textContent,
    empty:q('interval-readings').hidden,inside:box.left>=0&&box.right<=innerWidth+1&&p.scrollWidth<=p.clientWidth+1&&document.documentElement.scrollWidth<=innerWidth+1};
  });
  const click=id=>page.locator('#'+id).click();
  const day=async d=>{const el=page.locator('#archive-day');await el.fill(String(d+1));await el.press('Enter');await el.press('Tab');};
  // We prefer participant-visible controls over private app/module hooks.
  let v=await get();assert.equal(v.open,false);assert.equal(v.m,c.modelAtUtc(now));assert.match(v.head,/За 24 ч UTC/);assert(v.inside);passed++;
  await panel.locator(':scope > summary').focus();await page.keyboard.press('Enter');await page.waitForFunction(()=>document.querySelector('#interval-age').textContent.includes('720'));
  v=await get();assert(v.open&&v.inside);assert.equal(v.m,v.main);assert.equal(v.a,v.m-30*DAY);assert.equal(v.endUtc,now);assert.equal(v.startUtc,now-DAY);
  await click('origin');v=await get();assert(v.empty);assert.equal(v.m,e);assert.doesNotMatch(v.head,/кислород/);passed++;
  await day(1);v=await get();assert.equal(v.m,e+DAY);assert.equal(v.endUtc,c.firstUtc(e+DAY));
  assert.doesNotMatch(v.water,/Нет двух сопоставимых/);assert.doesNotMatch(v.gases,/ещё нет двух/);assert.match(v.flows,/шагов: 1/);assert.match(await page.locator('#interval-air-bal').innerText(),/только по учтённым/);assert.doesNotMatch(await page.locator('#interval-air-bal').innerText(),/по прежнему правилу/);passed++;
  await click('compare-shortcut');await click('compare-a-capture');assert.equal(Number(await page.locator('#compare-a-time').getAttribute('data-ms')),e+DAY);
  await day(2);v=await get();assert.equal(v.a,e);assert.doesNotMatch(v.gases,/ещё нет двух/);assert.match(v.flows,/шагов: 2/);assert(v.inside);passed++;
  await day(72);await page.locator('#interval-site').selectOption('0');v=await get();assert.match(v.range,v8?/день 73/:/день 72/);assert.match(v.flows,/шагов: 30/);
  const x=v.range;await page.locator('#interval-site').selectOption('2');assert.notEqual((await get()).range,x);
  await page.locator('#interval-site').selectOption('1');passed++;
  for(const prefix of ['archive','dock']){
   await page.locator('#'+prefix+'-range').evaluate(el=>{el.value=el.max;el.dispatchEvent(new Event('input',{bubbles:true}));});
   v=await get();const cap=v.m;assert.equal(cap,c.modelAtUtc(now));assert.equal(v.inside,true);
   const detail=v.net+' '+v.range;await click('compare-b-capture');await click('archive-now');v=await get();
   assert.equal(v.m,cap);assert.equal(v.net+' '+v.range,detail);assert.equal(Number(await page.locator('#compare-b-time').getAttribute('data-ms')),cap);passed++;
  }
  await click('compare-a-open');v=await get();assert.equal(v.m,e+DAY);assert.equal(v.endUtc,c.firstUtc(v.m));assert.equal(v.m,v.main);
  await click('compare-b-open');v=await get();assert.equal(v.m,c.modelAtUtc(now));assert.equal(v.endUtc,now);passed++;
  // Repeated fully rendered archive seeks over 1000 model days. Avoid timing network or navigation; assert only a generous regression ceiling.
  const timings=await page.evaluate(()=>{const inDay=document.querySelector('#archive-day'),sample=[];for(const d of [5,99,211,593,999,73,340,780,998,4,91,1000]){const before=performance.now();inDay.value=d;inDay.dispatchEvent(new Event('change',{bubbles:true}));sample.push(performance.now()-before);}return sample;});
  assert(Math.max(...timings)<2000,JSON.stringify(timings));
  // Archive segments may now be recovered asynchronously; wait for the actual
  // final selected frame, not merely a completed DOM dispatch. Never accept a stale panel.
  await page.waitForFunction(t=>Number(document.querySelector('#interval').dataset.endModelMs)===t&&document.querySelector('#mode-label').textContent!=='ЗАГРУЗКА',e+999*DAY);
  assert.equal((await get()).m,e+999*DAY);passed++;
  await page.evaluate(ts=>{window.testObserverNow=ts;document.querySelector('#origin').click();document.querySelector('#archive-now').click();},e+1200000);
  v=await get();assert.doesNotMatch(v.water,/Нет двух сопоставимых/);assert(!v.empty);assert.equal(v.m,e+30*1200000);
  await page.evaluate(ts=>{window.testObserverNow=ts;document.querySelector('#origin').click();},e);
  v=await get();assert(v.empty&&v.inside);assert.doesNotMatch(v.info,/появилась жидкость/);passed++;
  if(process.env.MARS_OBSERVATION_SHOTS){await page.evaluate(ts=>{window.testObserverNow=ts;document.querySelector('#archive-now').click();},c.firstUtc(e+72*DAY));await panel.scrollIntoViewIfNeeded();
   fs.mkdirSync(process.env.MARS_OBSERVATION_SHOTS,{recursive:true});await panel.screenshot({path:path.join(process.env.MARS_OBSERVATION_SHOTS,'interval-'+width+'.png')});}
  if(width===1440){
   // A saved endpoint at the finite horizon is not a moving live clock.
   const horizon=e+36525*DAY,cap=c.firstUtc(horizon);
   await page.evaluate(ts=>{window.testObserverNow=ts;document.querySelector('#origin').click();document.querySelector('#archive-now').click();},cap+2*DAY);
   await page.waitForFunction(t=>Number(document.querySelector('#interval').dataset.endModelMs)===t&&document.querySelector('#mode-label').textContent==='СЕЙЧАС',horizon,{timeout:60000});
   v=await get();assert(v.empty);assert.match(v.info,/предел расчёта/);
   await click('compare-shortcut');await click('compare-b-capture');await click('compare-b-open');
   v=await get();assert(!v.empty);assert.equal(v.m,horizon);assert.equal(v.endUtc,cap);assert.equal(v.a,horizon-30*DAY);
   const frozen=v.net+' '+v.range;await page.evaluate(ts=>{window.testObserverNow=ts;document.querySelector('#compare-b-open').click();},cap+3*DAY);
   v=await get();assert.equal(v.endUtc,cap);assert.equal(v.net+' '+v.range,frozen);passed++;
  }
  assert.deepEqual(errors,[]);await page.close();console.log('PASS '+width+'px; warm range-of-1000-days seeks, max '+Math.max(...timings).toFixed(1)+' ms');
 }}finally{await b.close();server.close();}
 console.log(passed+' acceptance groups');
}
run().catch(e=>{console.error(e);server.close();process.exitCode=1;});
