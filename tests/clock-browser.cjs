// Frozen VIII golden scenario on the current production UI; actual IX is verified separately.
// End-to-end against the UNMODIFIED production clock and climate. The only
// fake is observers' real UTC. Run: BROWSER_EXECUTABLE=/path/to/chromium node tests/clock-browser.cjs
const assert=require('node:assert/strict'),http=require('node:http'),fs=require('node:fs'),path=require('node:path');
const {chromium}=require('playwright');
const root=path.resolve(__dirname,'..'),types={'.html':'text/html','.js':'application/javascript','.css':'text/css','.json':'application/json','.jpg':'image/jpeg','.webp':'image/webp','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const server=http.createServer((req,res)=>{
 const pathname=new URL(req.url,'http://127.0.0.1').pathname;
 if(!pathname.startsWith('/living-mars/'))return res.writeHead(404).end();
 const name=pathname.slice('/living-mars/'.length)||'index.html',file=path.resolve(root,name==='data/world.json'?'docs/research/frozen-v8/data/world.json':name);
 if(req.method!=='GET'||!file.startsWith(root+path.sep)||!(/^(?:(?:src|assets|data)\/|(?:index\.html|style\.css)$)/).test(name)||!types[path.extname(name)]||!fs.existsSync(file))return res.writeHead(404).end();
 res.writeHead(200,{'Content-Type':types[path.extname(name)],'Cache-Control':'no-store'});fs.createReadStream(file).pipe(res);
});
const run=async()=>{
 const {createWorld,DAY}=await import('../src/world.js'),{createObservationClock}=await import('../src/observation-clock.js');
 const spec=JSON.parse(fs.readFileSync(path.join(root,'docs/research/frozen-v8/data/world.json'))),v7=spec.chapters[0].engine==='climate-v7',v8=spec.chapters[0].engine==='climate-v8';
 const w=createWorld(spec),e=w.epoch,liquidFullAge=v8?42:44,wetFullAge=v8?70:v7?75:68;
 const c=createObservationClock(e,JSON.parse(fs.readFileSync(path.join(root,'data/observation-clock.json'))));
 assert.equal(c.rateAtModel(e),30,'this is a production-clock acceptance test');
 await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+'/living-mars/';
 const b=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE||undefined,headless:true,args:['--no-sandbox','--disable-dev-shm-usage']});
 let passed=0;
 try{for(const width of [1440,390,320]){
   const page=await b.newPage({viewport:{width,height:900},reducedMotion:'reduce'}),errors=[];
   const cut=c.firstUtc(e+DAY),release=Date.parse('2026-12-26T04:42:17Z'),now=e+DAY+123;
   await page.addInitScript(ts=>{window.clockTestUtc=ts;Date.now=()=>window.clockTestUtc;},now);
   page.on('pageerror',err=>errors.push(String(err)));
   page.on('requestfailed',r=>!['net::ERR_ABORTED'].includes(r.failure()?.errorText)&&errors.push(r.url()+' '+r.failure()?.errorText));
   await page.goto(url);await page.waitForSelector('html[data-ready=true]');
   const state=()=>page.evaluate(()=>{const q=s=>document.querySelector(s),t=q('#archive-time');return{
    ms:Number(t.dataset.modelMs),utc:Date.parse(t.dateTime),day:q('#day-label').textContent,pressure:q('#pressure').textContent,
    wet:q('#water').textContent,mode:q('#mode-label').textContent,water:q('#subsurface').dataset.record,air:q('#air-note').textContent,
    keys:[...q('#entries').querySelectorAll('li')].map(e=>e.dataset.journalKey),overflow:document.documentElement.scrollWidth>innerWidth+1};});
   const asN=s=>Number(s.replaceAll(/\s/g,'').replace(',','.').replace('−','-'));
   async function live(t){
    await page.evaluate(ts=>{window.clockTestUtc=ts;document.querySelector('#origin').click();document.querySelector('#archive-now').click();},t);
    const r=await state(),m=c.modelAtUtc(t),snapshot=w.sample(m);assert.equal(r.ms,m);assert.equal(r.utc,t);
    assert.equal(r.day,'ДЕНЬ '+String(snapshot.day+1).padStart(2,'0'));assert(Math.abs(asN(r.pressure)-snapshot.pressure)<.00051);
    assert.equal(r.overflow,false);assert.equal(r.mode,'СЕЙЧАС');passed++;return r;
   }
   assert.match(await page.locator('#world-clock-rate').innerText(),/×30/);assert.match(await page.locator('#history-revision').innerText(),v8?/Архив по модели VIII:.*отклик на CO₂/:v7?/Архив с начала пересчитан по модели VII/:/Архив пересчитан с начала/);assert.match(await page.locator('#air-note').innerText(),/не измерениям/);assert.match(await page.locator('#air-flow-table').textContent(),/не рассчитан/);await live(e);assert.match(await page.locator('#rule-tag').innerText(),v8?/Модель VIII · CO₂ и связывание O₂/:v7?/Модель VII · раствор NaCl с начала/:/Модель VI · с начала/);assert.equal((await state()).water,'balance');assert.deepEqual((await state()).keys,['genesis','method-resolved-genesis']);assert.match(await page.locator('#air-reserve-note').textContent(),/от исходного снимка/);let r=await live(now);assert.equal(r.day,'ДЕНЬ 31');assert(r.keys.includes('warm60'));assert(!r.keys.includes('column-liquid-1'));
   await page.locator('#globe').scrollIntoViewIfNeeded();
   await page.waitForFunction(m=>Number(document.querySelector('#globe').dataset.solarInstant)===m,c.modelAtUtc(now));
   r=await live(cut-1);await page.locator('#compare-shortcut').click();await page.locator('#compare-a-capture').click();assert.equal(r.water,'balance');assert(!r.keys.includes('pressure7'));assert(!/начальная оценка состава от/.test(r.air));
   r=await live(cut);assert.equal(r.water,'balance');assert(r.keys.includes('pressure7'));assert(r.keys.includes('method-resolved-genesis'));assert(!r.keys.includes('method-species-ledger'));
   await page.locator('[data-journal-key="pressure7"].journal-jump').click();r=await state();
   assert.equal(r.ms,e+DAY);assert.equal(r.utc,cut);assert.equal(r.mode,'АРХИВ');
   await page.locator('#compare-b-capture').click();assert.match(await page.locator('#compare-span').innerText(),/UTC: B позже A на 1 мс/);passed++;
   await page.locator('#compare-shortcut').click();await page.locator('#compare-a-capture').click();
   assert.equal(Number(await page.locator('#compare-a-time').getAttribute('data-ms')),e+DAY);
   assert.equal(await page.locator('#compare-a-time').getAttribute('datetime'),new Date(cut).toISOString());
   await live(now);await page.locator('#compare-b-capture').click();assert.match(await page.locator('#compare-span').innerText(),/по часам модели/);
   await page.locator('#compare-a-open').click();assert.equal((await state()).ms,e+DAY);
   await page.locator('#compare-b-open').click();assert.equal((await state()).ms,c.modelAtUtc(now));passed+=3;
   const justBefore=await live(release-1),justAfter=await live(release); // publishing a method cannot cause a physical event
   assert.deepEqual(justBefore.keys,justAfter.keys);assert.equal(justBefore.water,'balance');assert.equal(justAfter.water,'balance');
   assert.doesNotMatch(justAfter.air,/начальная оценка состава от/);await page.locator('#origin').click();
   assert.doesNotMatch((await state()).air,/начальная оценка состава от/);passed++;
   await live(now);await page.locator('#origin').click();
   for(const p of ['archive','dock']){
    await page.locator('#'+p+'-range').evaluate(el=>{el.value=el.max;el.dispatchEvent(new Event('input',{bubbles:true}));});
    r=await state();assert.equal(r.ms,c.modelAtUtc(now));assert.equal(r.utc,now);assert.equal(r.mode,'АРХИВ');
    await page.locator('#archive-now').click();assert.equal((await state()).ms,r.ms);passed++;
   }
   r=await live(c.firstUtc(e+liquidFullAge*DAY)-1);assert(!r.keys.includes('column-liquid-1'));
   r=await live(c.firstUtc(e+liquidFullAge*DAY));assert(r.keys.includes('column-liquid-1'));assert.equal(asN(r.wet),0);assert(!r.keys.includes('wet-1'));
   r=await live(c.firstUtc(e+wetFullAge*DAY)-1);assert(!r.keys.includes('wet-1'),'journal cannot announce an unfinished day');
   r=await live(c.firstUtc(e+wetFullAge*DAY));assert(r.keys.includes('wet-1'));assert(asN(r.wet)>0);
   await live(now);assert(!(await state()).keys.includes('wet-1'),'after clock rollback journal cannot leak projections');
   assert.deepEqual(errors,[]);await page.close();console.log('PASS production ×30 / '+width+'px');
 }}finally{await b.close();server.close();}
 console.log('Verified '+passed+' UTC, exact control or threshold cases across three widths');
};
run().catch(e=>{console.error(e);server.close();process.exitCode=1;});
