// Optional real Chromium check. Use locally installed Playwright and, if needed, BROWSER_EXECUTABLE.
const {chromium}=require('playwright'),assert=require('node:assert/strict'),http=require('node:http'),path=require('node:path'),fs=require('node:fs');
const root=path.resolve(__dirname,'..'),epoch=Date.parse('2026-12-25T17:18:24.945Z'),cut=epoch+86400000;
const mime={'.html':'text/html','.js':'text/javascript','.css':'text/css','.json':'application/json','.jpg':'image/jpeg','.svg':'image/svg+xml','.webp':'image/webp','.bin':'application/octet-stream','.png':'image/png'};
const server=http.createServer((req,res)=>{
 const u=new URL(req.url,'http://localhost'),name=u.pathname==='/'?'index.html':u.pathname.slice(1),file=path.resolve(root,name);
 if(req.method!=='GET'||!file.startsWith(root+path.sep)||!(name==='index.html'||name==='style.css'||name==='data/world.json'||name.startsWith('src/')||name.startsWith('assets/'))||!mime[path.extname(file)]||!fs.existsSync(file))return res.writeHead(404).end();
 res.writeHead(200,{'Content-Type':mime[path.extname(file)],'Cache-Control':'no-store'});fs.createReadStream(file).pipe(res);
});
const stamp=(page,selector)=>page.locator(selector).evaluate(t=>Date.parse(t.dateTime));
const waitForMs=(p,ms)=>p.waitForFunction(t=>Date.parse(document.querySelector('#archive-time').dateTime)===t,ms);
const keys=p=>p.locator('#entries li').evaluateAll(nodes=>nodes.map(el=>el.dataset.journalKey));
async function run(b,origin,width){
 const ctx=await b.newContext({viewport:{width,height:width<500?844:900},hasTouch:width<500,deviceScaleFactor:1,reducedMotion:'reduce'}),p=await ctx.newPage(),errors=[],outside=[];
 try{
  await ctx.addInitScript(ms=>{window.testNow=ms;Date.now=()=>window.testNow;},cut-1);
  await ctx.route('**/*',r=>{if(r.request().url().startsWith(origin+'/'))return r.continue();outside.push(r.request().url());return r.abort();});
  p.on('pageerror',err=>errors.push(String(err)));
  await p.goto(origin+'/');await p.waitForSelector('html[data-ready=true]');await waitForMs(p,cut-1);
  assert.deepEqual(await keys(p),['genesis']);assert.equal(await stamp(p,'#dock-time'),cut-1);
  assert(Number((await p.locator('#pressure').innerText()).replace(',','.'))>7);
  const compare=p.locator('#comparison');await compare.locator('summary').first().click();await p.locator('#compare-a-capture').click();
  assert.equal(await stamp(p,'#compare-a-time'),cut-1);
  await p.evaluate(ms=>window.testNow=ms,cut);await waitForMs(p,cut);
  assert.deepEqual(await keys(p),['pressure7','method-species-ledger','genesis']);
  const event=p.locator('#entries li[data-journal-key=pressure7]');assert.match(await event.textContent(),/К концу расчётных суток подтвердилось/);
  assert.equal(await event.locator('time').getAttribute('datetime'),new Date(cut).toISOString());
  await p.evaluate(ms=>window.testNow=ms,cut+1);await waitForMs(p,cut+1);await p.locator('#compare-b-capture').click();
  assert.equal(await stamp(p,'#compare-b-time'),cut+1);
  const pinned=async()=>[await stamp(p,'#compare-a-time'),await stamp(p,'#compare-b-time')],pins=[cut-1,cut+1];
  await p.locator('#compare-a-open').click();await waitForMs(p,cut-1);assert.deepEqual(await keys(p),['genesis']);
  await p.locator('#compare-b-open').click();await waitForMs(p,cut+1);
  const button=event.getByRole('button');await button.scrollIntoViewIfNeeded();await button.focus();await button.press('Enter');await waitForMs(p,cut);
  assert.equal(await button.getAttribute('aria-current'),'time');assert.equal(await p.locator('#entries [aria-current=time]').count(),1);assert.equal(await p.locator('#mode-label').innerText(),'АРХИВ');
  assert.equal(await stamp(p,'#dock-time'),cut);assert.deepEqual(await pinned(),pins);
  await p.waitForFunction(()=>!document.querySelector('#archive-dock').hidden);
  assert.equal(await p.locator('#dock-range').inputValue(),await p.locator('#archive-range').inputValue());
  await p.locator('#dock-prev').click();await waitForMs(p,epoch);assert.deepEqual(await keys(p),['genesis']);
  await p.locator('#dock-now').click();await waitForMs(p,cut+1);assert.equal(await p.locator('#mode-label').innerText(),'СЕЙЧАС');
  // Fullscreen exposes the very same past entries inside its tools menu, not a second row over the planet.
  await p.locator('#fullscreen').click();await p.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='true');
  await p.locator('#fullscreen-tools').click();await p.locator('#fullscreen-journal').selectOption('method-species-ledger');await waitForMs(p,cut);
  assert.equal(await p.locator('#fullscreen-menu').isVisible(),false);assert.equal(await stamp(p,'#dock-time'),cut);
  await p.locator('#fullscreen-tools').click();await p.locator('#fullscreen-journal').selectOption('genesis');await waitForMs(p,epoch);
  await p.locator('#fullscreen-tools').click();assert.equal(await p.locator('#fullscreen-journal option[value="method-species-ledger"]').count(),0);
  await p.locator('#fullscreen-menu-close').click();await p.locator('#fullscreen-exit').click();assert.deepEqual(await pinned(),pins);
  await p.locator('#archive-now').click();await waitForMs(p,cut+1);
  const jump=p.locator('#entries li[data-kind=method] button.journal-jump');
  if(width<500)await jump.tap();else await jump.click();await waitForMs(p,cut);
  assert.equal(await stamp(p,'#archive-time'),cut);assert.deepEqual(await pinned(),pins);
  // Stand-alone CO2 scenario may change its own readings but none of the observed page state.
  assert.equal(await p.locator('#polar-lab').getAttribute('data-state'),'idle');
  assert.equal(await p.evaluate(()=>performance.getEntriesByType('resource').filter(x=>x.name.includes('polar-exchange.js')).length),0);
  const state=()=>p.evaluate(()=>Object.fromEntries(['archive-time','dock-time','entries','pressure','temperature','air-total','compare-a-time','compare-b-time'].map(id=>[id,document.getElementById(id).textContent])));
  const before=await state();
  await p.locator('#polar-lab>summary').click();await p.waitForSelector('#polar-lab[data-state=ready]');
  assert.equal(await p.locator('#polar-lab>summary>span').evaluate(s=>getComputedStyle(s).transform),'none','the expanded heading must remain upright');
  const choices=p.locator('#polar-scenario');assert.deepEqual(await choices.locator('option').evaluateAll(opts=>opts.map(o=>o.value)),['opposed','stock-limited','no-energy']);
  async function check(id){
   await choices.selectOption(id);
   const q=await p.evaluate(async id=>(await import('./src/polar-exchange.js')).polarExchangeScenario(id),id);
   const delta=Number((await p.locator('#polar-delta').innerText()).replace(' мбар','').replace('−','-').replace(',','.').replace(/\s/g,''));
   assert(Math.abs(delta-q.deltaPressureMbar)<=0.50001e-6);
   for(const key of ['north','south']){const f=q[key].netToAirKg;const t=await p.locator('#polar-'+key).innerText();assert.match(t,f===0?/Нет переноса/:f>0?/в воздух/:/из воздуха в лёд/);}
   assert.deepEqual(await state(),before);
  }
  for(const id of ['opposed','stock-limited','no-energy'])await check(id);
  await p.locator('.polar-audit>summary').click();assert.match(await p.locator('#polar-audit-rows').innerText(),/скрытая теплота/);
  assert(await p.locator('#polar-audit-rows').isVisible());
  if(process.env.MARS_QA_DIR){await choices.selectOption('opposed');await p.locator('.polar-audit>summary').click();await p.locator('#polar-lab').evaluate(el=>el.scrollIntoView({block:'start',behavior:'instant'}));await p.locator('#polar-lab').screenshot({path:path.join(process.env.MARS_QA_DIR,'polar-lab-'+width+'.png')});await p.locator('#journal').evaluate(el=>el.scrollIntoView({block:'start',behavior:'instant'}));await p.locator('#journal').screenshot({path:path.join(process.env.MARS_QA_DIR,'journal-field-'+width+'.png')});}
  assert.equal(await p.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1),false);
  assert.deepEqual(errors,[]);assert.deepEqual(outside,[]);console.log('PASS journal / shared cursor / A-B / polar scenarios: '+width+'px');
 }finally{await ctx.close();}
}
(async()=>{let b;try{await new Promise(r=>server.listen(0,'127.0.0.1',r));const origin='http://127.0.0.1:'+server.address().port;
 b=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE||undefined,headless:true,args:['--disable-dev-shm-usage']});
 for(const width of [1440,390,320])await run(b,origin,width);
}finally{await b?.close();server.close();}})().catch(err=>{console.error(err);process.exitCode=1;});
