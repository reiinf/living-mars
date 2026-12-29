// Frozen VIII golden scenario on the current production UI; actual IX is verified separately.
// Production project-subpath page, selected fractional stocks vs complete-step rates.
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),{chromium}=require('playwright');
const root=path.resolve(__dirname,'..'),types={'.html':'text/html','.js':'application/javascript','.css':'text/css','.json':'application/json','.jpg':'image/jpeg','.webp':'image/webp','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(!u.pathname.startsWith('/living-mars/'))return res.writeHead(404).end();
 const rel=u.pathname.slice('/living-mars/'.length)||'index.html',f=path.resolve(root,rel==='data/world.json'?'docs/research/frozen-v8/data/world.json':rel);if(!f.startsWith(root+path.sep)||!fs.existsSync(f)||!types[path.extname(f)])return res.writeHead(404).end();
 res.writeHead(200,{'Content-Type':types[path.extname(f)],'Cache-Control':'no-store'});fs.createReadStream(f).pipe(res);});
let browser;
(async()=>{await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+'/living-mars/';
 const spec=JSON.parse(fs.readFileSync(path.join(root,'docs/research/frozen-v8/data/world.json'))),v7=spec.chapters[0].engine==='climate-v7',v8=spec.chapters[0].engine==='climate-v8',epoch=Date.parse(spec.epoch),day=86400000,utc=epoch+70.25*day/30;
 const beforeOpen=v8?66:v7?69:64,beforeLiquid=v8?41:43;
 browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE||undefined,headless:true,args:['--disable-dev-shm-usage']});
 let passed=0;
 for(const width of [1440,390,320]){
  const page=await browser.newPage({viewport:{width,height:900},reducedMotion:'reduce'}),errors=[];
  page.on('pageerror',e=>errors.push(String(e)));await page.addInitScript(ts=>{window.observerUtc=ts;Date.now=()=>window.observerUtc;},utc);
  const el=id=>page.locator('#'+id),txt=id=>el(id).textContent(),attr=(id,p)=>el(id).getAttribute(p);
  const ok=(x,m)=>{assert.ok(x,m);passed++;},eq=(x,y)=>{assert.equal(x,y);passed++;};
  const expectAge=async age=>await page.evaluate(async({age})=>{const [{createWorld,DAY},spec]=await Promise.all([import('./src/world.js'),fetch('./data/world.json').then(r=>r.json())]);
   const w=createWorld(spec),s=w.sample(w.epoch+age*DAY),col=s.hydrology.sites[1],fmt=(x,n)=>x.toLocaleString('ru-RU',{minimumFractionDigits:n,maximumFractionDigits:n}).replace('-','−');
   return {day:s.day+1,wet:s.wet,liquid:col.liquid,melt:col.flows.melt,expected:'В выбранный момент у колонки ≈ '+fmt(col.diagnostics.localPressureMbar,2)+' мбар · среда '+fmt(col.diagnostics.localTempC,1)+' °C.',
     closing:'У колонки ≈ '+fmt(s.daily.regions[1].localPressureMbar,2)+' мбар · воздух района '+fmt(s.daily.regions[1].localTemp,1)+' °C.'};
  },{age});
  const seek=async age=>{
   const sec=Math.round(age*86400);await el('archive-range').evaluate((e,s)=>{e.value=String(s);e.dispatchEvent(new Event('input',{bubbles:true}));},sec);
   const target=sec/86400,expected=await expectAge(target);await page.waitForFunction(t=>document.querySelector('#regional-condition').textContent===t,expected.expected);return expected;
  };
  await page.goto(url);await page.waitForSelector('html[data-ready=true]');await el('cause-region').selectOption('1');await page.locator('#hydro-sites [data-region="1"]').click();
  for(const age of [...new Set([0,.75,beforeLiquid,43,44.123,44.82467,64,64.5,65,68.2,beforeOpen,beforeOpen+.5,beforeOpen+1])]){
   const e=await seek(age);eq(await txt('regional-condition'),e.expected);eq(await attr('flow-water','data-active'),String(e.wet>0));
   ok((await txt('causal-step-label')).includes('шаг дня '+e.day),'correct full-step label');
   ok((await txt('hydro-step-label')).includes('шаг дня '+e.day),'correct phase label');
   ok((await txt('air-ledger-note')).includes('шага')||(await txt('air-ledger-note')).includes('шаг дня '+e.day),'correct gas step label');
   ok((await txt('energy-step-label')).includes('шаг дня '+e.day),'correct temperature-step label');
   ok((await txt('metrics-note')).includes('шагу дня '+e.day),'top rates labeled');
   ok((await txt('gas-ledger')).includes('осталось на снимке'),'source remainder distinct');ok((await txt('heat-ledger')).includes('На полный шаг'),'source rate distinct');
   eq(await page.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1),false);
   if(age===beforeLiquid){eq(e.liquid,0);ok(e.melt>0,'complete current step contains upcoming melt');eq(await attr('gate-warmth','data-pass'),'false');}
   if(age===beforeOpen){eq(e.wet,0);eq(await attr('flow-water','data-active'),'false');eq(await attr('rate-water','data-sign'),'pos');}
  }
  await seek(.75);await page.locator('#interval>summary').click();await page.waitForFunction(()=>document.querySelector('#interval-water-flow').textContent.includes('Полных суточных шагов внутри нет'));ok((await txt('interval-water-flow')).includes('Полных суточных шагов внутри нет'),'no gross flows in partial interval');
  await seek(44.5);await page.locator('#comparison>summary').click();await el('compare-a-capture').click();const a=await txt('regional-condition');
  await seek(43);await el('compare-a-open').click();eq(await txt('regional-condition'),a);
  await el('archive-now').click();const live=await expectAge(70.25);await page.waitForFunction(t=>document.querySelector('#regional-condition').textContent===t,live.expected);
  eq(await txt('regional-condition'),live.expected);eq(await attr('flow-water','data-active'),'true');
  eq(errors.length,0);await page.close();
 }
 console.log('Time labels: '+passed+' browser checks; 1440/390/320, fractional age, archive/A-B/live, no overflow.');
})().catch(err=>{console.error(err);process.exitCode=1;}).finally(async()=>{await browser?.close();server.close();});
