const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),zlib=require('node:zlib'),{chromium}=require('playwright');
const root=path.resolve(__dirname,'..'),prefix='/living-mars/docs/research/',edition=process.env.Q197_FIXTURE==='fixture'?'fixture':'chrome-fixture',fixture=path.join(root,'Q-196',edition),manifest=JSON.parse(fs.readFileSync(path.join(fixture,'manifest.json'))),clock=Date.parse('2026-12-31T07:00:00Z');
const records=new Map();for(const t of manifest.tiers)for(const d of t.chunks)for(const r of JSON.parse(zlib.gunzipSync(fs.readFileSync(path.join(fixture,d.href)))).records)records.set(r.utcMs,r);
const order=[...records.keys()].sort((a,b)=>a-b),nearest=u=>order.reduce((a,b)=>Math.abs(a-u)<=Math.abs(b-u)?a:b);
let denied=0;const requests=[];
const types={'.html':'text/html; charset=utf-8','.mjs':'text/javascript; charset=utf-8','.css':'text/css; charset=utf-8','.json':'application/json','.gz':'application/gzip'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');requests.push(u.pathname);
 if(!u.pathname.startsWith(prefix)){denied++;return res.writeHead(404).end()}
 const rel=u.pathname.slice(prefix.length),f=path.resolve(root,rel);if(!(rel==='Q-197/index.html'||rel==='Q-197/viewer.css'||rel==='Q-197/viewer.mjs'||rel==='Q-197/playback.mjs'||rel==='Q-196/'+edition+'/manifest.json'||new RegExp('^Q-196/'+edition+'/chunks/[a-f0-9]{64}\\.json\\.gz$').test(rel))||!f.startsWith(root+path.sep)||!fs.existsSync(f)){denied++;return res.writeHead(404).end()}
 const size=fs.statSync(f).size;res.writeHead(200,{'Content-Type':types[path.extname(f)],'Content-Length':size,'Cache-Control':'no-store'});fs.createReadStream(f).pipe(res)
});
let browser;let checks=0;function ck(x,m){assert.ok(x,m);checks++}function eq(a,b,m){assert.deepEqual(a,b,m);checks++}
(async()=>{await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+prefix+'Q-197/index.html'+(edition==='fixture'?'?edition=node':'');browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE||'/usr/bin/chromium',headless:true,args:['--disable-dev-shm-usage','--no-sandbox']});
 for(const width of [1440,390,320]){
  const page=await browser.newPage({viewport:{width,height:900},reducedMotion:'reduce'}),errors=[];page.on('pageerror',e=>errors.push(String(e)));await page.addInitScript(ts=>{window.observerUtc=ts;Date.now=()=>window.observerUtc},clock);
  await page.goto(url);await page.waitForSelector('html[data-ready=true]');const exact=async u=>{await page.waitForFunction(t=>document.querySelector('#frameTime').dataset.utcMs===String(t),u);const r=records.get(u);eq(await page.locator('#frameTime').getAttribute('data-model-ms'),String(r.modelMs));for(const [id,value] of [['temp',r.s.temp],['pressure',r.s.pressure],['oxygen',r.s.oxygenPct],['wet',r.s.wet*100],['life',r.s.living*100]])eq(await page.locator('#'+id).getAttribute('data-raw'),String(value),'exact UI '+id);eq(await page.locator('#regions .phase-list dd[data-raw]').evaluateAll(els=>els.map(e=>Number(e.dataset.raw))),r.s.hydrology.sites.flatMap(x=>[x.ice,x.liquid,x.vapor]),'actual phases');eq(await page.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1),false,'no horizontal overflow')};
  await exact(nearest(clock));ck((await page.locator('#status').textContent()).includes('Проверенный'));
  const i=order.indexOf(nearest(clock));await page.locator('#next').click();await exact(order[i+1]);await page.locator('#prev').click();await exact(order[i]);
  await page.locator('#last').click();await exact(order.at(-1));ck((await page.locator('#tier').textContent()).includes('будущая'));
  await page.locator('#first').click();await exact(order[0]);await page.locator('#next').click();await exact(order[1]);
  // Playback moves from exact frame to next exact stored frame, not interpolated timeline.
  await page.locator('#play').click();await page.waitForFunction(t=>Number(document.querySelector('#frameTime').dataset.utcMs)>t,order[1]);await page.locator('#play').click();const u=Number(await page.locator('#frameTime').getAttribute('data-utc-ms'));ck(records.has(u),'play frame exists');
  await page.locator('#now').click();await exact(nearest(clock));eq(await page.locator('#clock').textContent(),'2026-12-31 07:00:00.000 UTC');
  // Force offline access to a distant un-cached archive boundary.
  await page.route('**/chunks/*.json.gz',route=>route.abort());const target=order[Math.floor(order.length*.44)];
  await page.locator('#range').evaluate((e,v)=>{e.value=String(v);e.dispatchEvent(new Event('input',{bubbles:true}))},target);
  await page.waitForFunction(()=>document.querySelector('#status').textContent.includes('последний проверенный'));
  await exact(nearest(clock));await page.unroute('**/chunks/*.json.gz');
  // Late build: last reliable frame, no local fallback.
  await page.evaluate(t=>{window.observerUtc=t},manifest.coverage.endUtcMs+600000);await page.locator('#now').click();await exact(order.at(-1));ck((await page.locator('#status').textContent()).includes('последний доступный'));
  eq(errors,[],'no JS exceptions');await page.close();
 }
 eq(denied,0,'no unapproved routes');ck(!requests.some(r=>/world\.js|checkpoint|\/src\//.test(r)),'no solver or checkpoint request');
 console.log(JSON.stringify({checks,edition,viewports:[1440,390,320],requests:requests.length,denied,browser:browser.version(),status:'PASS'},null,2));
})().catch(e=>{console.error(e);process.exitCode=1}).finally(async()=>{await browser?.close();server.close()});
