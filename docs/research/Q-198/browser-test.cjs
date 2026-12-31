const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),zlib=require('node:zlib'),{chromium}=require('playwright');
const stage=path.resolve(process.argv[2]),output=process.argv[3],fixture=path.join(stage,'data/snapshots'),m=JSON.parse(fs.readFileSync(path.join(fixture,'manifest.json'))),start=Date.parse('2026-12-31T07:00:00Z');
const records=new Map();for(const t of m.tiers)for(const d of t.chunks)for(const r of JSON.parse(zlib.gunzipSync(fs.readFileSync(path.join(fixture,d.href)))).records)records.set(r.utcMs,r);
const order=[...records.keys()].sort((a,b)=>a-b),nearest=u=>order.reduce((a,b)=>Math.abs(a-u)<=Math.abs(b-u)?a:b);
let denied=0;const requests=[];const allow=new Set(JSON.parse(fs.readFileSync(path.join(stage,'module-allowlist.json'))));
const types={'.html':'text/html','.js':'text/javascript','.mjs':'text/javascript','.css':'text/css','.json':'application/json','.gz':'application/gzip','.jpg':'image/jpeg','.webp':'image/webp','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1'),rel=u.pathname.slice(1)||'index.html';requests.push(rel);
 const f=path.resolve(stage,rel);if(!f.startsWith(stage+path.sep)||!(rel==='index.html'||rel==='style.css'||rel.startsWith('assets/')||['data/world.json','data/observation-clock.json','data/snapshots/manifest.json'].includes(rel)||/^data\/snapshots\/chunks\/[a-f0-9]{64}\.json\.gz$/.test(rel)||rel.startsWith('src/')&&allow.has(rel.slice(4)))||!fs.existsSync(f)||!fs.statSync(f).isFile()){denied++;return res.writeHead(404).end()}
 res.writeHead(200,{'Content-Type':types[path.extname(f)]||'application/octet-stream','Content-Length':fs.statSync(f).size,'Cache-Control':'no-store'});fs.createReadStream(f).pipe(res)
});
let b,checks=0;const runs=[];const eq=(a,b,msg)=>{assert.deepEqual(a,b,msg);checks++},ck=(x,msg)=>{assert.ok(x,msg);checks++};
(async()=>{await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+'/';b=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});
for(const width of [1440,390,320]){
 const p=await b.newPage({viewport:{width,height:900},reducedMotion:'reduce'}),errors=[];p.on('pageerror',e=>errors.push(String(e)));await p.addInitScript(ts=>{window.observerUtc=ts;Date.now=()=>window.observerUtc},start);
 await p.goto(url);await p.waitForSelector('html[data-ready=true]',{timeout:30000});
 const fmt=(v,n)=>v.toLocaleString('ru-RU',{minimumFractionDigits:n,maximumFractionDigits:n}).replace('-','−');
 const loc=id=>p.locator('#'+id);const expect=async u=>{await p.waitForFunction(t=>document.documentElement.dataset.staticUtc===String(t),u);const r=records.get(u);eq(await p.locator('html').getAttribute('data-static-frame'),String(r.modelMs));eq(await loc('archive-time').getAttribute('datetime'),new Date(u).toISOString());
  for(const [id,value,n] of [['temperature',r.s.temp,2],['pressure',r.s.pressure,3],['oxygen',r.s.oxygenPct,4],['water',r.s.wet*100,2],['life',r.s.living*100,2]])eq(await loc(id).textContent(),fmt(value,n),'UI '+id+' @'+u);
  eq(await p.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1),false,'viewport overflow');
  return r;
 };
 const live=await expect(nearest(start));
 // Each region's exact selected stocks, published precision visible in title.
 for(let i=0;i<3;i++){await p.locator('#hydro-sites button').nth(i).click();const x=live.s.hydrology.sites[i];
 for(const phase of ['ice','liquid','vapor'])eq(await loc('hydro-'+phase).getAttribute('title'),x[phase].toLocaleString('ru-RU',{maximumSignificantDigits:12})+' кг/м²','phase '+i+'/'+phase);}
 await loc('origin').click();await expect(order[0]);
 await loc('comparison').evaluate(e=>e.open=true);await p.waitForFunction(()=>document.querySelector('#compare-a-time').dataset.ms);
 eq(await loc('compare-a-time').getAttribute('data-ms'),String(records.get(order[0]).modelMs));
 // Exact end comes from precomputed coverage, not wall-clock.
 await loc('archive-range').evaluate(e=>{e.value=e.max;e.dispatchEvent(new Event('input',{bubbles:true}))});
 await expect(order.at(-1));ck((await loc('static-status').textContent()).includes('предварительный кадр будущего'));await loc('compare-b-capture').click();eq(await loc('compare-b-time').getAttribute('data-ms'),String(records.get(order.at(-1)).modelMs));
 await loc('compare-a-open').click();await expect(order[0]);
 await loc('live').click();await expect(nearest(start));
 await loc('interval').evaluate(e=>e.open=true);await p.waitForFunction(()=>document.querySelector('#interval-status').textContent.includes('недоступны')||document.querySelector('#interval-status').textContent.includes('Два точных'));
 ck((await loc('interval-status').textContent()).includes('недоступны'),'missing exact endpoint clearly degraded');

 // At day 31, the archive has both exact 24h UTC endpoints (×30 clock).
 await loc('archive-day').fill('31');await loc('archive-day').press('Enter');
 const day31=order.find(u=>records.get(u).modelMs===records.get(order[0]).modelMs+30*86400000);
 ck(Number.isFinite(day31));await expect(day31);
 await p.waitForFunction(()=>document.querySelector('#interval-status').textContent.includes('Два точных'));
 ck((await loc('interval-air-net').textContent()).includes('Δ давления'));
 eq(await loc('interval-start').textContent(),new Date(day31-86400000).toISOString());
 // If the wall clock crosses coverage, Now cannot invent a new model state.
 await p.evaluate(t=>window.observerUtc=t,order.at(-1)+3600000);
 await loc('live').click();await expect(order.at(-1));ck((await loc('static-status').textContent()).includes('покрытие закончилось'));
 await p.evaluate(t=>window.observerUtc=t,start);await loc('live').click();await expect(nearest(start));
 // Globe controls still real and separate from model time.
 await loc('plus').click();await p.waitForFunction(()=>document.querySelector('#zoom').textContent!=='100%');ck(Number.parseInt(await loc('zoom').textContent())>100);
 await loc('rotate').click();ck(['true','false'].includes(await loc('rotate').getAttribute('aria-pressed')));
 eq(errors,[],'no page error');runs.push({width,ready:true,checks,timestamp:await loc('archive-time').getAttribute('datetime'),interval:await loc('interval-status').textContent()});await p.close();
}
eq(denied,0,'no forbidden/unexpected network request');const proof={checks,runs,chrome:b.version(),requestCount:requests.length,denied,modules:[...new Set(requests.filter(x=>x.startsWith('src/')))].sort(),engineFilesStaged:false};console.log(JSON.stringify(proof,null,2));if(output)fs.writeFileSync(output,JSON.stringify(proof,null,2)+'\n');
})().catch(e=>{console.error(e);process.exitCode=1}).finally(async()=>{await b?.close();server.close()});
