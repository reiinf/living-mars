/** Actual local Pages entry, current IX, then isolated proposed UI-only correction.
 * No server code modifies source or writes outside Q284.
 * Browser: canonical locked executable recommended.
 */
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),{chromium}=require('playwright');
const root=path.resolve(__dirname,'../../..'),spec=JSON.parse(fs.readFileSync(root+'/data/world.json')),epoch=Date.parse(spec.epoch),DAY=86400000;
const trace=fs.readFileSync(root+'/src/surface-observer.js','utf8'),interval=fs.readFileSync(root+'/src/observation-window-view.js','utf8');
const candidate=fs.readFileSync(path.join(__dirname,'candidate.mjs'),'utf8').replace('export function firstRecordedCrossing','function firstRecordedCrossing');
function once(s,from,to){assert.equal(s.split(from).length,2,'pin target source exactly once');return s.replace(from,to)}
const patchedTrace=once(once(trace+'\n'+candidate,'traceMs=crossings(win);','traceMs=frame.daily?.engine===\'climate-v9\'?firstRecordedCrossing(win):crossings(win);'),'traceMs!==null?\'След достиг 1 мг: \'+stamp(traceMs).toLowerCase()+\'.\':','traceMs!==null?(frame.daily?.engine===\'climate-v9\'?\'Первый записанный кадр после перехода через 1 мг: \'+stamp(traceMs)+\'. Точный момент перехода не вычисляется.\':\'След достиг 1 мг: \'+stamp(traceMs).toLowerCase()+\'.\'):');
const patchedInterval=once(interval,'Это запас на снимках и их линейной интерполяции, не внутрисуточный пик.','Это минимум и максимум среди граничных и суточных снимков; непрерывный внутрисуточный экстремум не рассчитан.');
const types={'.html':'text/html','.js':'application/javascript','.css':'text/css','.json':'application/json','.jpg':'image/jpeg','.webp':'image/webp','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream','.mjs':'application/javascript'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1'); const m=u.pathname.match(/^\/(original|candidate)\/(.*)$/);if(!m||m[2].includes('..'))return res.writeHead(404).end(); const file=m[2]||'index.html',f=path.resolve(root,file); if(!f.startsWith(root+path.sep)||!fs.existsSync(f)||!fs.statSync(f).isFile())return res.writeHead(404).end();res.writeHead(200,{'Content-Type':types[path.extname(f)]||'application/octet-stream','Cache-Control':'no-store'});if(m[1]==='candidate'&&file==='src/surface-observer.js')res.end(patchedTrace);else if(m[1]==='candidate'&&file==='src/observation-window-view.js')res.end(patchedInterval);else fs.createReadStream(f).pipe(res);});
let checks=0;const ck=(b,msg)=>{assert.ok(b,msg);checks++};
(async()=>{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));const b=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE||undefined,headless:true,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});
 const origin='http://127.0.0.1:'+server.address().port, cases=[];
 try{
 for(const mode of ['original','candidate'])for(const width of [1440,390,320]){
  const p=await b.newPage({viewport:{width,height:width===1440?900:844},isMobile:width!==1440,hasTouch:width!==1440,deviceScaleFactor:1,reducedMotion:'reduce'}),errors=[];
  p.on('pageerror',err=>errors.push(String(err)));
  await p.addInitScript(now=>Date.now=()=>now,epoch+100*DAY/30);
  const id=s=>p.locator('#'+s),t=s=>id(s).textContent(),ms=()=>p.evaluate(()=>Number(document.querySelector('#surface-band').dataset.end));
  async function seek(age){await id('archive-range').evaluate((n,s)=>{n.value=String(s);n.dispatchEvent(new Event('input',{bubbles:true}));},Math.round(age*86400));await p.waitForFunction(t=>Number(document.getElementById('surface-band').dataset.end)===t,epoch+Math.round(age*86400)*1000);}
  async function capture(){return {phase:await id('surface-observer').getAttribute('data-phase'),ms:await ms(),mass:await t('surface-open-mass'),note:await t('surface-trace-note'),area:await t('surface-area')}}
  try{
   await p.goto(origin+'/'+mode+'/#surface-observer');await p.locator('html[data-ready=true]').waitFor({timeout:60000});
   const traces=[];
   for(const [site,age,first] of [[1,67,67],[0,82,82]]){
    await p.locator('#hydro-sites [data-region="'+site+'"]').click();await seek(age);const before=await capture();
    ck(before.phase==='open'&&await id('surface-trace').isEnabled(),'open endpoint has trace');
    await id('surface-trace').click();await p.waitForTimeout(100);const after=await capture();
    if(mode==='original'&&site===1)ck(after.phase==='pore'&&after.mass==='0 г'&&after.ms<epoch+67*DAY,'Hellas exact bug click returns NO exposed water');
    if(mode==='original'&&site===0)ck(after.phase==='open'&&after.ms<epoch+82*DAY&&after.mass!=='1 мг','Valles fabricated crossing overshoots');
    if(mode==='candidate'){ck(after.phase==='open'&&after.ms===epoch+first*DAY,'candidate only recorded open state');ck(before.note.includes('Точный момент перехода не вычисляется'),'candidate says exact time unknown');}
    ck(after.ms<=before.ms,'trace cannot select after present window');traces.push({site,before,after});
   }
   await id('interval').evaluate(el=>el.open=true);await seek(100);const text=await t('interval-water-range');
   ck(mode==='candidate'?text.includes('непрерывный внутрисуточный экстремум не рассчитан'):text.includes('линейной интерполяции'),'interval wording');
   ck(errors.length===0,'no uncaught page errors '+errors.join('; ')); cases.push({mode,width,traces,intervalLabel:text,errors}); console.log(JSON.stringify(cases.at(-1)));
  }finally{await p.close()}
 }
 fs.writeFileSync(path.join(__dirname,'browser-results.json'),JSON.stringify({browser:b.version(),checks,cases},null,2)+'\n');
 }finally{await b.close();server.close()}
})().catch(err=>{console.error(err);server.close();process.exitCode=1;});
