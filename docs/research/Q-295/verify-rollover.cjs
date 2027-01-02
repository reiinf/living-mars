/** Two actual full editions, real Q295 viewer entry. Server HTTP no-store
 * even for pool: distinguish explicit verified CacheStorage from HTTP
 * cache/revalidation and worker decoding. */
const fs=require('fs'),z=require('zlib'),path=require('path'),crypto=require('crypto'),assert=require('assert/strict'),{chromium}=require('playwright'),{serve}=require('./serve-test.cjs');
const [site,oldDir,newDir,overlapPath,out,exe]=process.argv.slice(2),read=d=>({t:JSON.parse(fs.readFileSync(d+'/transport.json')),rows:JSON.parse(z.gunzipSync(fs.readFileSync(d+'/rows.json.gz'))),p:JSON.parse(fs.readFileSync(d+'/pointer.json'))}),A=read(oldDir),B=read(newDir),O=JSON.parse(fs.readFileSync(overlapPath)),epoch=A.rows[0].ms,DAY=86400000;
let checks=0;const eq=(a,b,m)=>{assert.deepEqual(a,b,m);checks++},ok=(a,m)=>{assert.ok(a,m);checks++},sha=x=>crypto.createHash('sha256').update(JSON.stringify(x)).digest('hex');
const rowsA=new Map(A.rows.map(r=>[r.ms,r])),rowsB=new Map(B.rows.map(r=>[r.ms,r])),poolNames=r=>r.filter(x=>x.path.includes('/Q-295/pool/')).map(x=>path.basename(x.path)),floor=(rows,t)=>rows.filter(r=>r.utc<=t).at(-1);
async function outer(p){return p.evaluate(()=>window.q295Control.stats())}
async function snap(p){return p.evaluate(async()=>{const el=document.querySelector('iframe:not(.candidate)'),w=el.contentWindow,d=w.document.documentElement.dataset,ms=+d.staticFrame,utc=+d.staticUtc,x=await w.q266Resident.exactRow(ms,utc);return{ms,utc,mode:d.staticMode,ready:d.ready,values:['temperature','pressure','water','life','oxygen','interval-preview'].map(id=>w.document.getElementById(id).textContent),row:x,stats:w.q266Resident.stats(),scroll:[w.scrollX,w.scrollY],status:w.document.getElementById('static-status').textContent}})}
async function waitActive(p,release){await p.waitForFunction(r=>window.q295Control?.stats().active?.release===r,release,{timeout:60000})}
async function waitIdle(p){await p.waitForFunction(()=>window.q295Control&&!window.q295Control.stats().busy,null,{timeout:60000})}
async function historyReady(p){await p.waitForFunction(()=>document.querySelector('iframe:not(.candidate)')?.contentWindow?.q266Resident?.stats().historyReady,null,{timeout:60000})}
async function selectDay(p,day){const f=p.frameLocator('iframe:not(.candidate)');await f.locator('#archive-day').fill(String(day));await f.locator('#archive-day').press('Enter');await p.waitForFunction(ms=>+document.querySelector('iframe:not(.candidate)').contentDocument.documentElement.dataset.staticFrame===ms,epoch+(day-1)*DAY,{timeout:10000})}
async function selectExact(p,r){const f=p.frameLocator('iframe:not(.candidate)');await f.locator('#archive-range').evaluate((el,v)=>{el.value=String(v);el.dispatchEvent(new Event('input',{bubbles:true}))},Math.floor((r.ms-epoch)/1000));await p.waitForFunction(ms=>+document.querySelector('iframe:not(.candidate)').contentDocument.documentElement.dataset.staticFrame===ms,r.ms,{timeout:10000})}
async function clicked(p){await p.locator('#check').click();await p.waitForFunction(()=>window.q295Control.stats().busy,null,{timeout:10000}).catch(()=>{});await waitIdle(p)}
function currentHash(s,rows){const x=rows.get(s.ms);ok(x,'exact frame present');eq(s.utc,x.utc);eq(sha(s.row),x.sha256,'whole projected row hash');eq(s.row.modelMs,s.ms);eq(s.row.utcMs,s.utc)}
(async()=>{const server=await serve(site),b=await chromium.launch({executablePath:exe,headless:true,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});const cases=[];try{
 async function open(w,t,poll=false){server.setActive(A.p);server.corrupt(null);server.release();const context=await b.newContext({viewport:{width:w,height:820},deviceScaleFactor:1}),p=await context.newPage(),bad=[];p.on('pageerror',e=>bad.push(String(e)));await context.addInitScript(({t,poll})=>{Date.now=()=>t;if(poll&&location.pathname.includes('/Q-295/view/')){const native=window.setInterval.bind(window);window.setInterval=(cb,ms,...a)=>native(cb,ms===60000?1000:ms,...a)}},{t,poll});await p.goto(server.url,{waitUntil:'domcontentloaded'});await waitActive(p,A.p.release);return {p,context,bad}}
 // Archive exact across successful rollover, with old visible while new boot held.
 {
 const c0=checks,t=Date.parse('2027-01-03T05:10:00Z'),startReq=server.requests.length,{p,context,bad}=await open(1360,t);await historyReady(p);await selectDay(p,100);
 const old=await snap(p);eq(old.mode,'archive');currentHash(old,rowsA);const before=server.requests.length,oldNames=new Set(poolNames(server.requests.slice(startReq,before)));
 // All common older loaded packets should be in verified browser storage.
 const sharedLoaded=O.sharedFiles.filter(f=>oldNames.has(f));ok(sharedLoaded.length>0);
 server.setActive(B.p);server.hold(B.t.boot.file);await p.locator('#check').click();await p.waitForFunction(()=>window.q295Control.stats().frames===2&&!!document.querySelector('iframe.candidate'));eq((await outer(p)).active.release,A.p.release);eq((await snap(p)).row,old.row);ok(await p.locator('iframe:not(.candidate)').isVisible());eq(await p.locator('iframe.candidate').count(),1);
 server.release();await waitIdle(p);const st=await outer(p);if(st.active?.release!==B.p.release)throw Error('archive rollover failed: '+JSON.stringify(st));eq(st.frames,1);eq(st.swaps,1);const after=await snap(p);eq(after.ms,old.ms);eq(after.utc,old.utc);eq(after.mode,'archive');eq(after.values,old.values);eq(after.row,old.row);currentHash(after,rowsB);
 await historyReady(p);const full=await snap(p),network=poolNames(server.requests.slice(before)),repeated=network.filter(f=>sharedLoaded.includes(f));eq(repeated,[],'no repeated HTTP for previously loaded unchanged groups');
 const worker=full.stats.worker;ok(worker.cacheHits>=sharedLoaded.length-1,'explicit cache hits');ok(worker.packetDecodes>worker.networkRequests-worker.dailyShards-1,'cached packets are still decoded/verified');eq(worker.networkRequests,network.length,'worker HTTP count equals server observations');ok(worker.cacheBytes>0);
 // Duplicate pointer is checked, not reloaded.
 const n=server.requests.length;await clicked(p);eq(poolNames(server.requests.slice(n)),[]);eq((await outer(p)).swaps,1);
 // Stale and incompatible pointer keep exact current archive.
 server.setActive(A.p);await clicked(p);eq((await outer(p)).active.release,B.p.release);ok((await outer(p)).lastError.includes('старое'));
 server.setActive({...B.p,identity:'0'.repeat(64)});await clicked(p);eq((await outer(p)).active.release,B.p.release);ok((await outer(p)).lastError.includes('Несовместимое'));eq((await snap(p)).row,old.row);
 eq(bad,[]);cases.push({case:'archive-exact-cache',checks:checks-c0,old:{ms:old.ms,utc:old.utc,hash:sha(old.row)},new:{ms:after.ms,utc:after.utc,hash:sha(after.row)},sharedLoaded:sharedLoaded.length,sharedNetworkRepeats:repeated.length,serverNetworkPackets:network.length,worker,outer:await outer(p)});console.log(JSON.stringify(cases.at(-1),null,2));await context.close()
 }
 // A removed fine minute cannot silently become the closest older daily row.
 {
 const c0=checks,t=Date.parse('2027-01-03T05:10:00Z'),{p,context,bad}=await open(390,t);await historyReady(p);const missing=O.removedExample;await selectExact(p,missing);const old=await snap(p);eq(old.ms,missing.ms);currentHash(old,rowsA);eq(rowsB.has(old.ms),false);
 server.setActive(B.p);await clicked(p);const st=await outer(p);eq(st.active.release,A.p.release);eq(st.frames,1);ok(st.lastError.includes('Точная архивная запись не входит'));eq((await snap(p)).row,old.row);
 // Explicit user seek to retained daily coordinate enables retry.
 await selectDay(p,100);const retained=await snap(p);await clicked(p);const after=await snap(p);eq((await outer(p)).active.release,B.p.release);eq(after.row,retained.row);currentHash(after,rowsB);eq(bad,[]);cases.push({case:'aged-out-minute-refused-then-exact-retry',checks:checks-c0,missing,retained:{ms:after.ms,utc:after.utc,hash:sha(after.row)},outer:await outer(p)});console.log(JSON.stringify(cases.at(-1),null,2));await context.close()
 }
 // Expired old live stays visible upon new corrupted boot; retry takes
 // actual new current, not old last. Timer callback is test-accelerated
 // from its normal 60 s to 1 s only in this wrapper page.
 {
 const c0=checks,t=A.t.end+3600000,{p,context,bad}=await open(320,t,true);const old=await snap(p);eq(old.mode,'live');eq(old.utc,A.t.end);ok(old.status.includes('последняя доступная запись'));currentHash(old,rowsA);
 server.corrupt(B.t.boot.file);server.setActive(B.p);
 await p.waitForFunction(()=>window.q295Control.stats().failures>0,null,{timeout:30000});const st=await outer(p);eq(st.active.release,A.p.release);ok(st.polls>0);eq((await snap(p)).row,old.row);server.corrupt(null);
 await waitActive(p,B.p.release);await waitIdle(p);const after=await snap(p),expected=floor(B.rows,t);eq(after.mode,'live');eq(after.ms,expected.ms);eq(after.utc,expected.utc);ok(after.utc>old.utc);currentHash(after,rowsB);eq((await outer(p)).frames,1);ok((await outer(p)).polls>=2);eq(bad,[]);
 cases.push({case:'expired-live-auto-corrupt-retry',checks:checks-c0,old:{ms:old.ms,utc:old.utc,hash:sha(old.row)},next:{ms:after.ms,utc:after.utc,hash:sha(after.row)},outer:await outer(p),worker:after.stats.worker,normalPollMs:60000,testPollMs:1000});console.log(JSON.stringify(cases.at(-1),null,2));await context.close()
 }
 eq(server.requests.filter(r=>/\/src\/(world|hydrology|simulation|atmosphere|climate)\.js$/.test(r.path)),[]);eq(server.errors,[]);fs.writeFileSync(out,JSON.stringify({status:'PASS',checks,cases,serverRequests:server.requests.length,cssSha:A.t.cssSha256??null},null,2));console.log(JSON.stringify({checks},null,2))
 }finally{await b.close();server.close()}})().catch(e=>{console.error(e);process.exitCode=1});
