// Real Chromium, full page with the actual production UI and synthetic observer
// ages; generated checkpoints stay in this process only, never repository data.
const assert=require('node:assert/strict'),http=require('node:http'),fs=require('node:fs'),path=require('node:path');
const {createHash}=require('node:crypto'),{chromium}=require('playwright');
const root=path.resolve(__dirname,'..'),baseline=process.env.Q21_BASELINE_ROOT||path.resolve(root,'../mars-live-q20');
const bytes=b=>Buffer.isBuffer(b)?b:Buffer.from(b),hash=b=>createHash('sha256').update(bytes(b)).digest('hex');
const spec=JSON.parse(fs.readFileSync(path.join(root,'data/world.json'))),policy=JSON.parse(fs.readFileSync(path.join(root,'data/observation-clock.json'))),epoch=Date.parse(spec.epoch),DAY=86400000;
const files={'.html':'text/html','.js':'application/javascript','.css':'text/css','.json':'application/json','.jpg':'image/jpeg','.webp':'image/webp','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const synth=new Map(),traffic=new Map();let listening;
const server=http.createServer((req,res)=>{
 const [,mode,...p]=new URL(req.url,'http://127.0.0.1').pathname.split('/');const name=p.join('/')||'index.html';
 const m=mode.split('-').at(-1),fixture=synth.get(Number(m));
 try{
  let b;
  if(name.startsWith('data/checkpoints/')){
   if(mode.startsWith('baseline')||mode.startsWith('missing')||!fixture)throw Error('missing');
   b=fixture.get(name);
   if(name.endsWith('index.json')&&mode.startsWith('wrong')){
    const i=JSON.parse(b);i.mathSha256='0'.repeat(64);b=bytes(JSON.stringify(i));
   }
   if(name.includes('/shards/')&&mode.startsWith('corrupt'))b=bytes('corrupt');
   if(!b)throw Error('not found');
  }else{
   const dir=mode.startsWith('baseline')?baseline:root,fp=path.resolve(dir,name);
   if(!fp.startsWith(dir+path.sep)||name.includes('..')||!files[path.extname(fp)])throw Error('not found');
   b=fs.readFileSync(fp);
  }
  const stat=traffic.get(mode)||{all:0,shards:0,index:0,requests:0};
  stat.all+=b.length;stat.requests++;
  if(name.includes('/shards/'))stat.shards+=b.length;if(name.endsWith('/index.json')&&name.includes('checkpoints'))stat.index+=b.length;
  traffic.set(mode,stat);
  res.writeHead(200,{'Content-Type':files[path.extname(name)],'Cache-Control':'no-store'});res.end(b);
 }catch{res.writeHead(404).end();}
});
(async()=>{
 const {CHECKPOINT_SCHEMA,CHECKPOINT_ENGINE_PATHS,CHECKPOINT_CAP,CHECKPOINT_STRIDE}=await import('../src/checkpoint-schema.js');
 const {createObservationClock}=await import('../src/observation-clock.js'),clock=createObservationClock(epoch,policy);
 await new Promise(r=>server.listen(0,'127.0.0.1',r));listening='http://127.0.0.1:'+server.address().port+'/';
 const browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE||undefined,headless:true,args:['--no-sandbox','--disable-dev-shm-usage']});
 try{
  const producer=await browser.newPage();await producer.goto(listening+'generator-0/data/world.json');
  const generated=await producer.evaluate(async({spec,cap,stride})=>{
   const {createWorld,DAY}=await import('./../src/world.js'),{mathFingerprintInput}=await import('./../src/checkpoint-schema.js');
   const w=createWorld(spec),map={};for(let d=0;d<=cap;d+=stride)map[d]=JSON.stringify(w.checkpoint(d));
   for(const d of [1000,cap])map[d]=JSON.stringify(w.checkpoint(d));
   return {probe:mathFingerprintInput(spec),map};
  },{spec,cap:CHECKPOINT_CAP,stride:CHECKPOINT_STRIDE});
  await producer.close();
  const engineFiles=CHECKPOINT_ENGINE_PATHS.map(p=>[p,hash(fs.readFileSync(path.join(root,p)))]);
  for(const d of [1000,CHECKPOINT_CAP]){
   const fixture=new Map(),days=[];for(let i=0;i<=d;i+=CHECKPOINT_STRIDE)days.push(i);if(days.at(-1)!==d)days.push(d);
   const shards=days.map(day=>{const b=bytes(generated.map[day]),sha256=hash(b),href=`shards/${day}-${sha256}.json`;fixture.set('data/checkpoints/'+href,b);return{day,href,sha256,bytes:b.length};});
   fixture.set('data/checkpoints/index.json',bytes(JSON.stringify({schema:CHECKPOINT_SCHEMA,
    worldSha256:hash(fs.readFileSync(path.join(root,'data/world.json'))),clockSha256:hash(fs.readFileSync(path.join(root,'data/observation-clock.json'))),
    engineSha256:hash(JSON.stringify(engineFiles)),mathSha256:hash(generated.probe),engineFiles,
    lastCompletedDay:d,generatedUtc:new Date(clock.firstUtc(epoch+d*DAY)).toISOString(),coverageCapDay:CHECKPOINT_CAP,strideDays:CHECKPOINT_STRIDE,shards})));
   synth.set(d,fixture);
  }
  const results=[];
  async function visit(kind,age){
   const mode=kind+'-'+age,page=await browser.newPage({viewport:{width:1440,height:900},reducedMotion:'reduce'}),errors=[];
   const now=clock.firstUtc(epoch+Math.min(CHECKPOINT_CAP,age+.125)*DAY);
   await page.addInitScript(ts=>{window.q21Utc=ts;Date.now=()=>window.q21Utc;},now);
   page.on('pageerror',e=>errors.push(String(e)));
   const start=performance.now();await page.goto(listening+mode+'/',{waitUntil:'domcontentloaded'});
   await page.waitForSelector('html[data-ready=true],html[data-ready=limited]',{timeout:120000});
   const elapsedMs=performance.now()-start;
   const info=await page.evaluate(()=>({mode:document.documentElement.dataset.checkpointMode??'baseline',replayed:Number(document.documentElement.dataset.checkpointReplayed)||null,
    frames:Number(document.documentElement.dataset.checkpointFrames)||null,hits:Number(document.documentElement.dataset.checkpointHits)||0,
    ready:document.documentElement.dataset.ready,day:document.querySelector('#day-label').textContent,pressure:document.querySelector('#pressure').textContent,
    utc:document.querySelector('#archive-time').dateTime,preview:document.querySelector('#interval-preview').textContent,water:document.querySelector('#water').textContent,
    keys:[...document.querySelectorAll('#entries li')].map(e=>e.dataset.journalKey)}));
   const cdp=await page.context().newCDPSession(page);await cdp.send('HeapProfiler.collectGarbage');const heap=await cdp.send('Runtime.getHeapUsage');
   const stat={...info,pageMs:Math.round(elapsedMs),heapBytes:heap.usedSize,...traffic.get(mode)};
   if(kind==='cached'){
    assert.equal(info.mode,'static','runtime must agree with producer');assert(info.hits>0&&info.replayed<256&&info.frames<385,JSON.stringify(info));
    // Compare *entire* sample objects and interval reports, including subdaily
    // phase mass, oxygen carry and note cutoffs, inside this exact same browser.
    const raw=await page.evaluate(async({spec,policy,age})=>{
      const {createWorld,DAY}=await import('./src/world.js'),{createCheckpointWorld}=await import('./src/checkpoint-cache.js');
      const {createObservationClock}=await import('./src/observation-clock.js'),{createIntervalObserver}=await import('./src/observation-window.js');
      const [worldBytes,clockBytes]=await Promise.all(['./data/world.json','./data/observation-clock.json'].map(async p=>new Uint8Array(await(await fetch(p)).arrayBuffer())));
      const truth=createWorld(spec),c=createObservationClock(truth.epoch,policy),cached=await createCheckpointWorld({spec,clockPolicy:policy,worldBytes,clockBytes});
      const a=createIntervalObserver(truth,c),b=createIntervalObserver(cached,c);let samples=0,intervals=0;
      const ds=[Math.min(age,36525),0,1.25,127.9999,128,128.125,896.375,250.123456,42,70,Math.min(age-.25,36525)];
      for(const d of ds){
       const ms=truth.epoch+d*DAY,head=c.modelAtUtc(Date.now()),ranges=[[Math.max(truth.epoch,ms-64*DAY),ms],[head,head]];
       await cached.prepare(ranges);cached.pin(ranges);
       if(JSON.stringify(truth.sample(ms))!==JSON.stringify(cached.sample(ms)))throw Error('raw state mismatch '+d);
       ++samples;
       if(JSON.stringify(a(ms,Date.now()))!==JSON.stringify(b(ms,Date.now())))throw Error('24h interval mismatch '+d);
       ++intervals;
      }
      return {samples,intervals,mode:cached.cacheStats.mode};
    },{spec,policy,age});
    assert.equal(raw.mode,'static');stat.exactSamples=raw.samples;stat.exactIntervals=raw.intervals;
    // Scrub out of order across sparse boundaries and to exact fractional
    // endpoints; no fixed UI sleeps. Observe actual rendered time and journal.
    const expected=await page.evaluate(async({spec,age})=>{
      const {createWorld,DAY}=await import('./src/world.js'),w=createWorld(spec);
      return [250.375,1,128,127.999,0,Math.min(age,36525)].map(d=>{const ms=w.epoch+Math.round(d*DAY),s=w.sample(ms);return{ms,d,pressure:s.pressure,wet:s.wet,notes:s.notes.map(n=>n.key)}});
    },{spec,age});
    for(const target of expected){
     const ms=target.ms,sec=Math.floor((ms-epoch)/1000);
     await page.locator('#archive-range').evaluate((e,s)=>{e.value=String(s);e.dispatchEvent(new Event('input',{bubbles:true}));},sec);
     const displayMs=epoch+sec*1000;
     await page.waitForFunction(t=>Number(document.querySelector('#archive-time').dataset.modelMs)===t,displayMs,{timeout:30000});
     const raw=await page.locator('#pressure').innerText();assert(Math.abs(Number(raw.replace(/[\s\u00a0]/g,'').replace(',','.'))-target.pressure)<0.00052);
    }
    await page.locator('#archive-now').click();await page.waitForFunction(()=>document.querySelector('#mode-label').textContent==='СЕЙЧАС');
    await page.locator('#compare-shortcut').click();await page.locator('#compare-a-capture').click();await page.locator('#compare-b-capture').click();await page.locator('#compare-swap').click();
    // Two quick navigations: an old pending shard read cannot paint over a new click.
    await page.evaluate(()=>{const e=document.querySelector('#archive-range');e.value='20908800';e.dispatchEvent(new Event('input',{bubbles:true}));document.querySelector('#origin').click()});
    await page.waitForFunction(e=>document.querySelector('#mode-label').textContent==='АРХИВ'&&Number(document.querySelector('#archive-time').dataset.modelMs)===e,epoch);
    assert.deepEqual(errors,[]);
   }
   if(kind==='wrong'||kind==='missing')assert.equal(info.mode,'local');
   if(kind==='corrupt')assert.equal(info.mode,'static');
   assert.deepEqual(errors,[]);
   await page.close();return stat;
  }
  for(const age of [1000,CHECKPOINT_CAP]){
   const a=await visit('baseline',age),b=await visit('cached',age);
   for(const k of ['day','pressure','utc','water','preview','keys'])assert.deepEqual(a[k],b[k],k);
   results.push({age,baseline:a,cached:b,assetTotal:[...synth.get(age).values()].reduce((n,b)=>n+b.length,0)});
  }
  for(const kind of ['wrong','missing','corrupt']){const t=await visit(kind,1000);for(const k of ['day','pressure','utc','water','preview','keys'])assert.deepEqual(t[k],results[0].baseline[k],k);results.push({kind,...t});}
  console.log(JSON.stringify({browserVersion:browser.version(),results},null,2));
 }finally{await browser.close();server.close();}
})().catch(e=>{console.error(e);server.close();process.exitCode=1;});
