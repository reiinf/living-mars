const http=require('node:http'),fs=require('node:fs'),path=require('node:path');
const assert=require('node:assert/strict'),{chromium}=require('playwright');
const base=path.resolve(process.argv[2]),candidate=path.resolve(process.argv[3]),cache1=path.resolve(process.argv[4]),cache2=path.resolve(process.argv[5]),out=process.argv[6];
const type={'.html':'text/html','.js':'text/javascript','.css':'text/css','.json':'application/json','.jpg':'image/jpeg','.svg':'image/svg+xml','.webp':'image/webp','.bin':'application/octet-stream','.png':'image/png'};
const server=http.createServer((req,res)=>{
 const [,mode,...parts]=new URL(req.url,'http://127.0.0.1').pathname.split('/');const rel=parts.join('/')||'index.html';
 const root=mode.startsWith('base')?base:candidate,cp=mode.endsWith('1000')?cache1:cache2;
 const isCache=rel.startsWith('data/checkpoints/'),dir=isCache?cp:root,p=path.resolve(dir,isCache?rel.slice('data/checkpoints/'.length):rel);
 try{if(!p.startsWith(dir+path.sep)||!type[path.extname(p)]||!fs.statSync(p).isFile())throw Error('not found');res.writeHead(200,{'Content-Type':type[path.extname(p)],'Cache-Control':'no-store'});res.end(fs.readFileSync(p));}
 catch{res.writeHead(404).end();}
});
(async()=>{
 const spec=JSON.parse(fs.readFileSync(path.join(candidate,'data/world.json'))),epoch=Date.parse(spec.epoch),clock=JSON.parse(fs.readFileSync(path.join(candidate,'data/observation-clock.json')));assert.equal(clock.changes.length,0);
 await new Promise(r=>server.listen(0,'127.0.0.1',r));const origin='http://127.0.0.1:'+server.address().port;
 const b=await chromium.launch({executablePath:process.env.Q21_CHROMIUM||'/tmp/q21-chrome/chrome-headless-shell-linux64/chrome-headless-shell',args:['--no-sandbox','--disable-dev-shm-usage']});
 const result={browser:b.version(),network:{latencyMs:80,downloadBytesPerSec:250000,uploadBytesPerSec:125000},results:[]};
 try{for(const age of [1000,36525])for(const kind of ['base','candidate']){
  const page=await b.newPage({viewport:{width:1366,height:900},reducedMotion:'reduce'}),cdp=await page.context().newCDPSession(page),errors=[];
  await cdp.send('Network.enable');await cdp.send('Network.emulateNetworkConditions',{offline:false,latency:80,downloadThroughput:250000,uploadThroughput:125000,connectionType:'cellular4g'});
  const utc=epoch+age*86400000/clock.initialRate;
  await page.addInitScript(ts=>{Date.now=()=>ts;window.longTasks=[];window.maxBeat=0;let last=performance.now();
   setInterval(()=>{let now=performance.now();window.maxBeat=Math.max(window.maxBeat,now-last);last=now},50);
   new PerformanceObserver(x=>window.longTasks.push(...x.getEntries().map(e=>e.duration))).observe({type:'longtask',buffered:true});
   const obs=new MutationObserver(()=>{const e=document.getElementById('day-label');if(e&&e.textContent!=='ДЕНЬ 01'&&window.telemetryMs===undefined)window.telemetryMs=performance.now();});obs.observe(document,{subtree:true,childList:true,characterData:true});
  },utc);
  page.on('pageerror',e=>errors.push(String(e)));await page.route('**/*',r=>r.request().url().startsWith(origin+'/')?r.continue():r.abort());
  const t0=performance.now();await page.goto(origin+'/'+kind+'-'+age+'/',{waitUntil:'domcontentloaded'});await page.waitForFunction(()=>['true','limited'].includes(document.documentElement.dataset.ready),null,{timeout:60000});
  const t1=performance.now(),v=await page.evaluate(()=>({mode:document.documentElement.dataset.checkpointMode??'baseline',day:document.getElementById('day-label').textContent,pressure:document.getElementById('pressure').textContent,temp:document.getElementById('temperature').textContent,telemetryMs:window.telemetryMs??null,longestTask:Math.max(...window.longTasks,0),maxBeat:window.maxBeat,ready:document.documentElement.dataset.ready,hits:document.documentElement.dataset.checkpointHits??null}));
  assert.equal(Number(v.day.match(/\d+/)[0]),age+1);assert.deepEqual(errors,[]);if(kind==='candidate')assert.equal(v.mode,'static');
  const row={age,kind,readyMs:t1-t0,...v};result.results.push(row);console.log(JSON.stringify(row));await page.close();
 }
 for(const age of [1000,36525]){const [a,b]=result.results.filter(r=>r.age===age);assert.equal(a.pressure,b.pressure);assert.equal(a.temp,b.temp);}
 fs.writeFileSync(out,JSON.stringify(result,null,2)+'\n');
 }finally{await b.close();server.close()}
})().catch(e=>{console.error(e);server.close();process.exitCode=1;});
