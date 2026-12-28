const {readFileSync:read,statSync,writeFileSync:write}=require('node:fs');
const http=require('node:http');
const {join,resolve,extname,sep}=require('node:path');
const assert=require('node:assert/strict');
const {chromium}=require('playwright');
const {performance}=require('node:perf_hooks');
const root=resolve(process.argv[2]||'mars-live-q20');
const output=process.argv[3]||null;
const chrome=process.env.Q21_CHROMIUM||'/tmp/q21-chrome/chrome-headless-shell-linux64/chrome-headless-shell';
const types={'.html':'text/html','.js':'text/javascript','.css':'text/css','.json':'application/json','.jpg':'image/jpeg','.svg':'image/svg+xml','.webp':'image/webp','.bin':'application/octet-stream','.png':'image/png'};
const server=http.createServer((req,res)=>{
 let path;try{path=decodeURIComponent(new URL(req.url,'http://localhost').pathname);}catch{return res.writeHead(400).end();}
 if(!path.startsWith('/living-mars/'))return res.writeHead(404).end();
 const part=path.slice('/living-mars/'.length)||'index.html';
 const file=resolve(root,part);if(!file.startsWith(root+sep)||!types[extname(file)]||part.split('/').some(s=>s.startsWith('.')))return res.writeHead(404).end();
 try{if(!statSync(file).isFile())return res.writeHead(404).end();res.writeHead(200,{'Content-Type':types[extname(file)],'Cache-Control':'no-store'});res.end(read(file));}
 catch{res.writeHead(404).end();}
});
async function launch(){return await chromium.launch({executablePath:chrome,headless:true,args:['--no-sandbox','--disable-dev-shm-usage']});}
async function browserFixture(page){
 return await page.evaluate(async()=>{
  const [{createWorld,DAY},{createObservationClock},{createIntervalObserver},{compareObservations},{createKnownJournal},{createSurfaceHistory}]=await Promise.all(
   ['world','observation-clock','observation-window','comparison','journal-navigation','surface-observer'].map(x=>import('/living-mars/src/'+x+'.js')));
  const spec=await (await fetch('/living-mars/data/world.json')).json(),clk=await(await fetch('/living-mars/data/observation-clock.json')).json();
  const hash=async o=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',new TextEncoder().encode(JSON.stringify(o,(_key,v)=>v===undefined?'[undefined]':typeof v==='number'&&!Number.isFinite(v)?'['+v+']':Object.is(v,-0)?'[-0]':v))))).map(x=>x.toString(16).padStart(2,'0')).join('');
  const world=createWorld(spec),epoch=world.epoch,clock=createObservationClock(epoch,clk),ms=d=>epoch+d*DAY;
  const days=[36525,0,-1,.00001,1/86400000,.375,1-1/86400000,1,1.25,43,43.25,44,47,63.125,64,127-1/86400000,127,127.5,128-1/86400000,128,128+1/86400000,128.5,129,179,255,255.375,256,256.75,365.5,384,1000,1000.27,1023,1024,1024.5,1585,36520.75,36524,36524.999,36526];
  let rng=0x10002000;for(let i=0;i<96;i++){rng=(Math.imul(rng,1664525)+1013904223)>>>0;days.push(Math.floor(36525*rng/2**32)*.99991+i/100);}
  const t0=performance.now(),far=world.sample(ms(36525)),t1=performance.now(),journal=createKnownJournal(world),interval=createIntervalObserver(world,clock),surface=createSurfaceHistory(world);
  const out={head:'480cb8af97021f72783ec83c651c8dc3b34334a1',input:[await hash(spec),await hash(clk)],samples:{},intervals:{},surface:{},comparisons:{},notes:{}};
  for(const d of days){const x=world.sample(ms(d));if(x.notes.some(n=>n.day>x.day)||x.living!==0)throw Error('future event/life');out.samples[d]=await hash(x);}
  for(const day of [0,.5,20,128,128.75,256.125,365,1000.125,36525]){const t=ms(day),x=world.sample(t),y=world.sample(epoch);
   out.intervals[day]=await hash(interval(t,clock.firstUtc(t),{selectedSnapshot:x}));out.surface[day]=await hash([0,1,2].map(i=>surface(t,x,i)));
   out.comparisons[day]=await hash(compareObservations(y,epoch,x,clock.asOfUtc(t)));out.notes[day]=await hash(journal(t,x));}
  out.farMilestones=far.notes.map(n=>[n.day,n.key]);
  return {fixture:out,coldMathMs:t1-t0,totalMathMs:performance.now()-t0,heap:performance.memory?.usedJSHeapSize??null,ua:navigator.userAgent};
 });
}
async function main(){
 await new Promise(r=>server.listen(0,'127.0.0.1',r));const origin='http://127.0.0.1:'+server.address().port,url=origin+'/living-mars/';
 const b=await launch();
 try{
  // Use same public asset paths; blank initial document avoids competing page render when comparing pure engine.
  const blank=await b.newPage();await blank.route(url,r=>r.fulfill({status:200,body:'<!doctype html><meta charset=utf-8>',contentType:'text/html'}));await blank.goto(url);
  const result=await browserFixture(blank);await blank.close();
  const node=JSON.parse(read(join(__dirname,'baseline-viii.json'),'utf8'));
  const cross={};for(const k of ['samples','intervals','surface','comparisons','notes']){const all=Object.keys(node[k]);cross[k]={match:all.filter(d=>node[k][d]===result.fixture[k][d]).length,total:all.length,firstMismatch:all.find(d=>node[k][d]!==result.fixture[k][d])??null};}
  assert.deepEqual(result.fixture.farMilestones,node.farMilestones);
  console.log(JSON.stringify({cross,coldMathMs:result.coldMathMs,heap:result.heap,ua:result.ua},null,2));
  if(output)write(output,JSON.stringify({...result,cross},null,2)+'\n');
  if(process.env.Q21_BROWSER_ONLY==='1')return;
  const spec=JSON.parse(read(join(root,'data/world.json'))),epoch=Date.parse(spec.epoch),clock=JSON.parse(read(join(root,'data/observation-clock.json')));
  assert.equal(clock.changes.length,0);
  for(const d of [1000,36525]){
   const page=await b.newPage({viewport:{width:1366,height:900},reducedMotion:'reduce'}),errors=[],requests=[];
   await page.route('**/*',r=>r.request().url().startsWith(origin+'/')?r.continue():r.abort());
   const now=epoch+Math.ceil(d*86400000/clock.initialRate);
   await page.addInitScript(now=>{Date.now=()=>now;window._auditTasks=[];window._auditBeat=[];new PerformanceObserver(list=>{for(const t of list.getEntries())window._auditTasks.push(+t.duration.toFixed(2));}).observe({type:'longtask',buffered:true});let prev=performance.now();setInterval(()=>{let n=performance.now();window._auditBeat.push(n-prev);prev=n;},50);},now);
   page.on('pageerror',e=>errors.push(String(e)));page.on('response',r=>requests.push([r.status(),r.url().slice(origin.length)]));
   const t0=performance.now();await page.goto(url,{waitUntil:'domcontentloaded'});await page.waitForFunction(()=>['true','limited'].includes(document.documentElement.dataset.ready),null,{timeout:60000});
   const t1=performance.now();const initial=await page.evaluate(()=>({day:document.getElementById('day-label').textContent,temp:document.getElementById('temperature').textContent,pressure:document.getElementById('pressure').textContent,
     notes:[...document.querySelectorAll('#entries li[data-journal-key]')].map(e=>e.dataset.journalKey),tasks:window._auditTasks.slice(),maxHeartbeat:Math.max(...window._auditBeat),renderState:document.documentElement.dataset.ready}));
   assert.equal(Number(initial.day.match(/\d+/)[0]),d+1);
   console.log(JSON.stringify({age:d,coldPageMs:t1-t0,...initial,errors,requests:requests.length},null,2));
   await page.close();
  }
 }finally{await b.close();server.close();}
}
main().catch(e=>{console.error(e);server.close();process.exitCode=1;});
