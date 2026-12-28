const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const http=require('node:http');
const {chromium}=require('playwright');
const root=path.resolve(process.argv[2]||'mars-q21-browser');
const cache=path.resolve(process.argv[3]||'mars-q21-audit-cap');
const output=process.argv[4]||null;
const chrome=process.env.Q21_CHROMIUM||'/tmp/q21-chrome/chrome-headless-shell-linux64/chrome-headless-shell';
const types={'.html':'text/html','.js':'text/javascript','.json':'application/json','.css':'text/css','.jpg':'image/jpeg','.svg':'image/svg+xml','.webp':'image/webp','.bin':'application/octet-stream','.png':'image/png'};
const server=http.createServer((req,res)=>{
 let u;try{u=decodeURIComponent(new URL(req.url,'http://localhost').pathname);}catch{return res.writeHead(400).end();}
 if(u==='/blank')return res.writeHead(200,{'Content-Type':'text/html'}).end('<!doctype html><meta charset=utf-8>');
 if(!u.startsWith('/living-mars/'))return res.writeHead(404).end();
 const rel=u.slice(13)||'index.html',isCache=rel.startsWith('data/checkpoints/'),base=isCache?cache:root,p=path.resolve(base,isCache?rel.slice('data/checkpoints/'.length):rel);
 if(!p.startsWith(base+path.sep)||!types[path.extname(p)]||rel.split('/').some(s=>s.startsWith('.')))return res.writeHead(404).end();
 try{if(!fs.statSync(p).isFile())throw Error('not file');res.writeHead(200,{'Content-Type':types[path.extname(p)],'Cache-Control':'no-store'});res.end(fs.readFileSync(p));}
 catch{res.writeHead(404).end();}
});
async function main(){
 await new Promise(r=>server.listen(0,'127.0.0.1',r));const origin='http://127.0.0.1:'+server.address().port;
 const browser=await chromium.launch({executablePath:chrome,args:['--no-sandbox','--disable-dev-shm-usage']});
 try{
  const result={browser:browser.version(),modes:{}},baseline=JSON.parse(fs.readFileSync(path.join(__dirname,'baseline-chromium.json'))).fixture;
  for(const mode of ['static','missing','runtime-mismatch','corrupt-shard']){
   const p=await browser.newPage();await p.goto(origin+'/blank');
   result.modes[mode]=await p.evaluate(async({mode,baseline})=>{
    const [{createWorld,DAY},{createObservationClock},{createCheckpointWorld},{createIntervalObserver},{createKnownJournal},{createSurfaceHistory},{compareObservations}]=await Promise.all(
     ['world','observation-clock','checkpoint-cache','observation-window','journal-navigation','surface-observer','comparison'].map(x=>import('/living-mars/src/'+x+'.js')));
    const [worldBytes,clockBytes]=await Promise.all(['world','observation-clock'].map(x=>fetch('/living-mars/data/'+x+'.json').then(r=>r.arrayBuffer()).then(b=>new Uint8Array(b))));
    const decode=x=>JSON.parse(new TextDecoder().decode(x)),spec=decode(worldBytes),clockPolicy=decode(clockBytes),world=createWorld(spec),epoch=world.epoch,clock=createObservationClock(epoch,clockPolicy),ms=d=>epoch+d*DAY;
    let now=clock.firstUtc(ms(36525)),requests=0;
    const fetcher=async(url,opt)=>{
     requests++;const p=new URL(url).pathname;
     if(mode==='missing'&&p.endsWith('/checkpoints/index.json'))return new Response('',{status:404});
     if(mode==='runtime-mismatch'&&p.endsWith('/checkpoints/index.json')){const r=await fetch(url,opt),x=await r.json();x.mathSha256='0'.repeat(64);return new Response(JSON.stringify(x));}
     if(mode==='corrupt-shard'&&p.includes('/shards/')&&p.includes('/896-'))return new Response('damaged',{status:200});
     return fetch(url,opt);
    };
    const t0=performance.now(),w=await createCheckpointWorld({spec,worldBytes,clockPolicy,clockBytes,now:()=>now,fetcher,baseUrl:new URL('/living-mars/',location.href)}),t1=performance.now();
    const serial=o=>JSON.stringify(o,(_key,v)=>v===undefined?'[undefined]':typeof v==='number'&&!Number.isFinite(v)?'['+v+']':Object.is(v,-0)?'[-0]':v);
    const hash=async o=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',new TextEncoder().encode(serial(o))))).map(x=>x.toString(16).padStart(2,'0')).join('');
    const test=async(d,expected=null)=>{
     const t=ms(Math.min(36525,d)),ranges=[[Math.max(epoch,t-64*DAY),Math.max(epoch,t)],[ms(36525),ms(36525)]];
     await w.prepare(ranges);w.pin(ranges);
     const x=w.sample(t),y=world.sample(t),h=await hash(x);
     if(serial(x)!==serial(y)||expected&&h!==expected)throw Error('same-browser unequal sample '+d);
     if(x.notes.some(n=>n.day>x.day))throw Error('future note');
     if(w.cacheStats.retainedFrames>8*130)throw Error('unbounded frames '+JSON.stringify(w.cacheStats));
     return h;
    };
    const all=mode==='static'?Object.keys(baseline.samples).map(Number):[36525,0,.375,128,1000,1000.27,128.125,36524.9,0];
    // Reverse the numeric-key JSON order to exercise distant history first.
    if(mode==='static')all.sort((a,b)=>Math.sin(a*7)-Math.sin(b*7));
    const actualChosen=all.filter(d=>d<=36525);
    for(const d of actualChosen)await test(d,mode==='static'?baseline.samples[d]:null);
    const interval=createIntervalObserver(w,clock),journal=createKnownJournal(w),surface=createSurfaceHistory(w);
    let diagnostics=0;
    for(const d of [0,.5,20,128,128.75,256.125,365,1000.125,36525]){
     const t=ms(d);await test(d);const x=w.sample(t),y=w.sample(epoch);
     const values={intervals:await hash(interval(t,clock.firstUtc(t),{selectedSnapshot:x})),surface:await hash([0,1,2].map(i=>surface(t,x,i))),comparisons:await hash(compareObservations(y,epoch,x,clock.asOfUtc(t))),notes:await hash(journal(t,x))};
     for(const [k,v] of Object.entries(values)){if(v!==baseline[k][d])throw Error('same-browser baseline '+k+' mismatch '+d);diagnostics++;}
    }
    const stats=w.cacheStats;if(mode==='static'&&!(stats.mode==='static'&&stats.hits>0))throw Error('cached mode did not load producer '+JSON.stringify(stats));
    if(['missing','runtime-mismatch'].includes(mode)&&stats.mode!=='local')throw Error('fallback failed');
    if(mode==='corrupt-shard'&&stats.rejected<1)throw Error('corrupt fixture not exercised');
    now=clock.firstUtc(ms(128.25));let blocked=false;try{w.sample(ms(36525))}catch{blocked=true}
    if(!blocked)throw Error('rollback exposed later sample');
    const before=w.cacheStats;
    return {snapshotCount:actualChosen.length,diagnostics,stats,bindingMs:t1-t0,totalMs:performance.now()-t0,requests,rollbackBlocked:blocked};
   },{mode,baseline});
   console.log(mode,JSON.stringify(result.modes[mode]));await p.close();
  }
  if(output)fs.writeFileSync(output,JSON.stringify(result,null,2)+'\n');
 }finally{await browser.close();server.close();}
}
main().catch(e=>{console.error(e);server.close();process.exitCode=1;});
