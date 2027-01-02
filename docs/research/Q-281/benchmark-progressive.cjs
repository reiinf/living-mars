/** Paired cold-start benchmark, real local Chrome, aggregate server-side
 * network budget 8/10Mbps and 100ms response delay (worker included).
 * Stop at real map-ready; progressive background history measured separately. */
const fs=require('fs'),path=require('path'),http=require('http'),assert=require('assert/strict'),zlib=require('zlib'),{chromium}=require('playwright');
const [oldRoot,newRoot,series,out,exe]=process.argv.slice(2),pkg=JSON.parse(zlib.gunzipSync(fs.readFileSync(series+'/bundle.gz'))),mount='docs/research/Q-269/demo/',start=Date.parse(pkg.meta.generatedUtc),end=pkg.meta.coverage.endUtcMs;
const roots={old:oldRoot,progressive:newRoot},mime={'.html':'text/html','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.css':'text/css','.bin':'application/octet-stream','.jpg':'image/jpeg','.webp':'image/webp','.svg':'image/svg+xml'};
let req=[],rate=1e6,queue=[],timer=null,wire=0;
const cache=new Map();
function gz(file){if(!cache.has(file))cache.set(file,zlib.gzipSync(fs.readFileSync(file),{level:6}));return cache.get(file)}
function pump(){if(timer)return;timer=setTimeout(()=>{timer=null;if(queue.length){const q=queue.shift(),n=Math.min(q.off+16384,q.b.length);if(!q.res.destroyed){q.res.write(q.b.subarray(q.off,n));wire+=n-q.off;q.off=n;if(n===q.b.length)q.res.end();else queue.push(q)}if(queue.length)pump()}},Math.max(1,Math.ceil(16384/rate*1000)))}
const server=http.createServer((r,s)=>{let n=decodeURIComponent(new URL(r.url,'http://127.0.0.1').pathname);if(n.endsWith('/favicon.ico'))return s.writeHead(204).end();const m=n.match(/^\/(old|progressive)\/living-mars\/(.*)$/);if(!m||m[2].includes('..'))return s.writeHead(404).end();let rel=m[2];if(rel.endsWith('/'))rel+='index.html';const f=path.join(roots[m[1]],rel);if(!fs.existsSync(f)||!fs.statSync(f).isFile())return s.writeHead(404).end();const b=gz(f);req.push({rel,bytes:b.length});setTimeout(()=>{if(s.destroyed)return;s.writeHead(200,{'Content-Type':mime[path.extname(f)]||'application/octet-stream','Cache-Control':'no-store','Content-Encoding':'gzip','Content-Length':b.length});queue.push({b,res:s,off:0});pump()},100)});
(async()=>{for(const root of Object.values(roots)){const d=path.join(root,mount);for(const n of fs.readdirSync(d))if(n.endsWith('.bin')||n==='index.html'||n==='style.css')gz(path.join(d,n));for(const n of ['app.bundle.js','history-worker.bundle.js'])gz(path.join(d,'src',n));gz(path.join(root,'assets','mars-viking.jpg'))}
 await new Promise(r=>server.listen(0,'127.0.0.1',r));const b=await chromium.launch({executablePath:exe,headless:true,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});const cases=[];try{
 const trials=[[390,start+20*60000+59000,8000000],[320,end-59000,8000000],[1440,end+3600000,10000000]];let pair=0;
 for(const [w,t,bps] of trials){for(const variant of pair%2?['progressive','old']:['old','progressive']){
  req=[];wire=0;rate=bps/8;const p=await b.newPage({viewport:{width:w,height:820},deviceScaleFactor:1}),bad=[];p.on('pageerror',e=>bad.push(String(e)));p.on('response',r=>{if(r.status()>=400)bad.push(r.url()+' '+r.status())});
  await p.addInitScript(t=>{window.__utc=t;Date.now=()=>window.__utc},t);
  const ts=Date.now();await p.goto('http://127.0.0.1:'+server.address().port+'/'+variant+'/living-mars/'+mount,{waitUntil:'domcontentloaded'});
  await p.locator(variant==='old'?'html[data-static-frame]':'html[data-current-ready=true]').waitFor({timeout:95000});const currentMs=Date.now()-ts,currentWire=wire;
  await p.locator('html[data-ready=true]').waitFor({timeout:95000});const readyMs=Date.now()-ts,readyWire=wire,readyRequests=req.length;
  const d=await p.evaluate(async()=>{const x=await window.q266Init;return {stats:x.stats,ms:+document.documentElement.dataset.staticFrame,utc:+document.documentElement.dataset.staticUtc}}),f=pkg.frames.filter(f=>f[1]<=Math.min(end,t)).at(-1);assert.equal(d.ms,f[0]);assert.equal(d.utc,f[1]);assert.deepEqual(bad,[]);
  let historyMs=readyMs;if(variant==='progressive'){await p.locator('html[data-q281-history=ready]').waitFor({timeout:95000});historyMs=Date.now()-ts}
  cases.push({variant,w,t,bps,delayMs:100,currentMs,currentWire,readyMs,readyWire,readyRequests,historyMs,worker:d.stats});console.log(JSON.stringify(cases.at(-1)));await p.close();await new Promise(r=>setTimeout(r,500))
 }pair++}
 fs.writeFileSync(out,JSON.stringify({status:'PASS',cases},null,2));
 }finally{await b.close();server.close()}})().catch(e=>{console.error(e);server.close();process.exitCode=1});
