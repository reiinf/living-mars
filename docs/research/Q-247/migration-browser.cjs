/** Local Pages-like custom 404 experiment. Old binary route still returns HTTP 404. */
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),crypto=require('node:crypto'),{chromium}=require('playwright');
const work=path.resolve(process.argv[2]),out=process.argv[3],base='/living-mars/',full=path.join(work,'full'),projected=path.join(work,'map-conscious');
const types={'.html':'text/html','.js':'text/javascript','.mjs':'text/javascript','.css':'text/css','.json':'application/json','.md':'text/plain','.gz':'application/gzip','.npz':'application/octet-stream','.webp':'image/webp','.jpg':'image/jpeg','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const j=(r,n)=>JSON.parse(fs.readFileSync(path.join(r,n))),digest=b=>crypto.createHash('sha256').update(b).digest('hex');
let root=projected,checks=0,external=[],requests=[];
const eq=(a,b,m)=>{assert.deepEqual(a,b,m);checks++},ok=(a,m)=>{assert.ok(a,m);checks++};
const server=http.createServer((req,res)=>{
 let u=decodeURIComponent(new URL(req.url,'http://127.0.0.1').pathname);if(u.endsWith('/favicon.ico'))return res.writeHead(204).end();if(!u.startsWith(base))return res.writeHead(404).end();
 let n=u.slice(base.length)||'index.html';if(n.endsWith('/'))n+='index.html';let f=path.join(root,n),code=200;
 if(n.includes('..')||!fs.existsSync(f)||!fs.statSync(f).isFile()){code=404;f=path.join(root,'404.html');if(!fs.existsSync(f)){requests.push({path:n,status:404});return res.writeHead(404,{'Content-Type':'text/plain'}).end('Not found')}}
 const b=fs.readFileSync(f);requests.push({path:n,status:code,bytes:b.length});res.writeHead(code,{'Content-Type':types[path.extname(f)]||'application/octet-stream','Cache-Control':'no-store','Content-Length':b.length});res.end(b);
});
(async()=>{await new Promise(r=>server.listen(0,'127.0.0.1',r));const origin='http://127.0.0.1:'+server.address().port;
 const browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE||process.env.MARS_CHECKPOINT_CHROMIUM,args:['--disable-dev-shm-usage','--no-sandbox','--enable-unsafe-swiftshader']});
 try{
  const p=await browser.newPage({viewport:{width:390,height:720},reducedMotion:'reduce'}),errors=[];p.on('pageerror',e=>errors.push(String(e)));await p.route('**/*',r=>new URL(r.request().url()).origin===origin?r.continue():(external.push(r.request().url()),r.abort()));
  const sample=j(projected,'research-archive/index.json').entries[0];ok(sample&&sample.path.endsWith('.npz'));
  const hash=async n=>p.evaluate(async n=>{let r=await fetch('/living-mars/'+n);let b=await r.arrayBuffer();return{status:r.status,bytes:b.byteLength,sha:Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),v=>v.toString(16).padStart(2,'0')).join(''),type:r.headers.get('Content-Type')}},n);
  root=full;await p.goto(origin+base+'docs/research/Q-205/index.html');const baseline=await hash(sample.path);eq(baseline.status,200);eq(baseline.sha,sample.sha256);eq(baseline.bytes,sample.bytes);
  root=projected;const response=await p.goto(origin+base+sample.path);eq(response.status(),404,'bookmark still 404 even with helper');
  await p.locator('#exact-download').waitFor({timeout:15000});eq(await p.locator('#exact-download').getAttribute('href'),sample.downloadUrl,'exact pinned archive link visible');
  ok((await p.locator('body').textContent()).includes('HTTP 404'),'explicit incompatibility');const missing=await hash(sample.path);eq(missing.status,404);ok(missing.sha!==baseline.sha&&missing.type.includes('text/html'),'HTTP fetch not original file; no transparent redirect');
  // On the map-conscious stage, prove every path actually requested by prior full+candidate browsers is accessible exact bytes.
  const prior=j(work,'../browser-evidence.json'),paths=new Set();for(const [mode,rr] of Object.entries(prior.runs))for(const r of Object.values(rr))for(const n of r.net.paths)paths.add(n);
  await p.goto(origin+base+'research-archive/index.html');let bytes=0;
  // Browser fetch sequential groups to avoid request storm; all expected SHA comparison from actual full stage.
  const all=[...paths].sort();for(let i=0;i<all.length;i+=8){
   const group=all.slice(i,i+8),values=await p.evaluate(async(group)=>Promise.all(group.map(async n=>{const r=await fetch('/living-mars/'+n),b=await r.arrayBuffer();return{n,status:r.status,bytes:b.byteLength,sha:Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),v=>v.toString(16).padStart(2,'0')).join('')}})),group);
   for(const v of values){const b=fs.readFileSync(path.join(full,v.n));eq(v.status,200,'actual route '+v.n);eq(v.bytes,b.length);eq(v.sha,digest(b));bytes+=v.bytes}
  }
  eq(errors,[]);eq(external,[]);const result={status:'PASS',checks,paths:all.length,bytes,baseline,missing,oldPath:sample.path,pinnedLink:sample.downloadUrl,actualNavigationStatus:response.status(),browser:browser.version(),external,requests:requests.length};
  fs.writeFileSync(out,JSON.stringify(result,null,2)+'\n');console.log(JSON.stringify(result));await p.close();
 }finally{await browser.close();server.close()}
})().catch(e=>{console.error(e);server.close();process.exitCode=1});
