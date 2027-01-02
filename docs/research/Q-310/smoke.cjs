/** Disposable local HTTP staged root browser smoke, no external browser calls. */
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict');
const [site,iso,expected,playwright,exe]=process.argv.slice(2);
const {chromium}=require(playwright);
const server=http.createServer((req,res)=>{
 let f;try{const u=new URL(req.url,'http://127.0.0.1');f=path.resolve(site,'.'+decodeURIComponent(u.pathname));assert(f.startsWith(path.resolve(site)+path.sep)||f===path.resolve(site));if(fs.statSync(f).isDirectory())f=path.join(f,'index.html');const ext=path.extname(f),type={'.html':'text/html','.js':'text/javascript','.mjs':'text/javascript','.css':'text/css','.json':'application/json','.bin':'application/octet-stream','.png':'image/png','.webp':'image/webp','.svg':'image/svg+xml','.jpg':'image/jpeg'}[ext]||'application/octet-stream';res.writeHead(200,{'Content-Type':type,'Content-Length':fs.statSync(f).size,'Cache-Control':'no-store'});fs.createReadStream(f).pipe(res)}catch(e){res.writeHead(404);res.end('missing')}
});
(async()=>{await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port;let browser;
try{
 browser=await chromium.launch({executablePath:exe,headless:true,args:['--no-sandbox','--disable-dev-shm-usage']});const page=await browser.newPage({viewport:{width:390,height:844}});const errors=[],requests=[];page.on('pageerror',e=>errors.push(String(e)));page.on('response',x=>{if(x.status()>=400)errors.push(x.status()+' '+x.url())});await page.route('**/*',route=>{const target=route.request().url();if(!target.startsWith(url+'/'))return route.abort();requests.push(target.slice(url.length));return route.continue()});
 const t=Date.parse(iso);assert(Number.isFinite(t));await page.addInitScript(now=>{const D=Date;class Clock extends D{constructor(...a){super(...(a.length?a:[now]))}static now(){return now}}window.Date=Clock},t);
 await page.goto(url+'/',{waitUntil:'domcontentloaded'});
 await page.waitForFunction(()=>document.documentElement.dataset.ready==='true'&&window.q308Initial?.().phase==='verified',{},{timeout:45000});
 const state=await page.evaluate(()=>({url:location.pathname,phase:window.q308Initial(),frame:document.documentElement.dataset.staticFrame,utc:document.documentElement.dataset.staticUtc,visible:!document.getElementById('planet')?.hidden}));
 assert.equal(state.url,'/docs/research/Q-308/view/');assert.equal(state.phase.release,expected);assert(state.visible);assert(Number.isFinite(+state.utc)&&+state.utc<=t);assert.equal(errors.length,0,errors.join('\n'));
 const legacy=await page.request.get(url+'/legacy-index.html');assert.equal(legacy.status(),200);assert((await legacy.body()).equals(fs.readFileSync(path.join(site,'legacy-index.html'))));
 console.log(JSON.stringify({status:'PASS',controlledUtc:iso,state,requests:requests.length,errors,legacyExact:true}));
}finally{await browser?.close();server.close()}})().catch(e=>{console.error(e);process.exitCode=1});
