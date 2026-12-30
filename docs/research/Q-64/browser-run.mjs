import http from 'node:http';import {readFile,writeFile} from 'node:fs/promises';import {fileURLToPath} from 'node:url';import path from 'node:path';import {existsSync} from 'node:fs';import {createRequire} from 'node:module';const {chromium}=createRequire(import.meta.url)('playwright');
const root=path.dirname(fileURLToPath(import.meta.url)),dataDir=process.argv[2],output=process.argv[3];
const allowed=new Map([['/',['index.html','text/html']],['/index.html',['index.html','text/html']],['/page.mjs',['page.mjs','text/javascript']],['/worker.mjs',['worker.mjs','text/javascript']],['/model.mjs',['model.mjs','text/javascript']],['/data/valles.bin',['valles.bin','application/octet-stream']],['/data/hellas.bin',['hellas.bin','application/octet-stream']]]);
const server=http.createServer(async(req,res)=>{
 const a=allowed.get(req.url); if(req.method!=='GET'||!a){res.writeHead(404);res.end();return;}
 try{const b=await readFile(path.join(req.url.startsWith('/data/')?dataDir:root,a[0]));res.writeHead(200,{'Content-Type':a[1],'Cache-Control':'no-store','Content-Security-Policy':"default-src 'self'; style-src 'unsafe-inline'; worker-src 'self'"});res.end(b);}
 catch(e){res.writeHead(500);res.end(String(e));}
});
await new Promise(r=>server.listen(0,'127.0.0.1',r));
let browser;
try{
 browser=await chromium.launch({executablePath:process.env.CHROMIUM_EXECUTABLE||(existsSync(chromium.executablePath())?chromium.executablePath():'/usr/bin/chromium'),headless:true,args:['--disable-dev-shm-usage']});
 const page=await browser.newPage({viewport:{width:390,height:844}});const errors=[];page.on('pageerror',e=>errors.push(String(e)));
 await page.goto('http://127.0.0.1:'+server.address().port+'/');
 const out={browser:browser.version(),user_agent:await page.evaluate(()=>navigator.userAgent),viewport:{width:390,height:844},sites:{}};
 // Exercise real user-facing event path and cancel; next run must still work.
 await page.locator('#valles').click();await page.locator('#cancel').click();if(await page.locator('#result').getAttribute('data-state')!=='cancelled')throw Error('cancel');

 for(const site of ['valles','hellas']){
  await page.locator('#'+site).click();
  await page.waitForFunction(()=>['done','error'].includes(document.querySelector('#result').dataset.state),{},{timeout:180000});
  if(await page.locator('#result').getAttribute('data-state')!=='done')throw Error(await page.locator('#status').textContent());
  out.sites[site]=JSON.parse(await page.locator('#result').textContent());
  console.log(site,out.sites[site].seconds,out.sites[site].field_L1_m3,out.sites[site].ui_max_tick_gap_ms);
 }
 out.page_errors=errors;await writeFile(output,JSON.stringify(out,null,2)+'\n');
}finally{if(browser)await browser.close();server.close();}
