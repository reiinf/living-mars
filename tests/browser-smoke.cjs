// Optional real-browser smoke test. Runtime site has no npm dependencies.
// npm install --no-save playwright && npx playwright install chromium && node tests/browser-smoke.cjs
const assert=require('node:assert/strict'),http=require('node:http'),fs=require('node:fs'),path=require('node:path');
const {chromium}=require('playwright');
const root=path.resolve(__dirname,'..');
const files=new Set(['index.html','style.css','src/app.js','src/world.js','src/globe.js','data/world.json','assets/mars-viking.jpg','assets/orbit.svg',...Array.from({length:8},(_,i)=>'assets/detail/'+Math.floor(i/4)+'-'+(i%4)+'.webp')]);
const types={'.html':'text/html','.js':'text/javascript','.css':'text/css','.json':'application/json','.jpg':'image/jpeg','.svg':'image/svg+xml','.webp':'image/webp'};
const server=http.createServer((req,res)=>{const u=(req.url||'').split('?')[0];let file=u.startsWith('/living-mars/')?u.slice(13):null;if(file==='')file='index.html';if(!files.has(file)){res.writeHead(404).end();return;}
res.writeHead(200,{'Content-Type':types[path.extname(file)]+'','Cache-Control':'no-store'});res.end(fs.readFileSync(path.join(root,file)));});
(async()=>{let b;try{await new Promise(r=>server.listen(0,'127.0.0.1',r));const origin='http://127.0.0.1:'+server.address().port,url=origin+'/living-mars/';
 b=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE||undefined,headless:true,args:process.env.BROWSER_EXECUTABLE?['--no-sandbox','--disable-gpu','--disable-dev-shm-usage']:[]});
 for(const [w,h] of [[1440,900],[390,844],[320,760]]){
   const ctx=await b.newContext({viewport:{width:w,height:h},reducedMotion:'reduce'}),p=await ctx.newPage(),errors=[],outside=[];
   await p.route('**/*',route=>{if(route.request().url().startsWith(origin+'/'))return route.continue();outside.push(route.request().url());return route.abort();});
   p.on('pageerror',e=>errors.push(String(e)));p.on('response',r=>{if(r.status()>=400)errors.push(r.status()+' '+r.url());});
   if(w<500)await ctx.addInitScript(()=>{Element.prototype.requestFullscreen=undefined;});
   await p.goto(url);await p.waitForSelector('html[data-ready=true]');await p.waitForFunction(()=>document.querySelector('#globe').width>100);
   const texture=await p.locator('#globe').evaluate(c=>{const a=c.getContext('2d').getImageData(0,0,c.width,c.height).data;let colored=0;for(let i=0;i<a.length;i+=4)if(a[i+3]&&a[i]>a[i+2]+4)colored++;return colored;});assert(texture>8000,'visible textured planet');
   const overflow=await p.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1);assert.equal(overflow,false,'horizontal overflow at '+w);
   if(process.env.MARS_QA_DIR)await p.screenshot({path:path.join(process.env.MARS_QA_DIR,'initial-'+w+'.png'),fullPage:true});
   await p.getByRole('button',{name:'На весь экран',exact:true}).click();await p.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='true');
   assert(await p.locator('#planet-observer').evaluate(el=>el===document.fullscreenElement||el.classList.contains('is-expanded')));
   if(w<500)assert(await p.locator('#planet-observer').evaluate(el=>el.classList.contains('is-expanded')));
   const expanded=await p.locator('#planet-observer').boundingBox();assert(expanded.width>=w-2&&expanded.height>=h-2,'expanded planet spans the whole viewport');
   await p.keyboard.press('Escape');await p.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='false');
   await p.getByRole('button',{name:'Приблизить',exact:true}).click();assert.equal(await p.locator('#zoom').innerText(),'113%');
   await p.locator('#minus').click();assert.equal(await p.locator('#zoom').innerText(),'100%');
   await p.getByRole('button',{name:/Равнина Эллада/}).click();await p.waitForFunction(()=>!document.querySelector('#marker').hidden);assert.match(await p.locator('#marker-name').innerText(),/Эллада/);
   await p.locator('#globe').focus();await p.keyboard.press('ArrowRight');assert.equal(await p.locator('#sites button[aria-pressed=true]').count(),0);
   await p.locator('#reset').click();assert.equal(await p.locator('#zoom').innerText(),'100%');
   await p.getByRole('button',{name:'На весь экран',exact:true}).click();await p.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='true');
   let globe=await p.locator('#globe').boundingBox();await p.mouse.move(globe.x+globe.width/2,globe.y+globe.height/2);
   for(let j=0;j<5;j++)await p.mouse.wheel(0,-510);await p.waitForFunction(()=>document.querySelector('#zoom').innerText==='640%');
   try{await p.waitForFunction(()=>document.querySelector('#map-detail').dataset.state==='ready',{},{timeout:20000});}catch(e){console.error('DETAIL DEBUG',await p.evaluate(()=>({state:document.querySelector('#map-detail').dataset.state,zoom:document.querySelector('#zoom').innerText,tiles:document.querySelector('#globe').dataset.detailTiles,hidden:document.hidden,fs:document.fullscreenElement?.id,canvas:document.querySelector('#globe').getBoundingClientRect().toJSON(),detailRequests:performance.getEntriesByType('resource').filter(r=>r.name.includes('/detail/')).map(r=>[r.name,r.transferSize])})),errors);throw e;}
   assert(Number(await p.locator('#globe').getAttribute('data-detail-tiles'))>0,'fine relief tiles decoded and rendered');
   const coarseCoord=await p.locator('#coord').innerText();await p.mouse.down();await p.mouse.move(globe.x+globe.width/2+57,globe.y+globe.height/2+23,{steps:5});await p.mouse.up();
   await p.waitForFunction(old=>document.querySelector('#coord').innerText!==old,coarseCoord);
   if(process.env.MARS_QA_DIR)await p.screenshot({path:path.join(process.env.MARS_QA_DIR,'zoom-'+w+'.png')});
   assert.equal(await p.locator('#zoom').innerText(),'640%');await p.getByRole('button',{name:'Выйти из полноэкранного режима'}).click();await p.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='false');
   await p.locator('#reset').click();assert.equal(await p.locator('#zoom').innerText(),'100%');
   await p.locator('#origin').click();assert.equal(await p.locator('#temperature').innerText(),'−63,0');assert.equal(await p.locator('#clock').innerText(),'00:00:00');
   await p.locator('#live').click();assert.equal(await p.locator('#mode-label').innerText(),'СЕЙЧАС');
   await p.locator('#rotate').click();assert.equal(await p.locator('#rotate').getAttribute('aria-pressed'),'true');await p.locator('#rotate').click();
   await p.locator('#about summary').click();assert.equal(await p.locator('#about').evaluate(d=>d.open),true);
   assert.deepEqual(errors,[]);assert.deepEqual(outside,[]);console.log('PASS',w+'×'+h,'texture, fullscreen, Esc, deep zoom, actual relief loaded, panning, controls, atlas, historical/live modes, no horizontal overflow or third-party requests');await ctx.close();
 }
 }finally{if(b)await b.close();server.close();}})().catch(e=>{console.error(e);process.exitCode=1;});

