// Frozen VIII golden scenario on the current production UI; actual IX is verified separately.
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),{chromium}=require('playwright');
const root=path.resolve(__dirname,'..'),types={'.html':'text/html','.js':'application/javascript','.css':'text/css','.json':'application/json','.jpg':'image/jpeg','.webp':'image/webp','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(!u.pathname.startsWith('/living-mars/'))return res.writeHead(404).end();
 const f=path.resolve(root,u.pathname.slice('/living-mars/'.length)==='data/world.json'?'docs/research/frozen-v8/data/world.json':u.pathname.slice('/living-mars/'.length)||'index.html');if(!f.startsWith(root+path.sep)||!fs.existsSync(f)||!types[path.extname(f)])return res.writeHead(404).end();
 res.writeHead(200,{'Content-Type':types[path.extname(f)],'Cache-Control':'no-store'});fs.createReadStream(f).pipe(res);});
let browser;
(async()=>{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));const day=86400000,spec=JSON.parse(fs.readFileSync(path.join(root,'docs/research/frozen-v8/data/world.json'))),v8=spec.chapters[0].engine==='climate-v8',epoch=Date.parse(spec.epoch),url='http://127.0.0.1:'+server.address().port+'/living-mars/',utc=epoch+80.25*day/30;
 browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE||undefined,headless:true,args:['--disable-dev-shm-usage']});let n=0;
 const eq=(x,y,note)=>{assert.equal(x,y,note);n++;},ok=(a,note)=>{assert.ok(a,note);n++;};
 for(const [width,height] of [[1440,900],[390,844],[320,740]]){
  const page=await browser.newPage({viewport:{width,height},isMobile:width<=390,hasTouch:width<=390,deviceScaleFactor:1,reducedMotion:'reduce'}),errors=[],requests=[];
  page.on('pageerror',err=>errors.push(String(err)));page.on('request',req=>{if(req.url().includes('/assets/regional-atlas/'))requests.push(req.url());});
  await page.addInitScript(ts=>{Date.now=()=>ts;},utc);await page.goto(url);await page.waitForSelector('html[data-ready=true]');
  const id=s=>page.locator('#'+s),t=s=>id('atlas-'+s).textContent(),loc=s=>page.locator('#regional-atlas '+s),state=()=>page.waitForFunction(()=>document.querySelector('#regional-atlas').dataset.state==='ready');
  const current=()=>id('archive-time').getAttribute('data-model-ms');const selected=await current();
  eq(requests.length,0,'no atlas download above fold');
  eq(await id('globe-open-atlas').count(),0,'no global atlas button');eq(await id('atlas').count(),0,'no duplicate field atlas');
  eq(await id('region-caption-atlas').isVisible(),false);
  const layer=name=>page.locator('[data-layer="'+name+'"]');
  for(const name of ['elevation','thermal','world']){await layer(name).click();eq(await id('region-caption-atlas').isVisible(),false);}
  await layer('environment').click();await id('inspect-region').selectOption('1');
  await id('region-caption-atlas').click();await state();
  eq(await current(),selected);eq(await t('site'),'Равнина Эллада');eq(await t('height'),'−6 040 м');eq(await t('width'),'474 км');
  eq(await t('wet'),v8?'11,835 %':'4,085 %');eq(await requests.filter(x=>x.endsWith('viking.webp')).length,0,'relief only');eq(requests.filter(x=>x.endsWith('mola.bin')).length,1);
  eq(await loc('[data-atlas-region="1"]').getAttribute('aria-pressed'),'true');
  if(width===1440){
   // A real unmodified wheel gesture over the atlas must zoom, not scroll the page.
   const canvas=id('atlas-map'),atlas=id('regional-atlas');
   await canvas.scrollIntoViewIfNeeded();const box=await canvas.boundingBox();
   let pageY=await page.evaluate(()=>scrollY);
   await page.mouse.move(box.x+box.width*.42,box.y+box.height*.52);
   await page.mouse.wheel(0,-120);
   await page.waitForFunction(()=>Number(document.querySelector('#regional-atlas').dataset.zoom)>1,{},{timeout:2000});
   ok(Number(await atlas.getAttribute('data-zoom'))>1,'ordinary wheel zooms without Ctrl');
   eq(await page.evaluate(()=>scrollY),pageY,'map wheel never moves the document');eq(await current(),selected);
   await page.mouse.wheel(0,120);await page.waitForFunction(()=>Number(document.querySelector('#regional-atlas').dataset.zoom)<1.001);
   eq(await t('zoom'),'100%');eq(await page.evaluate(()=>scrollY),pageY);
   await canvas.evaluate(e=>{const r=e.getBoundingClientRect();e.dispatchEvent(new WheelEvent('wheel',{deltaY:-3,deltaMode:1,clientX:r.left+r.width*.5,clientY:r.top+r.height*.5,bubbles:true,cancelable:true}));});
   ok(Number(await atlas.getAttribute('data-zoom'))>1,'line-mode wheel zooms with no modifier');
   const prev=await atlas.getAttribute('data-zoom');
   await canvas.evaluate(e=>e.dispatchEvent(new WheelEvent('wheel',{deltaY:0,deltaX:120,bubbles:true,cancelable:true})));
   eq(await atlas.getAttribute('data-zoom'),prev,'horizontal scroll does not change zoom');
   await id('atlas-home').click();eq(await t('zoom'),'100%');
   // The rest of the site still scrolls normally.
   const outside=await loc('.ra-reading').boundingBox();
   const currentZoom=await atlas.getAttribute('data-zoom');
   pageY=await page.evaluate(()=>scrollY);
   await page.mouse.move(outside.x+Math.min(50,outside.width/2),Math.min(height-50,Math.max(100,outside.y+100)));
   await page.mouse.wheel(0,250);await page.waitForFunction(y=>scrollY!==y,pageY);
   eq(await atlas.getAttribute('data-zoom'),currentZoom);eq(await current(),selected);
  }

  await id('atlas-plus').click();eq(await t('zoom'),'200%');eq(await t('width'),'237 км');await id('atlas-plus').click();eq(await t('zoom'),'400%');
  eq(await t('width'),'119 км');ok(await id('atlas-plus').isDisabled());eq(await current(),selected);
  const c=id('atlas-map'),rect=await c.boundingBox(),old=await t('coord');await (width<=390?c.tap({position:{x:rect.width*.67,y:rect.height*.62}}):c.click({position:{x:rect.width*.67,y:rect.height*.62}}));ok((await t('coord'))!==old,'probe moves on click');ok((await id('atlas-line').getAttribute('d')).length>300,'visible measured profile');
  const probe=await t('coord');await c.focus();await page.keyboard.press('ArrowRight');ok((await t('coord'))!==probe,'keyboard query');eq(await current(),selected);
  // Drag/pan operates only inside the selected map and does not advance time.
  const beforePan=await c.evaluate(e=>e.toDataURL());await c.scrollIntoViewIfNeeded();
  const panBox=await c.boundingBox();await page.mouse.move(panBox.x+panBox.width*.5,panBox.y+panBox.height*.5);await page.mouse.down();await page.mouse.move(panBox.x+panBox.width*.65,panBox.y+panBox.height*.55,{steps:5});await page.mouse.up();
  ok((await c.evaluate(e=>e.toDataURL()))!==beforePan,'panning displays a different part of real map');eq(await current(),selected);
  await id('atlas-home').click();eq(await t('zoom'),'100%');eq(await t('height'),'−6 040 м');
  await loc('[data-atlas-mode="overview"]').click();await state();eq(await t('width'),'2 200 км');eq(await t('height'),'—');ok((await t('resolution')).includes('Viking'));eq(await id('atlas-line').getAttribute('d'),'');
  await c.click({position:{x:rect.width*.5,y:rect.height*.5}});await state();eq(await id('regional-atlas').getAttribute('data-mode'),'relief');eq(await t('height'),'−6 040 м');
  await loc('[data-atlas-region="0"]').click();await state();eq(await t('site'),'Долины Маринер');eq(await t('height'),'−4 300 м');eq(await id('surface-site').textContent(),'Долины Маринер');eq(await t('wet'),'0 %');
  await loc('[data-atlas-region="2"]').click();await state();eq(await t('height'),'20 270 м');eq(await t('site'),'Гора Олимп');
  await id('surface-open-atlas').click();eq(await t('site'),'Гора Олимп');eq(await current(),selected);
  // The card follows the clicked marker, not the former atlas selection.
  await id('viewport').scrollIntoViewIfNeeded();await id('inspect-region').selectOption('0');await page.waitForFunction(()=>!document.querySelector('.model-point[data-region="0"]').hidden);
  await page.locator('.model-point[data-region="0"] .point-num').click();
  await id('region-caption-atlas').click();await state();eq(await t('site'),'Долины Маринер');eq(await current(),selected);
  // Exit either fullscreen mode before navigating to the requested atlas.
  await id('viewport').scrollIntoViewIfNeeded();await id('inspect-region').selectOption('2');
  await id('fullscreen').click();await page.waitForFunction(()=>!document.querySelector('#fullscreen-chrome').hidden);
  await id('region-caption-atlas').click();await state();await page.waitForFunction(()=>document.querySelector('#fullscreen-chrome').hidden);
  eq(await t('site'),'Гора Олимп');eq(await current(),selected);
  eq(await page.evaluate(()=>document.activeElement?.id),'atlas-heading');
  // Return to the wet region, pin the static image/probe, rewind shared archive.
  await loc('[data-atlas-region="1"]').click();await state();await id('atlas-plus').click();
  const dataURL=await c.evaluate(e=>e.toDataURL()),count=requests.length;
  await id('dock-range').evaluate(e=>{e.value='0';e.dispatchEvent(new Event('input',{bubbles:true}));});
  await page.waitForFunction(()=>document.querySelector('#atlas-time').textContent==='День 1 · архив');eq(await t('wet'),'0 %');eq(await t('zoom'),'200%');eq(await c.evaluate(e=>e.toDataURL()),dataURL,'real terrain stays static');eq(requests.length,count);
  await id('archive-now').click();eq(await t('time'),'День 81 · сейчас');eq(await t('wet'),v8?'11,835 %':'4,085 %');
  await id('atlas-home').click();
  // Inject a failed, not-yet-loaded alternate image, then recover with same real static source.
  await page.route('**/assets/regional-atlas/olympus-viking.webp',r=>r.abort());
  await loc('[data-atlas-region="2"]').click();await state();await loc('[data-atlas-mode="overview"]').click();await page.waitForFunction(()=>document.querySelector('#regional-atlas').dataset.state==='error');
  ok(await id('atlas-retry').isVisible());await page.unroute('**/assets/regional-atlas/olympus-viking.webp');await id('atlas-retry').click();await state();eq(await t('height'),'—');
  const geo=await page.evaluate(()=>{const a=document.querySelector('#regional-atlas').getBoundingClientRect(),b=document.querySelector('.ra-map-panel').getBoundingClientRect(),c=document.querySelector('.ra-reading').getBoundingClientRect();return {spill:document.documentElement.scrollWidth>innerWidth+1,fit:a.left>=0&&a.right<=innerWidth+.5,stack:c.top>=b.bottom-.5,side:Math.abs(c.top-b.top)<2};});
  eq(geo.spill,false);eq(geo.fit,true);eq(width<=750?geo.stack:geo.side,true);
  if(process.env.ATLAS_SCREEN_DIR){fs.mkdirSync(process.env.ATLAS_SCREEN_DIR,{recursive:true});await id('regional-atlas').screenshot({path:path.join(process.env.ATLAS_SCREEN_DIR,'olympus-'+width+'.png')});await loc('[data-atlas-mode="relief"]').click();await state();await loc('[data-atlas-region="1"]').click();await state();await id('regional-atlas').screenshot({path:path.join(process.env.ATLAS_SCREEN_DIR,'hellas-'+width+'.png')});}
  eq(errors.length,0,errors.join(';'));await page.close();
 }
 console.log(n+' browser checks; actual entry on 1440/390/320 px, lazy authentic assets, all sites, zoom/probe and keyboard, shared archive invariance, map failure and retry.');
})().catch(err=>{console.error(err);process.exitCode=1;}).finally(async()=>{await browser?.close();server.close();});

