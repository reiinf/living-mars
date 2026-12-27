// Exercise the actual Pages entry, CSS and shared archive; no app-global test hooks.
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),{chromium}=require('playwright');
const root=path.resolve(__dirname,'..'),types={'.html':'text/html','.js':'application/javascript','.css':'text/css','.json':'application/json','.jpg':'image/jpeg','.webp':'image/webp','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(!u.pathname.startsWith('/living-mars/'))return res.writeHead(404).end();
 const f=path.resolve(root,u.pathname.slice('/living-mars/'.length)||'index.html');if(!f.startsWith(root+path.sep)||!fs.existsSync(f)||!types[path.extname(f)])return res.writeHead(404).end();
 res.writeHead(200,{'Content-Type':types[path.extname(f)],'Cache-Control':'no-store'});fs.createReadStream(f).pipe(res);});
let browser;
(async()=>{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));const day=86400000,epoch=Date.parse(JSON.parse(fs.readFileSync(path.join(root,'data/world.json'))).epoch);
 const url='http://127.0.0.1:'+server.address().port+'/living-mars/#surface-observer',nowAge=80.25,utc=epoch+nowAge*day/30;
 browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE||undefined,headless:true,args:['--disable-dev-shm-usage']});let n=0;
 const eq=(actual,expected,msg)=>{assert.equal(actual,expected,msg);n++;},ok=(v,msg)=>{assert.ok(v,msg);n++;};
 for(const [width,height] of [[1440,900],[390,844],[320,740]]){
  const page=await browser.newPage({viewport:{width,height},isMobile:width<=390,hasTouch:width<=390,deviceScaleFactor:1,reducedMotion:'reduce'}),errors=[];
  page.on('pageerror',err=>errors.push(String(err)));await page.addInitScript(ts=>{Date.now=()=>ts;},utc);
  const id=s=>page.locator('#'+s),t=s=>id('surface-'+s).textContent(),get=(idSuffix,a)=>id('surface-'+idSuffix).getAttribute(a);
  const tool=(attr,val)=>page.locator('#surface-observer ['+attr+'="'+val+'"]');
  const seek=async(age,range='archive-range')=>{const sec=Math.round(age*86400);await id(range).evaluate((n,s)=>{n.value=String(s);n.dispatchEvent(new Event('input',{bubbles:true}));},sec);
   await page.waitForFunction(t=>Number(document.getElementById('surface-band').dataset.end)===t,epoch+sec*1000);};
  const site=async(i)=>page.locator('#hydro-sites [data-region="'+i+'"]').click();
  const stableBox=()=>page.evaluate(()=>{const box=s=>document.querySelector(s).getBoundingClientRect();const r=box('#surface-observer'),a=box('.surface-square-panel'),b=box('.surface-history-panel');
   return {stack:b.y-a.bottom,x:r.x,right:r.right,h:r.height,below:box('#ground-slice').top-r.top,over:document.documentElement.scrollWidth>innerWidth+1,historyTop:b.top,fieldTop:a.top,plot:box('#surface-grid').width,gridH:box('#surface-grid').height};});
  const cursor=async()=>Number(await id('archive-time').getAttribute('data-model-ms'));
  const ready=async()=>{await page.goto(url);await page.waitForSelector('html[data-ready=true]');};
  await ready();eq(await get('observer','data-site'),'hellas');eq(await t('moment'),'День 81 · сейчас');eq(await t('area'),'408 см²');
  const initialC=await cursor();await tool('data-window','7').click();eq(await t('span'),'7 сут. модели');eq(await cursor(),initialC);
  await tool('data-window','30').click();await seek(0);eq(await t('area'),'0 см²');eq(await t('open-mass'),'0 г');eq(await t('share'),'0 % площадки');
  eq(await get('fill','d'),'');eq(await get('patch','width'),'0');ok(await id('surface-trace').isDisabled());eq(await t('from'),await t('to'));
  await seek(57.1163385);eq(await get('observer','data-phase'),'pore');ok((await t('explain')).includes('1,14 кг'));eq(await t('area'),'0 см²');
  await seek(65);eq(await get('observer','data-phase'),'pore');eq(await t('open-mass'),'0 г');
  await seek(69.9);eq(await get('fill','d'),'');ok(await id('surface-trace').isDisabled());
  await id('surface-observer').scrollIntoViewIfNeeded();const dry=await stableBox();
  await seek(70.25,'dock-range');eq(await get('observer','data-phase'),'open');eq(await t('area'),'17,1 см²');eq(await t('share'),'0,171 % площадки');eq(await t('open-mass'),'30,7 г');eq(await t('current'),'2,23 кг');
  ok(Math.abs(Number(await get('patch','width'))**2-17.0655)<.003,'square area true scale');ok((await get('fill','d')).includes('Z'));ok(await id('surface-trace').isEnabled());
  const wet=await stableBox();ok(!wet.over&&wet.x>=0&&wet.right<=width+.6,'no page overflow in CSS pixels');
  ok(Math.abs(wet.below-dry.below)<3,'archive state does not displace next ground section: '+JSON.stringify([dry.below,wet.below]));
  if(width>750)ok(Math.abs(wet.historyTop-wet.fieldTop)<2,'side by side');else ok(wet.stack>=-1,'small screen stack');
  const widthAtOne=Number(await get('patch','width')),selectedC=await cursor();
  await tool('data-magnify','10').click();eq(await get('observer','data-phase'),'open');eq(await t('field'),'10 × 10 см');eq(await t('area'),'17,1 см²');
  ok(Math.abs(Number(await get('patch','width'))-10*widthAtOne)<.003);eq(await cursor(),selectedC);
  await id('surface-trace').focus();await page.keyboard.press('Enter');await page.waitForFunction(()=>document.querySelector('#surface-open-mass').textContent==='1 мг');
  const firstMs=await cursor();eq(firstMs,1804262193241,'VII first 1 mg outside pores, known exact cursor');eq(await get('band','data-end'),String(firstMs));eq(await get('observer','data-mode'),'archive');
  eq(await t('share'),'< 0,001 % площадки');ok(Number(await get('patch','width'))>0);await seek(69.9);eq(await get('patch','width'),'0');ok(await id('surface-trace').isDisabled());
  await site(2);eq(await t('site'),'Гора Олимп');eq(await t('limit'),'0,5 кг');eq(await t('area'),'0 см²');await site(0);eq(await t('site'),'Долины Маринер');eq(await t('limit'),'1 кг');eq(await t('area'),'0 см²');
  await site(1);await seek(70);eq(await t('open-mass'),'5,83 г');eq(await t('area'),'3,24 см²');
  await page.locator('#comparison>summary').click();await id('compare-a-capture').click();await seek(0);eq(await get('observer','data-phase'),'dry');
  await id('compare-a-open').click();eq(await t('area'),'3,24 см²');eq(await cursor(),epoch+70*day);await seek(75);eq(await t('area'),'252 см²');eq(await get('patch','width'),'100');
  ok((await t('grid-note')).includes('шире'));await id('archive-now').click();eq(await t('moment'),'День 81 · сейчас');eq(await get('observer','data-mode'),'live');
  await seek(70.25);await tool('data-magnify','1').click();await id('surface-observer').scrollIntoViewIfNeeded();
  if(process.env.SURFACE_SCREEN_DIR){fs.mkdirSync(process.env.SURFACE_SCREEN_DIR,{recursive:true});await id('surface-observer').screenshot({path:path.join(process.env.SURFACE_SCREEN_DIR,'surface-'+width+'.png')});}
  ok(await id('surface-observer').evaluate(e=>e.scrollWidth<=e.clientWidth+1),'panel has no internal horizontal overflow');
  await page.reload();await page.waitForSelector('html[data-ready=true]');eq(await t('moment'),'День 81 · сейчас');eq(await t('field'),'100 × 100 см');
  eq(errors.length,0,'no uncaught page errors: '+errors.join(';'));await page.close();
 }
 console.log(n+' browser checks; actual production entry, 1440/390/320, touch and keyboard, true-scale patch and lens, local history, A/B, common sticky archive and Now.');
})().catch(err=>{console.error(err);process.exitCode=1;}).finally(async()=>{await browser?.close();server.close();});
