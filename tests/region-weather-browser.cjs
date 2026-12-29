// Real project page, geography, solar probe, archive and fullscreen. Only the test clock is injected.
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),{chromium}=require('playwright');
const root=path.resolve(__dirname,'..'),types={'.html':'text/html','.js':'application/javascript','.css':'text/css','.json':'application/json','.jpg':'image/jpeg','.webp':'image/webp','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(!u.pathname.startsWith('/living-mars/'))return res.writeHead(404).end();
 const rel=u.pathname.slice('/living-mars/'.length)||'index.html',f=path.resolve(root,rel);if(!f.startsWith(root+path.sep)||!fs.existsSync(f)||!types[path.extname(f)])return res.writeHead(404).end();
 res.writeHead(200,{'Content-Type':types[path.extname(f)],'Cache-Control':'no-store'});fs.createReadStream(f).pipe(res);});
let browser;
(async()=>{await new Promise(r=>server.listen(0,'127.0.0.1',r));const url='http://127.0.0.1:'+server.address().port+'/living-mars/';
 const epoch=Date.parse(JSON.parse(fs.readFileSync(path.join(root,'data/world.json'))).epoch),day=86400000,sol=88775000,utc=epoch+52.3*day/30;
 browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE||undefined,headless:true,args:['--disable-dev-shm-usage']});
 let passed=0;
 for(const [width,height] of [[1440,900],[390,844],[320,760],[844,390]]){
  const ctx=await browser.newContext({viewport:{width,height},reducedMotion:'reduce',hasTouch:width<500||height<500});
  const page=await ctx.newPage(),errors=[],outside=[];
  page.on('pageerror',e=>errors.push(String(e)));page.on('response',r=>{if(r.status()>=400)errors.push(r.status()+' '+r.url());});
  await page.route('**/*',r=>{if(r.request().url().startsWith(url))return r.continue();outside.push(r.request().url());return r.abort();});
  await page.addInitScript(ts=>{window.observerUtc=ts;Date.now=()=>window.observerUtc;},utc);
  const el=id=>page.locator('#'+id),txt=id=>el(id).innerText(),attr=(id,p)=>el(id).getAttribute(p);
  const ok=(x,m)=>{assert.ok(x,m);passed++;},eq=(x,y)=>{assert.equal(x,y);passed++;};
  const layer=name=>page.locator('[data-layer="'+name+'"]');
  const point=i=>page.locator('.model-point[data-region="'+i+'"]');
  const meter=async(i)=>await point(i).evaluate(e=>({...e.dataset,label:e.getAttribute('aria-label')}));
  const numericText=s=>Number(s.replaceAll('−','-').match(/-?\d+(?:[,.]\d+)?/)[0].replace(',','.'));
  const close=(a,b,tol,msg)=>ok(Math.abs(a-b)<=tol,msg+' '+a+' vs '+b);
  const seek=async seconds=>{
   await el('archive-range').evaluate((e,s)=>{e.value=String(s);e.dispatchEvent(new Event('input',{bubbles:true}));},seconds);
   await page.waitForFunction(ms=>document.querySelector('#globe').dataset.solarInstant===String(ms),epoch+seconds*1000);
  };
  const expected=async(i,ms)=>await page.evaluate(async({i,ms})=>{
   const [{createWorld,SITES},{solarAt,estimateTemperature},spec]=await Promise.all([import('./src/world.js'),import('./src/solar.js'),fetch('./data/world.json').then(r=>r.json())]);
   const w=createWorld(spec),s=w.sample(ms),site=SITES[i],t=estimateTemperature(s,site.lat,site.lon,solarAt(w.epoch,ms));
   return {surface:t.temperature,phase:t.phase,medium:s.hydrology.sites[i].diagnostics.localTempC,water:s.sites[i].water,ice:s.hydrology.sites[i].ice};
  },{i,ms});
  const measure=async(i,ms)=>{
   const a=await meter(i),b=await expected(i,ms);
   eq(a.instant,String(ms));eq(a.phase,b.phase);close(+a.surfaceC,b.surface,1e-11,'shared temperature');close(+a.mediumC,b.medium,1e-11,'unchanged medium');
   return a;
  };
  const geometry=async i=>{
   const g=await page.evaluate(i=>{
    const rect=s=>{const e=document.querySelector(s),r=e.getBoundingClientRect();return {left:r.left,right:r.right,top:r.top,bottom:r.bottom,width:r.width,height:r.height,visible:e.getClientRects().length>0};};
    const card=rect('#region-caption'),viewport=rect('#viewport'),point=rect('.model-point[data-region="'+i+'"]'),label=rect('.model-point[data-region="'+i+'"] .point-label'),light=rect('#region-caption-light'),tools=rect('#layer-switch');
    return {card,viewport,point,label,light,tools,overflow:document.documentElement.scrollWidth-innerWidth,side:document.querySelector('.model-point[data-region="'+i+'"]').dataset.side};
   },i);
   const within=(a,b)=>a.left>=b.left-.5&&a.right<=b.right+.5&&a.top>=b.top-.5&&a.bottom<=b.bottom+.5;
   ok(g.overflow<=1,'no page overflow '+JSON.stringify(g));ok(within(g.card,g.viewport),'card unclipped');ok(within(g.light,g.card),'light fits in card');
   ok(g.point.visible&&within(g.point,g.viewport),'selected marker is reachable '+JSON.stringify(g));
   ok(g.side!=='hidden'&&within(g.label,g.viewport),'selected label readable '+JSON.stringify(g));
   if(g.tools.visible)ok(g.card.top>=g.tools.bottom,'no collision with layer bar '+JSON.stringify(g));
   return g;
  };
  await page.goto(url);await page.waitForSelector('html[data-ready=true]');await layer('environment').click();
  eq(await el('region-caption').isVisible(),true);eq(await el('environment-field').inputValue(),'temperature');
  const longitudes=[-58.6,70.5,-134],names=['Долины Маринер','Равнина Эллада','Гора Олимп'];
  for(const i of [0,1,2]){
   await el('inspect-region').selectOption(String(i));await page.waitForFunction(i=>document.querySelector('.model-point[data-region="'+i+'"]').hidden===false,i);
   const phase=((-118-longitudes[i])%360+360)%360/360,seconds=Math.round((40+phase)*sol/1000);
   await seek(seconds);const a=await measure(i,epoch+seconds*1000);eq(a.phase,'day');
   const body=await txt('region-caption');ok(body.includes(names[i])&&body.includes('Поверхность')&&body.includes('Среда за шаг (24ч)'),'visible name and two different temperatures');
   eq(await attr('region-caption','data-region'),String(i));close(numericText(await txt('region-caption-surface')),+a.surfaceC,.051,'displayed surface');
   close(numericText(await txt('region-caption-step')),+a.mediumC,.051,'displayed step');
   const g=await geometry(i);
   const next=seconds+Math.round(.5*sol/1000);await seek(next);const b=await measure(i,epoch+next*1000);eq(b.phase,'night');
   ok(+a.surfaceC-+b.surfaceC>30,'temperature decreases at sunset; range '+(a.surfaceC-b.surfaceC));
   ok(Math.abs(+a.mediumC-+b.mediumC)<2,'underlying column does not oscillate arbitrarily');
   const g2=await geometry(i);eq(g.card.width,g2.card.width);eq(g.card.height,g2.card.height);eq(g.viewport.width,g2.viewport.width);eq(g.viewport.height,g2.viewport.height);
   // The existing heat atlas is still the numerical reference in these coordinates.
   await layer('thermal').click();await page.waitForFunction(()=>document.querySelector('#globe').dataset.thermalKernel==='surface-v1');
   close(Number(await attr('globe','data-center-thermal-c')),+b.surfaceC,1e-8,'thermal center exactly equals named point');
   await el('globe').focus();await page.keyboard.press('Enter');await page.waitForFunction(()=>document.querySelector('#probe-info').dataset.pinned==='true');
   close(numericText(await txt('probe-temp')),+b.surfaceC,.51,'center probe equals named point');
   await page.keyboard.press('Escape');await layer('environment').click();
   await page.waitForFunction(i=>document.querySelector('.model-point[data-region="'+i+'"]').hidden===false,i);
  }
  // Other quantities stay canonical; selecting a marker by pointer works.
  await el('environment-field').selectOption('ice');const ice=await meter(2),bs=await expected(2,+ice.instant);close(numericText(await point(2).locator('.point-val').textContent()),bs.ice,.011,'original ice stock preserved');
  if(width<500||height<500)await point(2).locator('.point-num').tap();else await point(2).locator('.point-num').click();eq(await el('inspect-region').inputValue(),'2');
  await el('environment-field').selectOption('temperature');
  if(width>=1000){
   ok(await point(0).isVisible(),'another named region within the hemisphere');await point(0).locator('.point-num').hover();
   eq(await attr('region-caption','data-preview'),'true');eq(await attr('region-caption','data-region'),'0');eq(await el('inspect-region').inputValue(),'2');
   await page.mouse.move(1,1);eq(await attr('region-caption','data-region'),'2');
  }
  if(process.env.REGION_QA_IMAGES){fs.mkdirSync(process.env.REGION_QA_IMAGES,{recursive:true});await el('viewport').screenshot({path:path.join(process.env.REGION_QA_IMAGES,'regions-'+width+'.png')});}
  // A/B cursor goes back to same solar phase; fullscreen retains card and markers.
  const stored=await meter(2);await page.locator('#comparison>summary').click();await el('compare-a-capture').click();
  await el('viewport').scrollIntoViewIfNeeded();await seek(10000);await el('compare-a-open').click();await el('viewport').scrollIntoViewIfNeeded();await page.waitForFunction(ms=>document.querySelector('#globe').dataset.solarInstant===ms,stored.instant);
  eq((await meter(2)).surfaceC,stored.surfaceC);eq((await meter(2)).mediumC,stored.mediumC);
  await el('fullscreen').click();await page.waitForFunction(()=>document.fullscreenElement?.id==='planet-observer'||document.querySelector('#planet-observer').classList.contains('is-expanded'));
  await page.waitForFunction(()=>!document.querySelector('.model-point[data-region="2"]').hidden);
  await geometry(2);ok(await el('region-caption').isVisible()&&!await el('fullscreen-menu').isVisible(),'caption independent of toolbox');
  if(process.env.REGION_QA_IMAGES)await el('viewport').screenshot({path:path.join(process.env.REGION_QA_IMAGES,'regions-full-'+width+'.png')});
  await el('fullscreen-tools').click();await el('fullscreen-site').selectOption('1');await page.waitForFunction(()=>!document.querySelector('.model-point[data-region="1"]').hidden&&document.querySelector('#fullscreen-menu').hidden);
  eq(await attr('region-caption','data-region'),'1');await geometry(1);
  // Return to live selected instant, and observe a subsequent real-clock input in test.
  await el('archive-now').click();await page.waitForFunction(()=>document.querySelector('#mode-label').textContent==='СЕЙЧАС');
  const before=await meter(1);await page.evaluate(()=>window.observerUtc+=6000);await page.waitForFunction(t=>document.querySelector('.model-point[data-region="1"]').dataset.instant!==t,before.instant);
  const after=await meter(1);ok(+after.instant>+before.instant&&after.surfaceC!==before.surfaceC,'live clock changes the reading');
  await el('fullscreen-exit').click();await page.waitForFunction(()=>document.querySelector('#fullscreen-chrome').hidden);
  eq(await el('region-caption').isVisible(),true);
  const archiveBefore=await attr('archive-time','data-model-ms');
  await el('region-caption-atlas').click();await page.waitForFunction(()=>document.querySelector('#regional-atlas').dataset.state==='ready');
  eq(await txt('atlas-site'),'Равнина Эллада');eq(await attr('archive-time','data-model-ms'),archiveBefore);
  eq(await page.evaluate(()=>document.activeElement?.id),'atlas-heading');
  eq(errors.join('|'),'');eq(outside.join('|'),'');
  await ctx.close();console.log(width+'×'+height+' passed');
 }
 console.log('Region observations: '+passed+' checks across desktop, mobile, portrait/landscape, fullscreen, A/B and actual app entry.');
})().catch(err=>{console.error(err);process.exitCode=1;}).finally(async()=>{await browser?.close();server.close();});
