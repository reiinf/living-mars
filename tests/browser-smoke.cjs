// Optional real-browser smoke test. Runtime site has no npm dependencies.
// npm install --no-save playwright && npx playwright install chromium && node tests/browser-smoke.cjs
const assert=require('node:assert/strict'),http=require('node:http'),fs=require('node:fs'),path=require('node:path');
const {chromium}=require('playwright');
const root=path.resolve(__dirname,'..');
// Serve ONLY this project's public runtime roots and static file extensions. Importing a new
// module/asset exercises the same URL as on GitHub Pages; no dependency or test fixture is public.
const extensions=new Set(['.html','.js','.css','.json','.jpg','.svg','.webp','.bin','.png']);
const files=new Set(['index.html','style.css','data/world.json','data/observation-clock.json']);
for(const dir of ['src','assets'])for(const item of fs.readdirSync(path.join(root,dir),{recursive:true})){
 const key=dir+'/'+item.split(path.sep).join('/');if(extensions.has(path.extname(key)))files.add(key);
}
const oldSpec=fs.readFileSync(path.join(__dirname,'pre-hydrology-world.json'),'utf8');
async function useV3Snapshot(ctx){await ctx.route('**/data/world.json*',r=>r.fulfill({status:200,contentType:'application/json',body:oldSpec}));}
const waterSpec=fs.readFileSync(path.join(__dirname,'pre-atmosphere-world.json'),'utf8');
async function useV4Snapshot(ctx){await ctx.route('**/data/world.json*',r=>r.fulfill({status:200,contentType:'application/json',body:waterSpec}));}
const staggeredSpec=fs.readFileSync(path.join(__dirname,'pre-merged-v5-world.json'),'utf8');
async function useStaggeredV5Snapshot(ctx){await ctx.route('**/data/world.json*',r=>r.fulfill({status:200,contentType:'application/json',body:staggeredSpec}));}
const types={'.html':'text/html','.js':'text/javascript','.css':'text/css','.json':'application/json','.jpg':'image/jpeg','.svg':'image/svg+xml','.webp':'image/webp','.bin':'application/octet-stream','.png':'image/png'};
const server=http.createServer((req,res)=>{const u=(req.url||'').split('?')[0];let file=u.startsWith('/living-mars/')?u.slice(13):null;if(file==='')file='index.html';if(!files.has(file)){res.writeHead(404).end();return;}
// These legacy UI fixtures replay the originally published 1× UTC mapping.
// The production policy (unmodified) is exercised by clock-browser.cjs.
if(file==='data/world.json'){res.writeHead(200,{'Content-Type':'application/json'});res.end(fs.readFileSync(path.join(__dirname,'pre-energy-world.json')));return;}
if(file==='data/observation-clock.json'){res.writeHead(200,{'Content-Type':'application/json'});res.end(JSON.stringify({schema:1,id:'legacy-test-1x',initialRate:1,changes:[]}));return;}
res.writeHead(200,{'Content-Type':types[path.extname(file)]+'','Cache-Control':'no-store'});res.end(fs.readFileSync(path.join(root,file)));});
// Immersive mode intentionally hides the old controls. Existing regression
// cases reveal them explicitly instead of assuming they consume permanent space.
async function showFullscreenTools(p){const button=p.locator('#fullscreen-tools');if(await button.isVisible()&&await button.getAttribute('aria-expanded')==='false')await button.click();}
// Keep the full original water-column regression under its frozen specification.
async function missingGasFlows(page){
 const values=await page.locator('#air-flow-table [role=cell]').allTextContents();
 assert.equal(values.length,15);assert(values.every(x=>x==='—'),'no later per-gas flow may appear before the ledger');
}
async function missingChemistry(page){
 const rows=await page.locator('#chem-flows>div').evaluateAll(nodes=>Object.fromEntries(nodes.map(r=>[r.querySelector('dt').textContent,r.querySelector('dd').textContent])));
 assert(Object.keys(rows).length>=12);assert.equal(rows['Активность воды'],'—');const mode=await page.locator('#subsurface').getAttribute('data-record');const early=mode==='initial'&&await page.locator('#chem-factors .chem-factor').first().getAttribute('data-result')==='absent';assert.equal(rows['Состояние жидкой фазы'],mode==='reconstruction'?'нет раствора по оценке':early?'нет раствора на старте':'—');
 assert(Object.entries(rows).filter(([k])=>k.includes('парциальное давление')).every(([,v])=>v==='—'),'no later local gas diagnostics');
}
async function testV4(b,origin,url){
 const epoch=Date.parse('2026-12-25T17:18:24.945Z'),dayMs=86400000;
 for(const [width,height,age] of [[1440,900,20.25],[390,844,3.75],[320,760,.25]]){
  const ctx=await b.newContext({viewport:{width,height},reducedMotion:'reduce',hasTouch:width<500});
  try{
   const p=await ctx.newPage(),errors=[],outside=[],active=age>=3,fixed=epoch+age*dayMs;
   await ctx.addInitScript(ms=>{Date.now=()=>ms;},fixed);
   p.on('pageerror',e=>errors.push(String(e)));p.on('response',r=>{if(r.status()>=400)errors.push(`${r.status()} ${r.url()}`);});
   await p.route('**/*',r=>{if(r.request().url().startsWith(origin+'/'))return r.continue();outside.push(r.request().url());return r.abort();});
   await useV4Snapshot(p);
   await p.goto(url);await p.waitForSelector('html[data-ready=true]');
   // An actually coloured, geolocated map, not just a label that changes when pressed.
   const globe=p.locator('#globe');await globe.scrollIntoViewIfNeeded();
   const rgbaSample=()=>globe.evaluate(c=>{const a=c.getContext('2d').getImageData(0,0,c.width,c.height).data;
    return [...Array(5)].flatMap((_,i)=>[...Array(5)].flatMap((_,j)=>{
     const k=4*(Math.floor(c.height*(.4+i*.05))*c.width+Math.floor(c.width*(.4+j*.05)));return Array.from(a.slice(k,k+3));}));});
   const rgbBefore=await rgbaSample();await p.getByRole('button',{name:'Тепло',exact:true}).click();
   await p.waitForFunction(()=>document.querySelector('#globe').dataset.thermalKernel==='surface-v1');
   assert.equal(await p.locator('#thermal-tools').isVisible(),true);assert.match(await p.locator('#thermal-tools').innerText(),/°C/);
   assert(rgbBefore.some((v,i)=>Math.abs(v)>4),'meaningful initial globe');
   const rgbAfter=await rgbaSample();assert(rgbAfter.filter((v,i)=>Math.abs(v-rgbBefore[i])>5).length>20,'the visible surface actually changes palette');
   const center=Number(await globe.getAttribute('data-center-thermal-c'));await globe.focus();await p.keyboard.press('Enter');
   await p.waitForFunction(()=>document.querySelector('#probe-info').dataset.pinned==='true');
   const text=await p.locator('#probe-temp').innerText(),rounded=Number((text.replaceAll('−','-').match(/-?\d+(?:[,.]\d+)?/)||[])[0]?.replace(',','.'));
   assert(Number.isFinite(center)&&Math.abs(rounded-center)<=.51,`${text} vs thermal center ${center}`);
   await p.keyboard.press('Escape');assert.equal(await p.locator('#probe-info').isVisible(),false);
   const layer=p.getByRole('button',{name:'Среда',exact:true});await layer.click();await p.locator('#environment-field').selectOption('ice');
   await p.locator('#inspect-region').selectOption('1');await p.waitForFunction(()=>!document.querySelector('.model-point[data-region="1"]').hidden);
   const iceReading=p.locator('.model-point[data-region="1"] .point-val');const reading=await iceReading.innerText();
   if(active)assert.match(reading,/\d/,'active region has a finite ice stock');
   else assert.doesNotMatch(reading,/\d/,'an era without ice accounts must not display a numeric zero');
   const selected=p.locator('#hydro-sites button[data-region="2"]');await selected.focus();await p.keyboard.press('Enter');
   assert.equal(await selected.getAttribute('aria-pressed'),'true');assert.match(await p.locator('#hydro-name').innerText(),/Олимп/);
   assert.equal(await p.locator('#hydro-observed').isVisible(),true);assert.equal(await p.locator('#hydro-profile').isVisible(),true);
   const exposed=await p.locator('#subsurface').innerText();assert.doesNotMatch(exposed,/\b(?:NaN|undefined|Infinity)\b/);
   assert.equal(await p.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1),false);
   if(active){
    const ice=await p.locator('#hydro-ice').innerText();assert.match(ice,/\d/);
    assert.match(exposed,/кг\s*\/\s*м²/);assert.match(await p.locator('#hydro-gates').innerText(),/хим|питател|веществ|реагент/i);
    const fold=p.locator('#hydro-observed .hydro-fold').first();await fold.locator('summary').focus();await p.keyboard.press('Enter');
    assert.equal(await fold.evaluate(e=>e.open),true);assert((await p.locator('#hydro-flows dt').count())>=3);
    assert.equal(await p.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1),false);
    if(process.env.MARS_QA_DIR)await p.locator('#subsurface').screenshot({path:path.join(process.env.MARS_QA_DIR,'v4-columns-'+width+'.png')});
    await p.locator('#origin').click();assert.equal(await p.locator('#hydro-observed').isVisible(),true);
    assert.equal(await p.locator('#hydro-profile').isVisible(),true);assert.equal(await p.locator('#entries li[data-position=selected]').getAttribute('data-journal-key'),'genesis');assert(await p.locator('#entries li[data-position=later]').count()>0);
    await p.locator('#live').click();assert.equal(await p.locator('#hydro-ice').innerText(),ice,'read-only archive must not mutate regional stocks');
    assert.equal(await p.locator('#hydro-observed').isVisible(),true);
   }else if(process.env.MARS_QA_DIR){await p.locator('#subsurface').screenshot({path:path.join(process.env.MARS_QA_DIR,'v4-passport-'+width+'.png')});}
   assert.deepEqual(errors,[]);assert.deepEqual(outside,[]);
   console.log(`PASS v4 ${width}×${height} (virtual day ${age}): heat-map pixels + same-coordinate probe; ice/readiness vs archive absence; keyboard, responsive and same-origin assets`);
  }finally{await ctx.close();}
 }
}
// One actual-clock pass yields reviewable screenshots, not future test dates.
async function testDockActual(b,origin,url){
 const epoch=Date.parse('2026-12-25T17:18:24.945Z');
 const ctx=await b.newContext({viewport:{width:1366,height:900},reducedMotion:'reduce'});
 try{
  const p=await ctx.newPage(),errors=[];p.on('pageerror',e=>errors.push(String(e)));
  await p.route('**/*',r=>r.request().url().startsWith(origin+'/')?r.continue():r.abort());await p.goto(url);await p.waitForSelector('html[data-ready=true]');
  const current=await p.evaluate(()=>Date.now());assert(Math.abs(current-Date.now())<10000);
  const dock=p.locator('#archive-dock'),range=p.locator('#dock-range'),inline=p.locator('#archive-range');
  if(process.env.MARS_QA_DIR)await p.screenshot({path:path.join(process.env.MARS_QA_DIR,'v072-top-actual-1366.png')});
  await p.evaluate(()=>window.scrollTo(0,document.querySelector('#atmosphere').getBoundingClientRect().top+scrollY-135));await p.waitForFunction(()=>!document.querySelector('#archive-dock').hidden);
  assert.equal(await dock.isVisible(),true);assert.equal(await range.inputValue(),await inline.inputValue());
  assert(Number(await range.getAttribute('max'))<=Math.ceil((Date.now()-epoch)/1000),'actual user cannot scroll beyond current elapsed history');
  if(process.env.MARS_QA_DIR)await p.screenshot({path:path.join(process.env.MARS_QA_DIR,'v072-dock-actual-1366.png')});
  const pressure=await p.locator('#air-total').innerText();await range.evaluate(el=>{el.value=String(Math.floor(Number(el.max)/2));el.dispatchEvent(new Event('input',{bubbles:true}));});
  await p.waitForFunction(()=>document.querySelector('#mode-label').textContent==='АРХИВ');assert.notEqual(await p.locator('#air-total').innerText(),pressure);
  if(process.env.MARS_QA_DIR)await p.screenshot({path:path.join(process.env.MARS_QA_DIR,'v072-dock-actual-archive-1366.png')});
  await p.locator('#dock-now').click();assert.equal(await p.locator('#mode-label').innerText(),'СЕЙЧАС');assert.deepEqual(errors,[]);
  console.log('PASS v0.7.2 real current clock '+new Date(current).toISOString()+' on 1366×900, dock changes actual past and returns to live');
 }finally{await ctx.close();}
}

// Test old staggered forecast under the frozen fixture AND the current unified schedule.
// Future times are injected only into the explicit virtual browser contexts.
async function testV5(b,origin,url,unified=false){
 const epoch=Date.parse('2026-12-25T17:18:24.945Z'),intro=Date.parse('2026-12-26T04:42:17Z'),dayMs=86400000;
 const cases=unified?[[1440,900,60.25],[390,844,1.75],[320,760,.47],[1440,900,null]]:[[1440,900,60.25],[390,844,4.75],[320,760,3.75]];
 for(const [width,height,age] of cases){
  const ctx=await b.newContext({viewport:{width,height},reducedMotion:'reduce',hasTouch:width<500});
  try{
   const page=await ctx.newPage(),errors=[],outside=[],start=unified?1:4;
   if(age!==null)await ctx.addInitScript(ms=>{Date.now=()=>ms;},epoch+age*dayMs);
   page.on('pageerror',e=>errors.push(String(e)));page.on('response',r=>{if(r.status()>=400)errors.push(`${r.status()} ${r.url()}`);});
   await page.route('**/*',r=>{if(r.request().url().startsWith(origin+'/'))return r.continue();outside.push(r.request().url());return r.abort();});
   if(!unified)await useStaggeredV5Snapshot(page);
   await page.goto(url);await page.waitForSelector('html[data-ready=true]');
   const when=await page.evaluate(()=>Date.now()),active=(when-epoch)/dayMs>=start,estimate=unified&&!active&&when>=intro;
   if(age===null)assert(Math.abs(when-Date.now())<10000,'this live test does not mock time');
   const text=async id=>page.locator(id).innerText(),visible=async id=>page.locator(id).isVisible();
   const overflow=async()=>page.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1);
   const number=s=>Number(s.replaceAll('−','-').replaceAll(/[\s\u00a0\u202f]/g,'').replace(',','.'));
   await page.locator('#atmosphere').scrollIntoViewIfNeeded();
   const expected=await page.evaluate(async({when,base})=>{const [{createWorld},spec]=await Promise.all([import(base+'/src/world.js'),fetch(base+'/data/world.json').then(r=>r.json())]);const s=createWorld(spec).sample(when);return {P:s.pressure,O:s.oxygenMbar,share:s.oxygenPct,species:s.atmosphere?.diagnostics.species??null,chem:s.geochemistry?.sites[1]??null,hasWater:Boolean(s.hydrology)};},{when,base:origin+'/living-mars'});
   assert(Math.abs(number(await text('#air-total'))-expected.P)<.002,'global reference pressure');
   assert(Math.abs(number(await text('#air-o2-partial'))-expected.O)<.0002,'O2 partial pressure');
   assert(Math.abs(number(await text('#air-o2-percent'))-expected.share)<.002,'O2 molar %');
   assert.equal(await visible('#air-fluxes'),true);assert.equal(await visible('#air-reservoirs'),true);
   assert.equal(await visible('#chem-active'),true);assert.equal(await overflow(),false);
   assert.equal(await page.locator('#atmosphere').getAttribute('data-record'),active?'species':estimate?'estimate':'partial');
   assert.equal(await page.locator('#chemistry').getAttribute('data-record'),active?'chemistry':expected.hasWater?'water':'profile');
   assert.equal(await visible('#air-preview'),true);assert.equal(await visible('#hydro-preview'),true);
   const selected=page.locator('#hydro-sites button[data-region="1"]');await selected.focus();await page.keyboard.press('Enter');
   assert.equal(await selected.getAttribute('aria-pressed'),'true');assert.match(await text('#hydro-name'),/Эллада/);
   assert.match(await text('#chem-region'),/Эллада/i);
   if(active){
    const rows=await page.locator('#air-composition [role=row]').evaluateAll(rs=>rs.slice(1).map(r=>[r.querySelector('[role=rowheader]').innerText,...Array.from(r.querySelectorAll('[role=cell]'),c=>c.innerText)]));
    const symbols={co2:'CO₂',n2:'N₂',ar:'Ar',o2:'O₂',co:'CO'};
    assert.equal(rows.length,6,'five gas species plus the same unresolved-remainder slot in every chapter');assert.deepEqual(rows.at(-1).slice(1),['—','—']);
    for(const [key,symbol] of Object.entries(symbols)){const row=rows.find(r=>r[0].startsWith(symbol+' ·'));assert(row,symbol+' row present');const x=expected.species[key];
      assert(Math.abs(number(row[1])-x.partialMbar)<=Math.max(1e-6,x.partialMbar*.000066),'displayed partial matches '+symbol);
      assert(Math.abs(number(row[2].replace('%',''))-100*x.moleFraction)<=Math.max(1e-6,100*x.moleFraction*.000066),'displayed mole share matches '+symbol);
    }
    for(const id of ['#air-fluxes','#air-retention','#chem-active .chemistry-fold']){await page.locator(id+' summary').focus();await page.keyboard.press('Enter');assert.equal(await page.locator(id).evaluate(x=>x.open),true);}
    assert((await page.locator('#air-flow-table').innerText()).includes('CO₂'));
    assert((await page.locator('#chem-stocks').innerText()).length>40);
    const chemRows=await page.locator('#chem-flows > div').evaluateAll(rs=>rs.map(r=>[r.querySelector('dt').innerText,r.querySelector('dd').innerText]));
    const chemValue=(name)=>chemRows.find(r=>r[0]===name)?.[1];
    assert(Math.abs(number(chemValue('Жидкая вода').split(' ')[0])-expected.chem.liquidKgM2)<=Math.max(1e-6,expected.chem.liquidKgM2*.000066));
    assert.equal(chemValue('Кислотность pH'),'не оценена');
    if(expected.chem.liquidKgM2===0){assert.equal(chemValue('Активность воды'),'нет раствора');assert.equal(chemValue('Соль на кг воды'),'нет раствора');}
    assert.doesNotMatch(await text('#atmosphere'),/\b(?:NaN|undefined|Infinity)\b/);assert.doesNotMatch(await text('#chemistry'),/\b(?:NaN|undefined|Infinity)\b/);
    assert.equal(await overflow(),false);
    const mixture=await text('#air-composition'),chem=await text('#chem-flows');
    const tag=unified?age===null?'unified-live':'unified-synthetic':'v5-synthetic';
    if(process.env.MARS_QA_DIR){await page.locator('#atmosphere').screenshot({path:path.join(process.env.MARS_QA_DIR,tag+'-air-'+width+'.png')});await page.locator('#chemistry').screenshot({path:path.join(process.env.MARS_QA_DIR,tag+'-chem-'+width+'.png')});}
    const d=page.locator('#archive-day');await d.fill(unified?'1':'4');await d.press('Enter');
    await page.waitForFunction(()=>document.querySelector('#mode-label').textContent==='АРХИВ');
    assert.equal(await visible('#air-fluxes'),true);assert.equal(await visible('#air-reservoirs'),true);assert.equal(await visible('#chem-active'),true);
    assert.notEqual(await text('#air-composition'),mixture,'new gas mixture cannot be displayed in archive preceding v5');
    await missingGasFlows(page);
    await missingChemistry(page);
    await page.locator('#live').click();if(age!==null){assert.equal(await text('#air-composition'),mixture);assert.equal(await text('#chem-flows'),chem);}
    assert.equal(await visible('#air-reservoirs'),true);
   }else if(estimate){
    const table=page.locator('#air-composition [role=row]'),rows=await table.evaluateAll(rs=>rs.slice(1).map(r=>[r.querySelector('[role=rowheader]').innerText,...Array.from(r.querySelectorAll('[role=cell]'),c=>c.innerText)]));
    assert.equal(rows.length,6);assert.deepEqual(rows.pop().slice(1),['—','—']);const sum=rs=>rs.reduce((x,y)=>x+y,0);
    for(const [name,p,share] of rows){assert.equal(p.startsWith('≈'),!name.startsWith('O₂ ·'));assert.equal(share.startsWith('≈'),!name.startsWith('O₂ ·'));}
    assert(Math.abs(sum(rows.map(r=>number(r[1].replace('≈',''))))-expected.P)<.003,'scenario estimate preserves current total pressure');
    assert(Math.abs(sum(rows.map(r=>number(r[2].replace(/[≈%]/g,''))))-100)<.02);
    assert.match(await text('#air-preview'),/СЦЕНАРНАЯ ОЦЕНКА/);assert.match(await text('#preview-ice'),/^24\s*кг\/м²$/);assert.match(await text('#preview-salt'),/^0,24\s*кг\/м²$/);
    await missingGasFlows(page);await missingChemistry(page);
    if(process.env.MARS_QA_DIR){const tag=age===null?'unified-live':'unified-synthetic';await page.locator('#atmosphere').screenshot({path:path.join(process.env.MARS_QA_DIR,tag+'-air-'+width+'.png')});await page.locator('#subsurface').screenshot({path:path.join(process.env.MARS_QA_DIR,tag+'-water-'+width+'.png')});}
    await page.locator('#origin').click();assert.equal(await page.locator('#atmosphere').getAttribute('data-record'),'partial');
    assert.equal(await visible('#air-preview'),true);assert.equal(await visible('#hydro-preview'),true);assert.equal(await text('#preview-ice'),'24 кг/м²');assert.equal(await text('#preview-salt'),'0,24 кг/м²');assert.equal(await table.count(),7);
    await page.locator('#live').click();assert.equal(await page.locator('#atmosphere').getAttribute('data-record'),'estimate');assert.equal(await visible('#hydro-preview'),true);
   }else{
    await missingGasFlows(page);await missingChemistry(page);
   }
   assert.deepEqual(errors,[]);assert.deepEqual(outside,[]);
   console.log(`PASS ${unified?'unified':'staggered'} v5 ${width}×${height} (${age===null?'actual clock '+new Date(when).toISOString():'virtual day '+age}): pressure/oxygen vs model; atmosphere and chemistry, no future stock or flow after rewind, keyboard folds and region, no overflow/external network`);
  }finally{await ctx.close();}
 }
}

// Observer-control regressions introduced in 0.7.2. A fixed synthetic clock makes
// DOM coordinates and subday sampling repeatable; the production clock remains real.
async function testDock(b,origin,url){
 const epoch=Date.parse('2026-12-25T17:18:24.945Z'),daySec=86400,now=epoch+8.5*daySec*1000;
 for(const [width,height] of [[1440,900],[1366,900],[390,844],[320,760]]){
  const ctx=await b.newContext({viewport:{width,height},reducedMotion:'reduce',hasTouch:width<500});
  try{
   const page=await ctx.newPage(),errors=[],outside=[];
   await ctx.addInitScript(ms=>{Date.now=()=>ms;},now);
   page.on('pageerror',e=>errors.push(String(e)));page.on('response',r=>{if(r.status()>=400)errors.push(`${r.status()} ${r.url()}`);});
   await page.route('**/*',r=>{if(r.request().url().startsWith(origin+'/'))return r.continue();outside.push(r.request().url());return r.abort();});
   await page.goto(url);await page.waitForSelector('html[data-ready=true]');
   const dock=page.locator('#archive-dock'),range=page.locator('#dock-range'),inline=page.locator('#archive-range');
   const title=page.locator('#dock-time'),inlineTitle=page.locator('#archive-time');
   const tick=()=>page.evaluate(()=>new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(r))));
   const text=async id=>page.locator(id).innerText(),number=s=>Number(s.replaceAll('−','-').replaceAll(/[\s\u00a0\u202f]/g,'').replace(',','.'));
   const coords=()=>page.evaluate(()=>Object.fromEntries(['.eyebrow','h1','.lead','.chapter','.ticker','#viewport','#timeline','#archive-range'].map(k=>{const r=document.querySelector(k).getBoundingClientRect();return [k,[r.top+scrollY,r.left+scrollX,r.width,r.height]];})));
   const stable=(a,b,message)=>Object.keys(a).forEach(id=>a[id].forEach((v,i)=>assert(Math.abs(v-b[id][i])<=.75,`${width} ${message} ${id} axis ${i}: ${v} -> ${b[id][i]}`)));
   await tick();const baseline=await coords();assert.equal(await dock.isVisible(),false,'dock hidden when inline is not above viewport');
   for(const layer of ['elevation','thermal','environment','world']){
    await page.locator('#layer-switch button[data-layer='+layer+']').click();await tick();stable(baseline,await coords(),layer);
    if(layer==='environment')for(const field of ['water','ice','life','temperature']){await page.locator('#environment-field').selectOption(field);await tick();stable(baseline,await coords(),'environment '+field);}
   }
   const scrollToPanel=async id=>{await page.evaluate(id=>{const box=document.querySelector(id);window.scrollTo(0,box.getBoundingClientRect().top+scrollY-140);},id);await page.waitForFunction(()=>!document.querySelector('#archive-dock').hidden&&document.querySelector('#archive-dock').getBoundingClientRect().height>0);await tick();await page.evaluate(id=>{const box=document.querySelector(id),dock=document.querySelector('#archive-dock');window.scrollTo(0,box.getBoundingClientRect().top+scrollY-dock.getBoundingClientRect().bottom-8);},id);await tick();};
   const maybeScroll=()=>page.evaluate(()=>scrollY);
   const topRect=()=>dock.boundingBox();
   const sameCursor=async()=>{assert.equal(await range.inputValue(),await inline.inputValue(),'two inputs share the same cursor');assert.equal(await range.getAttribute('max'),await inline.getAttribute('max'));assert.equal(await title.innerText(),await inlineTitle.innerText());assert.equal(await page.locator('#dock-day').inputValue(),await page.locator('#archive-day').inputValue());};
   const expected=async seconds=>page.evaluate(async({when,base})=>{const [{createWorld},spec]=await Promise.all([import(base+'/src/world.js'),fetch(base+'/data/world.json').then(r=>r.json())]);const s=createWorld(spec).sample(when);return {P:s.pressure,O:s.oxygenMbar,ice:s.hydrology?.sites[1].ice,vapor:s.hydrology?.sites[1].vapor};},{when:epoch+seconds*1000,base:origin+'/living-mars'});
   const scrub=async seconds=>{await range.evaluate((el,v)=>{el.value=String(v);el.dispatchEvent(new Event('input',{bubbles:true}));},seconds);await tick();await sameCursor();};
   await scrollToPanel('#atmosphere');const box=await topRect();assert(box&&box.y>=-.5&&box.y<10,'dock is fixed to viewport top');assert(box.height<height*.35,'dock must leave meaningful room for observation');
   assert(await range.getAttribute('aria-label'),'sticky input accessible');assert(await range.getAttribute('aria-valuetext'),'sticky value accessible');await sameCursor();
   const screenStart=await maybeScroll(),presentAir=await text('#air-total'),presentIce=await text('#hydro-ice'),presentVapor=await text('#hydro-vapor');
   const selectedSeconds=3*daySec+12345;await scrub(selectedSeconds);assert.equal(Number(await range.inputValue()),selectedSeconds,'arbitrary subday scrub, not only an integer day');
   const historical=await expected(selectedSeconds);assert(Math.abs(number(await text('#air-total'))-historical.P)<.002);assert.notEqual(await text('#air-total'),presentAir);assert.match(await text('#mode-label'),/АРХИВ/);
   assert(Math.abs((await maybeScroll())-screenStart)<=2,'scrub may not jump page back to globe');
   // Exercise the real pointer/touch target, not only synthetic input dispatch.
   const track=await range.boundingBox();assert(track&&track.width>100);
   if(width<500)await page.touchscreen.tap(track.x+track.width*.70,track.y+track.height/2);
   else{await page.mouse.move(track.x+track.width*.36,track.y+track.height/2);await page.mouse.down();await page.mouse.move(track.x+track.width*.70,track.y+track.height/2,{steps:5});await page.mouse.up();}
   await tick();await sameCursor();assert(Number(await range.inputValue())>selectedSeconds,'actual scrub control selects a different time');
   assert(Math.abs((await maybeScroll())-screenStart)<=2,'physical scrub does not move reading position');
   await page.locator('#dock-day').fill('2');await page.locator('#dock-day').press('Enter');await tick();await sameCursor();assert.equal(Number(await range.inputValue()),daySec);
   await page.locator('#dock-next').click();await tick();await sameCursor();assert.equal(Number(await range.inputValue()),2*daySec);
   await page.locator('#dock-prev').click();await tick();await sameCursor();assert.equal(Number(await range.inputValue()),daySec);
   // Keyboard can use arbitrary range endpoints without moving the observer's viewport.
   await range.focus();await range.press('Home');await tick();await sameCursor();assert.equal(await range.inputValue(),'0');
   assert.equal(await page.locator('#atmosphere').getAttribute('data-record'),'partial');
   await range.press('End');await tick();await sameCursor();assert.equal(await range.inputValue(),await range.getAttribute('max'));
   assert(Number(await range.inputValue())<=Math.floor((now-epoch)/1000),'no future time allowed');
   // Stay in a lower section for actual hydrology calculations, not a mirrored visual only.
   await page.locator('#dock-now').click();await tick();await scrollToPanel('#subsurface');
   const hydroStart=await maybeScroll(),headingY=await page.locator('#subsurface').evaluate(e=>e.getBoundingClientRect().top),hydroSeconds=2*daySec+34567;await scrub(hydroSeconds);
   const historicalHydro=await expected(hydroSeconds);
   assert(Math.abs(number(await text('#hydro-ice'))-historicalHydro.ice)<.002);
   assert(Math.abs(number(await text('#hydro-vapor'))-historicalHydro.vapor)<.000005);assert.notEqual(await text('#hydro-vapor'),presentVapor);
   // Preceding gas/metric rows can gain a wrapped line on a narrow phone. Adjusting
   // scrollY to compensate is correct: the heading being read must not shift.
   const actualHeadingY=await page.locator('#subsurface').evaluate(e=>e.getBoundingClientRect().top),actualScrollY=await maybeScroll();
   assert(Math.abs(actualHeadingY-headingY)<=3,`historical hydrology heading jumped ${headingY} -> ${actualHeadingY}; scroll ${hydroStart} -> ${actualScrollY}`);
   assert.equal(await page.locator('#hydro-observed').isVisible(),true);
   // Cross the model-activation boundary while reading the lower section. The
   // bounded sticky cursor now removes earlier panels, so absolute scrollY must
   // legitimately compensate instead of abandoning the hydrology section.
   await scrub(Math.floor(.25*daySec));assert.equal(await page.locator('#hydro-observed').isVisible(),true);
   const pastHeadingY=await page.locator('#subsurface').evaluate(e=>e.getBoundingClientRect().top);
   assert(Math.abs(pastHeadingY-headingY)<=3,`day1 rewind must keep hydrology heading ${headingY} -> ${pastHeadingY}`);
   await scrub(hydroSeconds);assert.equal(await page.locator('#hydro-observed').isVisible(),true);
   const restoredHeadingY=await page.locator('#subsurface').evaluate(e=>e.getBoundingClientRect().top);
   assert(Math.abs(restoredHeadingY-headingY)<=3,'returning to the later chapter must retain the reading location');
   await page.locator('#dock-speed').selectOption('4');assert.equal(await page.locator('#archive-speed').inputValue(),'4');
   await page.locator('#dock-play').click();await page.waitForFunction(()=>Number(document.querySelector('#dock-range').value)>Number(document.querySelector('#dock-range').min));
   await page.waitForFunction(old=>Number(document.querySelector('#dock-range').value)>old,hydroSeconds);
   await page.locator('#dock-play').click();const pause=await range.inputValue();await page.waitForTimeout(300);assert.equal(await range.inputValue(),pause,'pause holds both sliders');await sameCursor();
   await page.locator('#dock-now').click();await tick();await sameCursor();assert.equal(await text('#air-total'),presentAir);assert.equal(await text('#hydro-ice'),presentIce);assert.equal(await text('#hydro-vapor'),presentVapor);
   assert(await page.locator('#dock-now').isDisabled());assert.equal(await text('#mode-label'),'СЕЙЧАС');
   if(process.env.MARS_QA_DIR)await page.screenshot({path:path.join(process.env.MARS_QA_DIR,'v072-dock-synthetic-'+width+'.png')});
   await page.evaluate(()=>window.scrollTo(0,0));await page.waitForFunction(()=>document.querySelector('#archive-dock').hidden);assert.equal(await dock.isVisible(),false);
   await page.locator('#fullscreen').click();await page.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='true');
   assert.equal(await dock.isVisible(),false,'fullscreen has one inline timeline, never a second offscreen dock');assert.equal(await inline.isVisible(),true);
   await page.keyboard.press('Escape');await page.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='false');
   assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1),false);
   assert.deepEqual(errors,[]);assert.deepEqual(outside,[]);
   console.log(`PASS v0.7.2 ${width}×${height}: stable hero across layers, sticky controls at lower sections, exact time/state sync, scroll retained, keyboard/playback/bounds, fullscreen, no overflow/error`);
  }finally{await ctx.close();}
 }
}

// The crater is pre-epoch fictional geography. It must not be a new journal event,
// climate forcing, mineral inventory, or edit of actual Viking/MOLA measurements.
async function testImpact(b,origin,url){
 const epoch=Date.parse('2026-12-25T17:18:24.945Z'),hour=3600000,center={lat:8.3,lon:165.4};
 for(const [width,height,actual] of [[1440,900,false],[390,844,false],[320,760,false],[1366,900,true]]){
  const ctx=await b.newContext({viewport:{width,height},reducedMotion:'reduce',hasTouch:width<500});
  try{
   const page=await ctx.newPage(),errors=[],outside=[],now=epoch+22*hour;
   if(!actual)await ctx.addInitScript(ms=>{Date.now=()=>ms;},now);
   page.on('pageerror',e=>errors.push(String(e)));page.on('response',r=>{if(r.status()>=400)errors.push(`${r.status()} ${r.url()}`);});
   await page.route('**/*',r=>{if(r.request().url().startsWith(origin+'/'))return r.continue();outside.push(r.request().url());return r.abort();});
   await page.goto(url);await page.waitForSelector('html[data-ready=true]');
   const wall=await page.evaluate(()=>Date.now());if(actual)assert(Math.abs(wall-Date.now())<10000);
   const globe=page.locator('#globe'),dialog=page.locator('#impact-dialog'),map=page.locator('#impact-detail-map');
   const attr=k=>globe.getAttribute('data-'+k),text=id=>page.locator(id).innerText();
   const snapshot=async()=>({time:await page.locator('#archive-range').inputValue(),mode:await text('#mode-label'),P:await text('#pressure'),T:await text('#temperature'),gas:await text('#gas-reserve'),heat:await text('#heat-reserve'),journal:await page.locator('#entries').innerText()});
   const point=async()=>({x:Number(await attr('impact-x')),y:Number(await attr('impact-y')),diam:Number(await attr('impact-diameter-px'))});
   const tick=()=>page.evaluate(()=>new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(r))));
   const centered=async()=>{await page.waitForFunction(()=>{const c=document.querySelector('#globe'),t=document.querySelector('#coord').textContent;return c.dataset.impactVisible==='true'&&c.dataset.layer==='world'&&/8\.3° С/.test(t)&&/165\.4° В/.test(t);});
    const p=await point(),size=await globe.evaluate(c=>({w:c.parentElement.clientWidth,h:c.parentElement.clientHeight}));
    assert(Math.abs(p.x-size.w/2)<2&&Math.abs(p.y-size.h/2)<2,'crater center projects to center of focused globe');
    const zoom=Number((await text('#zoom')).replace('%',''))/100,r=Math.max(70,Math.min(size.w*.447,size.h*.45)*zoom),trueDiam=2*r*Math.sin(6/3389.5);
    assert(Math.abs(p.diam-trueDiam)<.30&&p.diam>0&&p.diam<12,'12 km feature remains physically scaled on globe');return p;};
   const chooseArchive=async h=>{await page.locator('#archive-range').evaluate((e,sec)=>{e.value=String(sec);e.dispatchEvent(new Event('input',{bubbles:true}));},h*3600);await page.waitForFunction(ms=>Number(document.querySelector('#globe').dataset.solarInstant)===ms,epoch+h*hour);await tick();};
   const baseOrigin=await text('#origin-card');assert.match(baseOrigin,/вымышлен|сценар/i);assert.match(baseOrigin,/до начала отсч[её]та/i);
   assert.match(await text('#impact-location'),/8,3[^\d]+165,4/);assert.match(baseOrigin,/12\s*км/);
   assert.match(await text('#fracture-location'),/8,0[^\d]+165,8/);
   if(!actual)await chooseArchive(4);
   if(await page.locator('#impact-detail').evaluate(e=>e.tagName==='DETAILS'&&!e.open))await page.locator('#impact-detail > summary').click();
   await page.locator('#impact-detail-map').scrollIntoViewIfNeeded();
   await page.waitForFunction(()=>document.querySelector('#impact-detail-map').dataset.scenario==='fictional-crater');
   if(process.env.MARS_QA_DIR&&actual)await page.locator('#origin-card').screenshot({path:path.join(process.env.MARS_QA_DIR,'impact-actual-source-1366.png')});
   const before=await snapshot();await page.locator('#impact-focus').click();const daylight=await centered();
   const after=await snapshot();if(actual){assert.equal(before.mode,after.mode);assert.equal(before.journal,after.journal);}else assert.deepEqual(after,before,'camera focus must be a read-only observation, not a new event');
   assert.equal(await attr('impact-overlay'),'relief');assert.equal(await page.locator('#impact-point').isVisible(),true);
   assert(Number(await attr('impact-pixels'))>0,'actual body-fixed relief pixels exist at deep focus');
   if(!actual){
    assert(Number(await attr('impact-incidence'))>.9,'fixture clock illuminates the real crater location at day');
    // Independent spherical projection after a physical keyboard rotation. Coordinate
    // text is rounded to tenths, so compare to within 3 CSS pixels at deep zoom.
    await globe.focus();await page.keyboard.press('ArrowRight');await page.waitForFunction(old=>Math.abs(Number(document.querySelector('#globe').dataset.impactX)-old)>10,daylight.x);
    const moved=await point(),coord=(await text('#coord')).match(/(\d+(?:\.\d+)?)°\s*([СЮ])\s*\/\s*(\d+(?:\.\d+)?)°\s*([ВЗ])/);assert(coord);
    const rad=x=>Math.PI*x/180,tilt=rad(Number(coord[1])*(coord[2]==='С'?1:-1)),yaw=rad(Number(coord[3])*(coord[4]==='В'?1:-1));
    const la=rad(center.lat),dl=rad(center.lon)-yaw;
    const geom=await globe.evaluate(c=>({w:c.parentElement.clientWidth,h:c.parentElement.clientHeight}));const zoom=Number((await text('#zoom')).replace('%',''))/100,r=Math.max(70,Math.min(geom.w*.447,geom.h*.45)*zoom);
    const ex=geom.w/2+Math.cos(la)*Math.sin(dl)*r,ey=geom.h/2-(Math.sin(la)*Math.cos(tilt)-Math.cos(la)*Math.cos(dl)*Math.sin(tilt))*r;
    assert(Math.abs(moved.x-ex)<3&&Math.abs(moved.y-ey)<3,'scar moves with spherical latitude/longitude, not screen coordinates');
    await page.locator('#impact-point').focus();await page.keyboard.press('Enter');await centered();
    // A real height and a fictional scar are explicitly separate observations.
    await globe.focus();await page.keyboard.press('Enter');await page.waitForFunction(()=>document.querySelector('#probe-info').dataset.pinned==='true');
    assert(await page.locator('#probe-impact').isVisible());assert.match(await text('#probe-impact'),/сценар|вымышл/i);assert.match(await text('#probe-height'),/MOLA/);
    await page.keyboard.press('Escape');
    for(const layer of ['elevation','thermal','environment']){
     await page.locator('#layer-switch button[data-layer='+layer+']').click();await page.waitForFunction(l=>document.querySelector('#globe').dataset.layer===l,layer);
     const q=await point();assert(Math.abs(q.x-daylight.x)<2&&Math.abs(q.y-daylight.y)<2,'same geographic point on all layers');
     if(layer==='thermal'||layer==='elevation')assert.equal(await attr('impact-overlay'),'outline','instrument colors are not fictional relief');
    }
    await page.locator('#impact-focus-top').click();await centered();assert.equal(await attr('impact-overlay'),'relief');
    assert.deepEqual(await snapshot(),before,'switching maps changes neither science nor the observer clock');
    if(await page.locator('#fracture-point').isVisible()){
     await page.locator('#fracture-point').focus();await page.keyboard.press('Enter');await page.waitForFunction(()=>/8\.0° С/.test(document.querySelector('#coord').textContent)&&/165\.8° В/.test(document.querySelector('#coord').textContent));
     await page.locator('#impact-focus-top').click();await centered();assert.deepEqual(await snapshot(),before);
    }
   }
   // The explanatory inline relief remains separate and can still use the
   // archive Sun; the actual modal now opens real CTX with optional art.
   await map.scrollIntoViewIfNeeded();assert(await map.isVisible());
   assert.match(await page.locator('#impact-detail').innerText(),/сценарная реконструкция/i);assert.match(await page.locator('#impact-detail').innerText(),/40\s*км/);
   const digestMap=()=>map.evaluate(c=>{const a=c.getContext('2d').getImageData(0,0,c.width,c.height).data;let hash=2166136261,lo=255,hi=0;for(let i=0;i<a.length;i+=4){hash=Math.imul(hash^a[i],16777619)>>>0;lo=Math.min(lo,a[i]);hi=Math.max(hi,a[i]);}return{hash,contrast:hi-lo};});
   const relief=await digestMap();assert(relief.contrast>20,'the enlarged local plan paints a readable relief, not a blank frame');
   assert.equal(await map.getAttribute('data-scenario'),'fictional-crater');assert.equal(await map.getAttribute('data-span-km'),'40');assert.equal(await map.getAttribute('data-crater-diameter-km'),'12');assert.equal(await map.getAttribute('data-light'),'relief');
   if(process.env.MARS_QA_DIR&&actual)await page.screenshot({path:path.join(process.env.MARS_QA_DIR,'impact-actual-plan-1366.png')});
   await page.locator('#impact-detail [data-impact-light="solar"]').click();assert.equal(await page.locator('#impact-detail [data-impact-light="solar"]').getAttribute('aria-pressed'),'true');
   await tick();const solar=await digestMap();assert.equal(await map.getAttribute('data-light'),'solar');assert.notEqual(solar.hash,relief.hash,'the selected physical solar illumination is not just a label');
   await page.locator('#impact-plan-open').click();await page.waitForFunction(()=>document.querySelector('#impact-dialog').open&&document.querySelector('#ctx-view').dataset.ctxScenarioRendered==='true');assert(await dialog.isVisible());assert.equal(await page.locator('#ctx-scenario-toggle').getAttribute('aria-pressed'),'true');
   await page.keyboard.press('Escape');await page.waitForFunction(()=>!document.querySelector('#impact-dialog').open);
   if(actual){assert(Math.abs(wall-Date.now())<60000);if(process.env.MARS_QA_DIR)await page.locator('#planet-observer').screenshot({path:path.join(process.env.MARS_QA_DIR,'impact-actual-globe-1366.png')});}
   else{
    await chooseArchive(18);await centered();const night=await point();assert(Math.abs(night.x-daylight.x)<2&&Math.abs(night.y-daylight.y)<2&&Math.abs(night.diam-daylight.diam)<.25,'day/night does not move the pre-epoch crater');
    assert(Number(await attr('impact-incidence'))<-.9,'selected historic Sun correctly makes the location night');
    // At a distant real geographical feature the invented point must not remain at center.
    await page.locator('[data-layer=environment]').click();await page.locator('#inspect-region').selectOption('0');await page.locator('[data-layer=world]').click();await page.waitForFunction(()=>document.querySelector('#globe').dataset.impactVisible==='false');
    assert.equal(await page.locator('#impact-point').isVisible(),false);await globe.focus();await page.keyboard.press('Enter');await page.waitForFunction(()=>document.querySelector('#probe-info').dataset.pinned==='true');assert.equal(await page.locator('#probe-impact').isVisible(),false);
    await page.keyboard.press('Escape');await page.locator('#impact-focus').click();await centered();
    await page.locator('#world-impact-focus').click();await centered();
    // The scenario plan remains keyboard operable from full-screen globe.
    await page.locator('#fullscreen').click();await page.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='true');
    await page.locator('#impact-plan-open').click();await page.waitForFunction(()=>document.querySelector('#impact-dialog').open);assert(await page.locator('#ctx-view').isVisible());
    await page.keyboard.press('Escape');await page.waitForFunction(()=>!document.querySelector('#impact-dialog').open);
    assert.equal(await page.locator('#fullscreen').getAttribute('aria-pressed'),'true','Escape closes the plan first, not fullscreen beneath it');
    await page.keyboard.press('Escape');await page.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='false');
   }
   assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1),false);
   assert.deepEqual(errors,[]);assert.deepEqual(outside,[]);
   console.log(`PASS crater ${width}×${height} ${actual?'actual '+new Date(wall).toISOString():'synthetic day/night'}: labelled pre-epoch geometry, focus, archive unchanged, local plan, no false scientific record or UI errors`);
  }finally{await ctx.close();}
 }
}

// Immersive mode: all space goes to the globe, archive is the only persistent
// transport overlay, and detailed controls are revealed without resizing it.
async function testImmersive(b,origin,url){
 const epoch=Date.parse('2026-12-25T17:18:24.945Z'),daySec=86400,now=epoch+4.25*daySec*1000;
 const cases=[[1919,1079,true,false],[1440,900,true,false],[1919,1079,false,false],[390,844,false,false],[320,760,false,false],[844,390,false,false],[1919,1079,true,true]];
 for(const [width,height,native,actual] of cases){
  const ctx=await b.newContext({viewport:{width,height},reducedMotion:'reduce',hasTouch:width<500});
  try{
   const page=await ctx.newPage(),errors=[],outside=[];
   if(!native)await ctx.addInitScript(()=>{Element.prototype.requestFullscreen=undefined;});
   if(!actual)await ctx.addInitScript(ms=>{Date.now=()=>ms;},now);
   page.on('pageerror',e=>errors.push(String(e)));page.on('response',r=>{if(r.status()>=400)errors.push(`${r.status()} ${r.url()}`);});
   await page.route('**/*',r=>{if(r.request().url().startsWith(origin+'/'))return r.continue();outside.push(r.request().url());return r.abort();});
   await page.goto(url);await page.waitForSelector('html[data-ready=true]');
   const clock=await page.evaluate(()=>Date.now());if(actual)assert(Math.abs(clock-Date.now())<10000);
   const globe=page.locator('#globe'),box=page.locator('#planet-observer'),tools=page.locator('#fullscreen-tools'),menu=page.locator('#fullscreen-menu'),range=page.locator('#archive-range');
   const tick=()=>page.evaluate(()=>new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(r))));
   const txt=id=>page.locator(id).textContent();
   const rect=async id=>page.locator(id).evaluate(el=>{const r=el.getBoundingClientRect();return {x:r.x,y:r.y,w:r.width,h:r.height};});
   const camera=()=>rect('#globe');const original=await camera();const normalLayerParent=await page.locator('#layer-switch').evaluate(el=>el.parentElement.id);
   const normalControlsParent=await page.locator('#globe-controls').evaluate(el=>el.parentElement.id);
   const cursor=await range.inputValue(),mode=await txt('#mode-label'),notes=await txt('#entries');
   assert.equal(await tools.isVisible(),false);assert.equal(await page.locator('#fullscreen-exit').isVisible(),false);
   await page.locator('#fullscreen').click();await page.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='true');await tick();
   assert.equal(await box.evaluate(e=>document.fullscreenElement===e),native);if(!native)assert(await box.evaluate(e=>e.classList.contains('is-expanded')));
   const expanded=await camera(),timelineRect=await rect('#timeline'),win=await page.evaluate(()=>({w:innerWidth,h:innerHeight}));
   assert(expanded.w>=win.w*.98&&expanded.h>=win.h*.98&&expanded.y<=3&&expanded.x<=3,`${width} globe must fill nearly all viewport, measured ${JSON.stringify(expanded)}`);
   assert(timelineRect.h<=Math.min(height*.32,width<500?190:130)&&timelineRect.y+timelineRect.h<=win.h+1,'compact timeline overlays lower edge, does not consume viewport');
   assert.equal(await tools.isVisible(),true);assert.equal(await tools.getAttribute('aria-expanded'),'false');assert.equal(await menu.isVisible(),false);
   assert.equal(await page.locator('#fullscreen-exit').isVisible(),true);assert.equal(await page.locator('#archive-dock').isVisible(),false);
   for(const id of ['#layer-switch','#globe-controls','.layer-slot','#globe-help'])assert.equal(await page.locator(id).isVisible(),false,'default immersive chrome hides '+id);
   assert.equal(await page.locator('#impact-focus-top').isVisible(),true);assert.equal(await page.locator('#impact-plan-open').isVisible(),true);
   const sameView=async()=>{const r=await camera();assert(Math.abs(r.w-expanded.w)<1&&Math.abs(r.h-expanded.h)<1&&Math.abs(r.x-expanded.x)<1&&Math.abs(r.y-expanded.y)<1,'tools do not take space away from fullscreen globe');};
   if(actual){assert.equal(await txt('#mode-label'),'СЕЙЧАС');if(process.env.MARS_QA_DIR)await page.screenshot({path:path.join(process.env.MARS_QA_DIR,'v074-fullscreen-actual-1919.png')});}
   else{
    assert.equal(await range.inputValue(),cursor);assert.equal(await txt('#mode-label'),mode);assert.equal(await txt('#entries'),notes);
    await globe.focus();const startZoom=Number((await txt('#zoom')).replace('%',''));await page.keyboard.press('+');await page.waitForFunction(z=>Number(document.querySelector('#zoom').textContent.replace('%',''))>z,startZoom);
    await page.keyboard.press('Home');await page.waitForFunction(()=>document.querySelector('#zoom').textContent==='100%');await sameView();
    const scrubSec=1*daySec+12345;await range.evaluate((e,v)=>{e.value=String(v);e.dispatchEvent(new Event('input',{bubbles:true}));},scrubSec);await tick();assert.equal(Number(await range.inputValue()),scrubSec);assert.equal(await txt('#mode-label'),'АРХИВ');assert.match(await txt('#archive-time'),/ДЕНЬ 02/);await sameView();
    const track=await range.boundingBox();assert(track&&track.width>80);if(width<500)await page.touchscreen.tap(track.x+track.width*.70,track.y+track.height/2);else await page.mouse.click(track.x+track.width*.70,track.y+track.height/2);await tick();
    assert(Number(await range.inputValue())>scrubSec,'real fullscreen overlay pointer/touch changes the selected time');await sameView();
    await page.locator('#archive-day').fill('3');await page.locator('#archive-day').press('Enter');assert.equal(Number(await range.inputValue()),2*daySec);
    await range.focus();await range.press('End');assert.equal(await range.inputValue(),await range.getAttribute('max'));assert(Number(await range.inputValue())<=Math.floor((now-epoch)/1000));
    await page.locator('#archive-now').click();assert.equal(await txt('#mode-label'),'СЕЙЧАС');assert.equal(await range.inputValue(),cursor);assert.equal(await txt('#entries'),notes);
   }
   await tools.focus();await tools.press('Enter');await page.waitForFunction(()=>document.querySelector('#fullscreen-tools').getAttribute('aria-expanded')==='true');assert(await menu.isVisible());assert(await page.locator('#globe-controls').isVisible());assert(await page.locator('#layer-switch').isVisible());await sameView();
   const menuRect=await rect('#fullscreen-menu');assert(menuRect.y>=0&&menuRect.x>=0&&menuRect.x+menuRect.w<=win.w+1&&menuRect.y+menuRect.h<=win.h+1,'revealed controls fit viewport, including short landscape');
   if(actual&&process.env.MARS_QA_DIR)await page.screenshot({path:path.join(process.env.MARS_QA_DIR,'v074-tools-actual-1919.png')});
   if(!actual){
    for(const layer of ['elevation','thermal','environment','world']){await page.locator('#layer-switch button[data-layer='+layer+']').click();await page.waitForFunction(l=>document.querySelector('#globe').dataset.layer===l,layer);assert(await menu.isVisible());await sameView();}
    const z=await txt('#zoom');await page.locator('#plus').click();assert.notEqual(await txt('#zoom'),z);await page.locator('#minus').click();assert.equal(await txt('#zoom'),z);
    await page.locator('#rotate').click();assert.equal(await page.locator('#rotate').getAttribute('aria-pressed'),'true');await page.locator('#rotate').click();assert.equal(await page.locator('#rotate').getAttribute('aria-pressed'),'false');await page.locator('#reset').click();await sameView();
    if(await page.locator('#fullscreen-site').isVisible()){const opt=await page.locator('#fullscreen-site option').evaluateAll(os=>os.filter(o=>!o.disabled&&o.value&&/Эллада/i.test(o.textContent)).map(o=>o.value));assert(opt.length,'fullscreen menu has atlas locations');await page.locator('#fullscreen-site').selectOption(opt[0]);await page.waitForFunction(()=>/42\.4° Ю/.test(document.querySelector('#coord').textContent));assert.equal(await menu.isVisible(),false,'site navigation returns to clear globe');await showFullscreenTools(page);}
   }
   await page.locator('#fullscreen-menu-close').click();assert.equal(await menu.isVisible(),false);assert.equal(await tools.getAttribute('aria-expanded'),'false');await sameView();assert.equal(await globe.isVisible(),true);
   // The existing crater shortcuts must work with tools collapsed, including the
   // enlarged plan. Esc first closes the plan, then exits immersive view.
   await page.locator('#impact-focus-top').click();await page.waitForFunction(()=>document.querySelector('#globe').dataset.impactVisible==='true'&&/165\.4° В/.test(document.querySelector('#coord').textContent));await sameView();
   await page.locator('#impact-plan-open').click();await page.waitForFunction(()=>document.querySelector('#impact-dialog').open&&document.querySelector('#ctx-map').dataset.state==='ready');
   const plan=await rect('#impact-dialog');assert(plan.x>=0&&plan.y>=0&&plan.x+plan.w<=win.w+1&&plan.y+plan.h<=win.h+1);
   if(actual&&process.env.MARS_QA_DIR)await page.screenshot({path:path.join(process.env.MARS_QA_DIR,'v074-crater-plan-actual-1919.png')});
   await page.keyboard.press('Escape');await page.waitForFunction(()=>!document.querySelector('#impact-dialog').open);assert.equal(await page.locator('#fullscreen').getAttribute('aria-pressed'),'true');
   if(actual)await page.locator('#fullscreen-exit').click();else await page.keyboard.press('Escape');
   await page.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='false');await tick();
   assert.equal(await tools.isVisible(),false);assert.equal(await menu.isVisible(),false);assert.equal(await page.locator('#layer-switch').evaluate(el=>el.parentElement.id),normalLayerParent);assert.equal(await page.locator('#globe-controls').evaluate(el=>el.parentElement.id),normalControlsParent);
   const restored=await camera();assert(Math.abs(restored.w-original.w)<=1&&Math.abs(restored.h-original.h)<=1,'normal globe layout restored');
   assert.equal(await txt('#entries'),notes);if(!actual){assert.equal(await range.inputValue(),cursor);assert.equal(await txt('#mode-label'),mode);}
   assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1),false);
   assert.deepEqual(errors,[]);assert.deepEqual(outside,[]);
   console.log(`PASS immersive ${width}×${height} ${native?'native':'fallback'} ${actual?'actual '+new Date(clock).toISOString():'synthetic'}: globe ${Math.round(expanded.w)}×${Math.round(expanded.h)}, archive overlay, reveal/camera/crater/modal/keyboard, restoration`);
  }finally{await ctx.close();}
 }
}

// Render-budget regression. Timing results belong to a separate controlled
// benchmark; this checks deterministic quality transitions, not a flaky FPS bar.
async function testMotionBudget(b,origin,url){
 const epoch=Date.parse('2026-12-25T17:18:24.945Z'),now=epoch+4*3600000;
 for(const [width,height] of [[1919,1079],[390,844]]){
  const ctx=await b.newContext({viewport:{width,height},deviceScaleFactor:1,reducedMotion:'reduce',hasTouch:width<500});
  try{
   const page=await ctx.newPage(),errors=[],outside=[];await ctx.addInitScript(ms=>{Date.now=()=>ms;},now);if(width<500)await ctx.addInitScript(()=>{Element.prototype.requestFullscreen=undefined;});
   page.on('pageerror',e=>errors.push(String(e)));page.on('response',r=>{if(r.status()>=400)errors.push(`${r.status()} ${r.url()}`);});await page.route('**/*',r=>{if(r.request().url().startsWith(origin+'/'))return r.continue();outside.push(r.request().url());return r.abort();});
   await page.goto(url);await page.waitForSelector('html[data-ready=true]');await page.locator('#fullscreen').click();await page.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='true');
   const globe=page.locator('#globe'),box=await globe.boundingBox(),mid={x:box.x+box.width/2,y:box.y+box.height/2};assert.equal(box.width,width);assert.equal(box.height,height);
   // Capture each finished paint in-page before gestures begin. Polling only
   // the live mode from the driver can miss a legitimate short preview.
   await globe.evaluate(c=>{window.motionFrames=[];window.motionEvents=[];document.addEventListener('wheel',e=>window.motionEvents.push({target:e.target.id,delta:e.deltaY}),true);new MutationObserver(()=>{window.motionFrames.push({mode:c.dataset.renderMode,serial:Number(c.dataset.renderSerial),w:c.width,h:c.height,cssW:c.clientWidth,cssH:c.clientHeight});}).observe(c,{attributes:true,attributeFilter:['data-render-serial']});});
   const reading=()=>globe.evaluate(c=>({mode:c.dataset.renderMode,serial:Number(c.dataset.renderSerial),w:c.width,h:c.height,cssW:c.clientWidth,cssH:c.clientHeight,pixW:Number(c.dataset.renderWidth),pixH:Number(c.dataset.renderHeight),detail:Number(c.dataset.detailTiles),x:Number(c.dataset.impactX),y:Number(c.dataset.impactY),temp:Number(c.dataset.centerThermalC),instant:Number(c.dataset.solarInstant)}));
   const settle=async zoom=>{await page.waitForFunction(zoom=>{const c=document.querySelector('#globe'),z=document.querySelector('#zoom').textContent;return c.dataset.renderMode==='settled'&&(zoom===null||z===zoom);},zoom,{timeout:15000});const r=await reading(),z=Number((await page.locator('#zoom').textContent()).replace('%',''))/100,edge=Math.min(Math.max(width,height),z>1.5?1600:1000);assert.equal(Math.max(r.w,r.h),edge,'same old settled raster budget');assert.equal(r.w,r.pixW);assert.equal(r.h,r.pixH);assert.equal(r.cssW,width);assert.equal(r.cssH,height);return r;};
   const moving=async old=>{try{await page.waitForFunction(s=>window.motionFrames.some(x=>x.mode==='interactive'&&x.serial>s),old,{timeout:5000});}catch(e){console.error('Motion debug',width,old,await reading(),await page.evaluate(()=>({frames:window.motionFrames.slice(-15),events:window.motionEvents,zoom:document.querySelector('#zoom').textContent})));throw e;}const r=await page.evaluate(s=>window.motionFrames.find(x=>x.mode==='interactive'&&x.serial>s),old);assert.equal(Math.max(r.w,r.h),width>700?600:520);assert.equal(r.cssW,width);assert.equal(r.cssH,height);return r;};
   const livePressure=await page.locator('#pressure').textContent(),liveNotes=await page.locator('#entries').textContent();let r=await settle('100%');
   if(width<500){
    const cdp=await ctx.newCDPSession(page);await cdp.send('Input.dispatchTouchEvent',{type:'touchStart',touchPoints:[{x:mid.x-55,y:mid.y,id:1},{x:mid.x+55,y:mid.y,id:2}]});
    await cdp.send('Input.dispatchTouchEvent',{type:'touchMove',touchPoints:[{x:mid.x-80,y:mid.y,id:1},{x:mid.x+80,y:mid.y,id:2}]});
    await cdp.send('Input.dispatchTouchEvent',{type:'touchMove',touchPoints:[{x:mid.x-125,y:mid.y,id:1},{x:mid.x+125,y:mid.y,id:2}]});
    await moving(r.serial);await cdp.send('Input.dispatchTouchEvent',{type:'touchEnd',touchPoints:[]});await cdp.detach();r=await settle(null);assert(Number((await page.locator('#zoom').textContent()).replace('%',''))>130,'real two-finger pinch changes CSS camera scale');
    await globe.focus();await page.keyboard.press('Home');r=await settle('100%');
   }
   await page.mouse.move(mid.x,mid.y);await page.waitForFunction(()=>document.querySelector('#probe-height').textContent.includes('Высота MOLA'));
   // A real wheel burst makes transient preview observation deterministic even
   // when the first event arrives during the cold MOLA/texture callback.
   for(let i=0;i<4;i++){await page.mouse.wheel(0,-141);await page.waitForTimeout(24);}await moving(r.serial);for(let i=0;i<8;i++){await page.mouse.wheel(0,-141);await page.waitForTimeout(24);}
   await page.waitForFunction(()=>document.querySelector('#map-detail').dataset.state==='ready',null,{timeout:20000});r=await settle('1280%');assert(r.detail>0,'fine real imagery restored after the fast preview');
   const stopped=r.serial;for(let i=0;i<8;i++){await page.mouse.wheel(0,-110);await page.waitForTimeout(20);}await page.waitForTimeout(350);r=await reading();assert.equal(r.serial,stopped,'repeated wheel at clamped max never repaints');assert.equal(r.mode,'settled');
   await page.mouse.move(mid.x,mid.y);await page.mouse.down();await page.mouse.move(mid.x+50,mid.y+20,{steps:2});await moving(stopped);await page.mouse.up();r=await settle('1280%');assert(r.serial>stopped);
   await page.locator('#impact-focus-top').click();await page.waitForFunction(()=>document.querySelector('#globe').dataset.impactVisible==='true'&&/165\.4° В/.test(document.querySelector('#coord').textContent));await page.waitForFunction(()=>document.querySelector('#map-detail').dataset.state==='ready',null,{timeout:20000});r=await settle('1280%');assert(Math.abs(r.x-width/2)<2&&Math.abs(r.y-height/2)<2,'precise scenario marker survives adaptive resolution');
   await showFullscreenTools(page);await page.locator('#layer-switch button[data-layer="thermal"]').click();await page.locator('#fullscreen-menu-close').click();await page.waitForFunction(()=>document.querySelector('#globe').dataset.layer==='thermal');r=await settle('1280%');assert(Number.isFinite(r.temp));
   await globe.focus();await page.keyboard.press('Enter');await page.waitForFunction(()=>document.querySelector('#probe-info').dataset.pinned==='true');const label=await page.locator('#probe-temp').innerText();const measured=Number((label.replaceAll('−','-').match(/-?\d+(?:[,.]\d+)?/)||[])[0]?.replace(',','.'));assert(Math.abs(measured-r.temp)<=.51,'thermal probe agrees with the settled scientific color field');
   const range=page.locator('#archive-range');await range.evaluate(el=>{el.value=String(Math.floor(Number(el.max)/2));el.dispatchEvent(new Event('input',{bubbles:true}));});await page.waitForFunction(()=>Number(document.querySelector('#globe').dataset.solarInstant)===Date.parse('2026-12-25T19:18:24.945Z'));const past=await settle('1280%');assert(Math.abs(past.x-r.x)<1&&Math.abs(past.y-r.y)<1);
   await page.locator('#archive-now').click();await page.waitForFunction(ms=>Number(document.querySelector('#globe').dataset.solarInstant)===ms,now);await settle('1280%');assert.equal(await page.locator('#pressure').textContent(),livePressure);assert.equal(await page.locator('#entries').textContent(),liveNotes);
   await page.keyboard.press('Escape');await page.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='false');assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1),false);
   assert.deepEqual(errors,[]);assert.deepEqual(outside,[]);console.log(`PASS render budget ${width}×${height}: live wheel/pinch/drag preview -> full detailed settled raster; clamp no repaint, coordinate/thermal/clock invariants`);
  }finally{await ctx.close();}
 }
}

// A real requestAnimationFrame timestamp is for the animation frame, not
// necessarily for the instant its callback actually starts. In 0.7.5 a late
// settle timer could render the 600 px preview again, clear `dirty`, and never
// recover on a paused archive. The test injects precisely one stale timestamp
// into the real draw callback; it does not fake any world clock or frame.
async function testSettlingRace(b,origin,url){
 const epoch=Date.parse('2026-12-25T17:18:24.945Z');
 for(const [width,height,dpr] of [[1919,1079,1],[1440,900,2]]){
  const ctx=await b.newContext({viewport:{width,height},deviceScaleFactor:dpr,reducedMotion:'no-preference'});
  try{
   const p=await ctx.newPage(),errors=[],outside=[];
   p.on('pageerror',e=>errors.push(String(e)));p.on('response',r=>{if(r.status()>=400)errors.push(`${r.status()} ${r.url()}`);});await p.route('**/*',r=>{if(r.request().url().startsWith(origin+'/'))return r.continue();outside.push(r.request().url());return r.abort();});
   await ctx.addInitScript(()=>{
    const nativeRAF=requestAnimationFrame.bind(window);
    window.renderClockQA={armed:false,lastWheel:0,settleMs:180,injected:[],paints:[]};
    const qa=window.renderClockQA;
    addEventListener('wheel',e=>{if(e.target.id==='globe'&&qa.armed)qa.lastWheel=performance.now();},true);
    window.requestAnimationFrame=cb=>nativeRAF(timestamp=>{
     const now=performance.now();
     if(qa.armed&&qa.lastWheel&&cb.name==='draw'&&now-qa.lastWheel>=qa.settleMs){
      // Deadline already passed in the actual callback, but this frame still
      // carries a timestamp nominally from before the end of the hold.
      const stale=qa.lastWheel+qa.settleMs*.7;
      qa.injected.push({now,timestamp,stale,lastWheel:qa.lastWheel});qa.armed=false;return cb(stale);
     }
     return cb(timestamp);
    });
    document.addEventListener('DOMContentLoaded',()=>{const c=document.querySelector('#globe');new MutationObserver(()=>qa.paints.push({mode:c.dataset.renderMode,width:c.width,height:c.height,serial:Number(c.dataset.renderSerial),instant:Number(c.dataset.solarInstant)})).observe(c,{attributes:true,attributeFilter:['data-render-serial']});});
   });
   await p.goto(url);await p.waitForSelector('html[data-ready=true]');
   const current=await p.evaluate(()=>Date.now());assert(Math.abs(current-Date.now())<10000);
   await p.locator('#fullscreen').click();await p.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='true');const c=p.locator('#globe'),box=await c.boundingBox(),mid={x:box.x+box.width/2,y:box.y+box.height/2};assert.equal(box.width,width);assert.equal(box.height,height);
   await p.locator('#impact-focus-top').click();
   const stable=async ms=>p.waitForFunction(ms=>{const c=document.querySelector('#globe');return c.dataset.renderMode==='settled'&&document.querySelector('#zoom').textContent==='1280%'&&document.querySelector('#rotate').getAttribute('aria-pressed')==='false'&&document.querySelector('#map-detail').dataset.state==='ready'&&Number(c.dataset.detailTiles)>0&&/8\.3° С.*165\.4° В/.test(document.querySelector('#coord').textContent)&&(ms==null||Number(c.dataset.solarInstant)===ms);},ms,{timeout:15000});
   await stable(null);await p.waitForTimeout(1200);await stable(null);
   await p.locator('#archive-range').evaluate(e=>{e.value='0';e.dispatchEvent(new Event('input',{bubbles:true}));});await stable(epoch);
   assert.equal(await p.locator('#mode-label').textContent(),'АРХИВ');
   const visual=()=>c.evaluate(el=>({width:el.width,height:el.height,serial:Number(el.dataset.renderSerial),mode:el.dataset.renderMode,instant:Number(el.dataset.solarInstant),x:Number(el.dataset.impactX),y:Number(el.dataset.impactY),png:el.toDataURL('image/png')}));
   const before=await visual(),P=await p.locator('#pressure').textContent(),notes=await p.locator('#entries').textContent();
   assert.equal(Math.max(before.width,before.height),Math.min(1600,Math.max(width,height)*dpr));
   await p.mouse.move(mid.x-200,mid.y+180);
   for(let i=0;i<12;i++){await p.mouse.wheel(0,-120);await p.waitForTimeout(20);}
   await p.evaluate(async base=>{const mod=await import(base+'/src/globe.js');renderClockQA.settleMs=mod.MOTION_SETTLE_MS;renderClockQA.armed=true;renderClockQA.lastWheel=0;},origin+'/living-mars');
   await p.mouse.wheel(0,120);await p.waitForTimeout(70);await p.mouse.wheel(0,-120);
   await p.waitForFunction(()=>renderClockQA.injected.length===1,null,{timeout:6000});
   // This is the previously failing case. No time advance, spin, resize or
   // additional mouse event may accidentally rescue the paused preview.
   await stable(epoch);const after=await visual();assert(after.serial>before.serial);
   assert.equal(after.width,before.width);assert.equal(after.height,before.height);assert.equal(after.png,before.png,'precisely the pre-gesture full-resolution geographic raster must be restored');
   assert.equal(after.x,before.x);assert.equal(after.y,before.y);assert.equal(after.instant,epoch);
   assert.equal(await p.locator('#pressure').textContent(),P);assert.equal(await p.locator('#entries').textContent(),notes);
   const injection=await p.evaluate(()=>renderClockQA.injected[0]);assert(injection.now>injection.stale);
   assert.equal(await p.locator('#archive-range').inputValue(),'0');
   await p.locator('#archive-play').click();await p.waitForTimeout(900);await p.locator('#archive-play').click();await stable(null);assert.equal(await p.locator('#mode-label').textContent(),'АРХИВ');
   await p.locator('#archive-now').click();await stable(null);assert.equal(await p.locator('#mode-label').textContent(),'СЕЙЧАС');
   await p.locator('#fullscreen-exit').click();await p.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='false');
   assert.equal(await p.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1),false);
   assert.deepEqual(errors,[]);assert.deepEqual(outside,[]);
   console.log(`PASS stale-frame quality ${width}×${height} DPR${dpr}: authoritative settle after one late callback in archive (exact before/after PNG); live/default motion and playback pause recover, no changed world`);
  }finally{await ctx.close();}
 }
}

// Q-02 adds an explanatory context, not a global energy solver or a new
// chapter. Verify the displayed values against the existing selected snapshot,
// including the boundary between the total-pressure and species-ledger proxies.
async function testEnergyDiagnostic(b,origin,url){
 const epoch=Date.parse('2026-12-25T17:18:24.945Z'),daySec=86400;
 for(const [width,height,age] of [[1440,900,null],[390,844,1.3]]){
  const ctx=await b.newContext({viewport:{width,height},reducedMotion:'reduce'});
  try{
   if(age!==null)await ctx.addInitScript(ms=>{Date.now=()=>ms;},epoch+age*daySec*1000);
   const p=await ctx.newPage(),errors=[],outside=[];p.on('pageerror',e=>errors.push(String(e)));p.on('response',r=>{if(r.status()>=400)errors.push(`${r.status()} ${r.url()}`);});await p.route('**/*',r=>{if(r.request().url().startsWith(origin+'/'))return r.continue();outside.push(r.request().url());return r.abort();});
   await p.goto(url);await p.waitForSelector('html[data-ready=true]');const now=await p.evaluate(()=>Date.now());if(age===null)assert(Math.abs(now-Date.now())<10000);
   const box=p.locator('#energy-budget');await box.locator(':scope > summary').click();assert.equal(await box.evaluate(e=>e.open),true);
   const txt=id=>p.locator(id).innerText(),num=s=>Number((s.replaceAll('−','-').replaceAll(/[\u00a0\u202f]/g,'').match(/[+-]?\d+(?:[,.]\d+)?/)||[])[0]?.replace(',','.'));
   const sameSnapshot=async(ms,mode)=>{
    const expected=await p.evaluate(async({ms,base})=>{const [{createWorld},spec]=await Promise.all([import(base+'/src/world.js'),fetch(base+'/data/world.json').then(r=>r.json())]);const s=createWorld(spec).sample(ms);return {day:s.day,d:s.daily,heat:s.geology.heat,pressure:s.pressure,living:s.living};},{ms,base:origin+'/living-mars'});
    assert.equal(await box.getAttribute('data-basis'),expected.d.engine==='climate-v5'?'co2-partial-pressure':'total-pressure');
    const label=await txt('#energy-time');assert(label.includes(String(expected.day+1).padStart(2,'0'))&&label.includes(mode==='live'?'СЕЙЧАС':'АРХИВ'));
    for(const [id,key] of [['energy-model-direct','heat'],['energy-model-greenhouse','greenhouse'],['energy-model-cooling','cooling'],['energy-model-total','temperature']])assert(Math.abs(num(await txt('#'+id))-expected.d[key])<=.000001,`${id} matches selected daily proxy, not a physical watt flux`);
    assert(Math.abs(num(await txt('#energy-remaining'))-expected.heat)<=.02);
    for(const id of ['#energy-geological-flux','#energy-net-flux','#energy-reservoir-j'])assert.match(await txt(id),/не рассчитан/);
    const solar=[num(await txt('#energy-incoming')),num(await txt('#energy-reflected')),num(await txt('#energy-absorbed'))];
    assert(Math.abs(solar[0]-586.2/4)<=.0051);assert(Math.abs(solar[1]+solar[2]-solar[0])<=.011);
    assert.match(await txt('#energy-emitted-reference'),/111,7\s*±\s*2,4/);
    assert.equal(expected.living,0);assert(Math.abs(num(await txt('#pressure'))-expected.pressure)<.002);assert.doesNotMatch(await box.innerText(),/\b(?:NaN|undefined|Infinity)\b/);
    assert.equal(await p.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1),false);
   };
   await sameSnapshot(now,'live');
   if(age===null&&process.env.MARS_QA_DIR)await box.screenshot({path:path.join(process.env.MARS_QA_DIR,'q02-energy-actual-1440.png')});
   await box.scrollIntoViewIfNeeded();await p.waitForFunction(()=>!document.querySelector('#archive-dock').hidden);
   const scrub=async seconds=>{await p.locator('#dock-range').evaluate((e,seconds)=>{e.value=String(seconds);e.dispatchEvent(new Event('input',{bubbles:true}));},seconds);await sameSnapshot(epoch+seconds*1000,'archive');assert.equal(await p.locator('#archive-range').inputValue(),String(seconds));};
   const max=Number(await p.locator('#dock-range').getAttribute('max'));
   if(max>daySec+30)await scrub(daySec+30);await scrub(0);assert.equal(await box.getAttribute('data-basis'),'total-pressure');
   await p.locator('#dock-now').click();await sameSnapshot(age===null?await p.evaluate(()=>Date.now()):now,'live');
   assert.deepEqual(errors,[]);assert.deepEqual(outside,[]);console.log(`PASS Q-02 energy ${width}×${height}: live and archive diagnostics match old world, honest unknowns, no energy/state mutation or external loads`);
  }finally{await ctx.close();}
 }
}

// Real 12k source level. Assert transport/visible coverage, not just a label.
// A missing fine image must leave an honestly labeled, usable 6k fallback.
async function testFineDetail(b,origin,url){
 const epoch=Date.parse('2026-12-25T17:18:24.945Z'),sourceKm=2*Math.PI*3389.5/12288;
 for(const [width,height,dpr,missing] of [[1919,1079,1,false],[390,844,2,false],[1440,900,1,true]]){
  const ctx=await b.newContext({viewport:{width,height},deviceScaleFactor:dpr,reducedMotion:'reduce',hasTouch:width<500});
  try{
   if(width<500)await ctx.addInitScript(()=>{Element.prototype.requestFullscreen=undefined;window.Worker=undefined;});
   const p=await ctx.newPage(),errors=[],outside=[],fineRequests=[],blocked=[];
   p.on('pageerror',e=>errors.push(String(e)));p.on('response',r=>{if(r.status()>=400)errors.push(`${r.status()} ${r.url()}`);});
   const fine=/\/assets\/detail-fine\/\d+-\d+\.webp(?:\?|$)/;
   await ctx.route('**/*',r=>{const u=r.request().url();if(!u.startsWith(origin+'/')){outside.push(u);return r.abort();}if(fine.test(u)){fineRequests.push(u.split('/').at(-1));if(missing){blocked.push(u);return r.abort();}}return r.continue();});
   await p.goto(url);await p.waitForSelector('html[data-ready=true]');
   await p.waitForFunction(()=>document.querySelector('#globe').dataset.renderMode==='settled');
   assert.equal(fineRequests.length,0,'no fine atlas downloads at overview/initial paint');
   assert.equal(await p.locator('#map-scale').isVisible(),false);assert.equal(await p.locator('#globe').getAttribute('data-detail-level'),'overview');
   await p.locator('#fullscreen').click();await p.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='true');const c=p.locator('#globe'),box=await c.boundingBox(),mid={x:box.x+box.width/2,y:box.y+box.height/2};assert.equal(box.width,width);assert.equal(box.height,height);
   await p.locator('#archive-range').evaluate(e=>{e.value='0';e.dispatchEvent(new Event('input',{bubbles:true}));});
   const state=()=>p.evaluate(()=>{const c=document.querySelector('#globe'),d=c.dataset;return {mode:d.renderMode,serial:+d.renderSerial,zoom:document.querySelector('#zoom').textContent,coord:document.querySelector('#coord').textContent,tier:d.detailLevel,requested:d.detailRequested,status:d.detailStatus,coverage:+d.detailFineCoverage,fine:+d.detailFineTiles,needed:+d.detailFineNeeded,cache:+d.detailFineCache,bytes:+d.detailFineBytes,inflight:+d.detailFineInflight,weight:+d.detailFineWeight,worker:d.detailWorker,source:+d.sourcePixelKm,kmPerPixel:+d.kmPerCssPixel,x:+d.impactX,y:+d.impactY,instant:+d.solarInstant,w:c.width,h:c.height};});
   const waitLOD=async()=>{await p.waitForFunction(missing=>{const d=document.querySelector('#globe').dataset;return d.renderMode==='settled'&&d.detailRequested==='mdim-12k'&&d.detailStatus===(missing?'partial':'ready')&&+d.detailFineInflight===0;},missing,{timeout:25000});const r=await state();assert.equal(r.zoom,'1280%');assert(r.cache<=16&&r.inflight<=2);assert.equal(r.bytes,r.cache*1536**2);assert.equal(r.instant,epoch);return r;};
   const pressure=await p.locator('#pressure').textContent(),notes=await p.locator('#entries').textContent();
   await p.locator('#impact-focus-top').click();await p.waitForFunction(()=>/8\.3° С.*165\.4° В/.test(document.querySelector('#coord').textContent));const first=await waitLOD();
   assert(Math.abs(first.x-width/2)<2&&Math.abs(first.y-height/2)<2,'correct body-locked crater coordinates at new max');
   assert(first.needed>0&&first.needed<=8);assert(fineRequests.length>0&&new Set(fineRequests).size<=8,'only visible fine tiles requested; never the full 32-tile atlas');
   assert.equal(Math.max(first.w,first.h),Math.min(1600,Math.max(width,height)*dpr));
   const scale=await p.locator('#map-scale').evaluate(e=>({km:+e.dataset.km,kmPerPixel:+e.dataset.kmPerPixel,line:e.querySelector('#map-scale-line').getBoundingClientRect().width,visible:!e.hidden}));
   const expectedScale=3389.5/(Math.min(width*.447,height*.45)*12.8);
   assert(scale.visible&&Math.abs(scale.kmPerPixel-expectedScale)<1e-10);assert(Math.abs(first.kmPerPixel-expectedScale)<1e-10);assert(Math.abs(scale.line*expectedScale-scale.km)<expectedScale,'central scale bar correctly measures its CSS pixels');
   const sourceText=await p.locator('#map-scale-source').innerText();
   if(missing){
    assert(blocked.length>0);assert.equal(first.coverage,0);assert.equal(first.fine,0);assert.equal(first.tier,'mdim-6k');assert.match(sourceText,/6K/i);assert.doesNotMatch(sourceText,/12K/i);assert.match(sourceText,/частично/i);
    assert(Math.abs(first.source-sourceKm*2)<1e-9);assert.equal(await p.locator('#map-detail').getAttribute('data-state'),'partial');
   }else{
    assert.equal(first.coverage,1);assert.equal(first.fine,first.needed);assert.equal(first.tier,'mdim-12k');assert.match(sourceText,/12K/i);assert(Math.abs(first.source-sourceKm)<1e-9);
    assert.equal(first.worker,width<500?'fallback':'worker');
    await p.mouse.move(mid.x-110,mid.y+90);await p.waitForFunction(()=>document.querySelector('#map-detail').dataset.height==='ready'&&document.querySelector('#probe-height').textContent.includes('Высота MOLA'));await p.waitForTimeout(420);const beforeRequests=[...fineRequests],serial=(await waitLOD()).serial;for(let i=0;i<8;i++){await p.mouse.wheel(0,-120);await p.waitForTimeout(20);}await p.waitForTimeout(350);assert.equal((await state()).serial,serial,'clamped wheel cannot redraw the loaded 12k frame');assert.deepEqual(fineRequests,beforeRequests);
    // Rotate across the ±180° seam with actual pointer capture. The fine
    // source cache should serve both adjacent longitude columns smoothly.
    for(let i=0;i<2;i++){await p.mouse.move(width*.88,mid.y);await p.mouse.down();await p.mouse.move(width*.12,mid.y,{steps:5});await p.mouse.up();await p.waitForTimeout(260);}
    await p.waitForFunction(()=>document.querySelector('#coord').textContent.includes('° З'));const seam=await waitLOD();assert.equal(seam.coverage,1);assert.equal(seam.tier,'mdim-12k');assert(fineRequests.some(x=>x.endsWith('-0.webp'))&&fineRequests.some(x=>x.endsWith('-7.webp')),'actual wrapped longitude texture neighbors loaded');
    const beforeReturn=[...fineRequests];await p.locator('#impact-focus-top').click();await p.waitForFunction(()=>/8\.3° С.*165\.4° В/.test(document.querySelector('#coord').textContent));const back=await waitLOD();assert.equal(back.coverage,1);assert.deepEqual(fineRequests,beforeReturn,'returning to a cached site does not re-download fine pixels');
    await showFullscreenTools(p);await p.locator('#layer-switch button[data-layer="thermal"]').click();await p.locator('#fullscreen-menu-close').click();await p.waitForFunction(()=>document.querySelector('#globe').dataset.layer==='thermal'&&document.querySelector('#globe').dataset.renderMode==='settled');
    const t=Number(await c.getAttribute('data-center-thermal-c'));await c.focus();await p.keyboard.press('Enter');await p.waitForFunction(()=>document.querySelector('#probe-info').dataset.pinned==='true');const measured=Number(((await p.locator('#probe-temp').innerText()).replaceAll('−','-').match(/-?\d+(?:[,.]\d+)?/)||[])[0]?.replace(',','.'));assert(Math.abs(measured-t)<=.51);
    await p.waitForFunction(()=>document.querySelector('#probe-height').textContent.includes('Высота MOLA'));
    await showFullscreenTools(p);await p.locator('#layer-switch button[data-layer="elevation"]').click();await p.locator('#fullscreen-menu-close').click();await p.waitForFunction(()=>document.querySelector('#globe').dataset.layer==='elevation'&&document.querySelector('#globe').dataset.renderMode==='settled'&&document.querySelector('#map-detail').dataset.height==='ready');
    assert.equal(await p.locator('#map-scale-source').isVisible(),false,'scientific layer must not advertise optical image resolution as temperature/height precision');
    assert.match(await p.locator('#map-detail').innerText(),/MOLA/);assert.equal(await c.getAttribute('data-impact-overlay'),'outline');
   }
   assert.equal(await p.locator('#archive-range').inputValue(),'0');assert.equal(await p.locator('#pressure').textContent(),pressure);assert.equal(await p.locator('#entries').textContent(),notes);
   await p.keyboard.press('Escape');await p.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='false');assert.equal(await p.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1),false);
   assert.deepEqual(errors,[]);assert.deepEqual(outside,[]);
   console.log(`PASS fine detail ${width}×${height} DPR${dpr} ${missing?'missing fine source, truthful fallback':first.worker}: ${first.needed} needed, ${first.coverage*100}% fine coverage, correct scale and geographic seam/cache/thermal/MOLA/clock`);
  }finally{await ctx.close();}
 }
}

// A single real CTX camera with a switchable artistic crater on open. The
// observed mosaic is never fabricated or replaced by another panel.
async function testContextMap(b,origin,url){
 // Independently computed from the 48m TIFF's edge affine and 24km footprint.
 const edge={impact:[265.728549059364,327.16688659496504],fracture:[759.6843617535924,697.6337461156303]}, span=24000/(48*1024),bounds=[edge.impact[0]/1024-span/2,edge.impact[1]/1024-span/2,edge.impact[0]/1024+span/2,edge.impact[1]/1024+span/2];
 const cases=[[1919,1079,1,'none'],[390,844,2,'none'],[320,760,1,'none'],[1440,900,1,'base'],[1440,900,1,'art']];
 for(const [width,height,dpr,missing] of cases){
  const ctx=await b.newContext({viewport:{width,height},deviceScaleFactor:dpr,hasTouch:width<500,reducedMotion:'reduce'});
  try{
   if(width<500)await ctx.addInitScript(()=>{Element.prototype.requestFullscreen=undefined;});
   const p=await ctx.newPage(),errors=[],outside=[],requests=[];p.on('pageerror',e=>errors.push(String(e)));p.on('response',r=>{if(r.status()>=400)errors.push(`${r.status()} ${r.url()}`);});
   await ctx.route('**/*',r=>{const u=r.request().url();if(!u.startsWith(origin+'/')){outside.push(u);return r.abort();}if(u.includes('/assets/context/')){requests.push(u);if((missing==='base'&&u.endsWith('elysium-ctx-48m.webp'))||(missing==='art'&&u.includes('/scenario/')))return r.abort();}return r.continue();});
   await p.goto(url);await p.waitForSelector('html[data-ready=true]');assert.equal(requests.length,0);
   await p.locator('#fullscreen').click();await p.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='true');await p.locator('#archive-range').evaluate(e=>{e.value='0';e.dispatchEvent(new Event('input',{bubbles:true}));});
   const snapshot=async()=>({cursor:await p.locator('#archive-range').inputValue(),P:await p.locator('#pressure').textContent(),events:await p.locator('#entries').textContent()});const before=await snapshot(),toggle=p.locator('#ctx-scenario-toggle'),view=p.locator('#ctx-view'),dialog=p.locator('#impact-dialog');
   const state=async(status,enabled,rendered)=>p.waitForFunction(({status,enabled,rendered})=>{const d=document.querySelector('#ctx-view').dataset;return d.ctxScenarioStatus===status&&d.ctxScenarioEnabled===String(enabled)&&(rendered===undefined||d.ctxScenarioRendered===String(rendered));},{status,enabled,rendered},{timeout:15000});
   const camera=()=>view.evaluate(c=>({z:+c.dataset.ctxZoom,x:+c.dataset.ctxCameraX,y:+c.dataset.ctxCameraY,w:c.width,h:c.height,source:+c.dataset.ctxSourceMetres,coverage:+c.dataset.ctxCoverage}));
   const pixels=()=>view.evaluate(c=>c.toDataURL());
   const saveBaseline=()=>view.evaluate(c=>{window.qaObservedPixels=c.getContext('2d').getImageData(0,0,c.width,c.height).data;});
   const pixelDiff=()=>view.evaluate((c,bounds)=>{const a=c.getContext('2d').getImageData(0,0,c.width,c.height).data,old=window.qaObservedPixels,d=c.dataset,z=+d.ctxZoom,cx=+d.ctxCameraX,cy=+d.ctxCameraY;let changed=0,outside=0,color=0;const ratioX=c.width/c.clientWidth,ratioY=c.height/c.clientHeight,fit=Math.min(c.clientWidth,c.clientHeight),ox=(c.clientWidth-fit)/2,oy=(c.clientHeight-fit)/2;for(let y=0;y<c.height;y++)for(let x=0;x<c.width;x++){const i=4*(y*c.width+x);if(a[i]===old[i]&&a[i+1]===old[i+1]&&a[i+2]===old[i+2]&&a[i+3]===old[i+3])continue;changed++;const mx=cx+((x+.5)/ratioX-ox-fit/2)/(fit*z),my=cy+((y+.5)/ratioY-oy-fit/2)/(fit*z),eps=2/(fit*z*Math.min(ratioX,ratioY));if(mx<bounds[0]-eps||mx>bounds[2]+eps||my<bounds[1]-eps||my>bounds[3]+eps)outside++;if(a[i]!==a[i+1]||a[i]!==a[i+2])color++;}return {changed,outside,color,width:c.width,height:c.height};},bounds);
   const settled=async fixed=>p.waitForFunction(fixed=>{const d=document.querySelector('#ctx-view').dataset;return d.ctxRendered==='true'&&d.ctxStatus!=='loading'&&+d.ctxInflight===0&&(!fixed||Math.abs(+d.ctxCameraX-fixed[0])<1e-8&&Math.abs(+d.ctxCameraY-fixed[1])<1e-8);},fixed,{timeout:15000});
   const openPlan=()=>width<500?p.locator('#impact-plan-open').tap():p.locator('#impact-plan-open').click();
   const flip=()=>width<500?toggle.tap():toggle.click();
   const artRequests=()=>requests.filter(r=>r.includes('/scenario/')).length;
   await openPlan();await p.waitForFunction(missing=>document.querySelector('#impact-dialog').open&&document.querySelector('#ctx-map').dataset.state===(missing==='base'?'error':'ready'),missing,{timeout:15000});
   assert.equal(await p.locator('#impact-tab-model').count(),0,'no alternative synthetic modal');assert.equal(await p.locator('#impact-tab-observed').count(),0);assert(await view.isVisible());assert.match(await p.locator('#impact-dialog-title').innerText(),/Элизий/i);
   if(missing==='base'){
    await state('off',false,false);assert.equal(artRequests(),0,'no artwork requested without a real map');assert.match(await p.locator('#ctx-load-status').innerText(),/не удалось (?:загрузить|отрисовать)/i);assert(await toggle.isDisabled());assert.equal(await p.locator('#ctx-impact-marker').isVisible(),false);assert.equal(await p.locator('#ctx-fracture-marker').isVisible(),false);assert.equal(await p.locator('#ctx-art-badge').isVisible(),false);
   }else{
    await state(missing==='art'?'error':'ready',true,missing==='none');assert.equal(await toggle.getAttribute('aria-pressed'),'true','model shown on first open, without touching its switch');assert.equal(artRequests(),1);assert.equal(requests.length,2,'only the base and model at the first overview');
    const firstPixels=await pixels(),firstCamera=await camera();
    assert.equal(await p.locator('#ctx-art-badge').isVisible(),missing==='none');
    if(missing==='art')assert.match(await p.locator('#ctx-scenario-status').innerText(),/не удалось|недоступ|ошиб/i);
    await flip();
    await state('off',false,false);await settled();const real=await pixels(),overview=await camera();await saveBaseline();assert.equal(overview.z,1);
    assert.deepEqual(overview,firstCamera,'off preserves exact camera and source');
    if(missing==='art')assert.equal(firstPixels,real,'failed initial artwork cannot alter observation');
    else assert.notEqual(firstPixels,real,'artwork actually painted on first open');
    const image=await p.locator('#ctx-image').evaluate(e=>({nw:e.naturalWidth,nh:e.naturalHeight,rect:e.getBoundingClientRect().toJSON()}));assert.equal(image.nw,1024);assert.equal(image.nh,1024);assert(Math.abs(image.rect.width-image.rect.height)<=1);
    const scale=await p.locator('.ctx-scale i').boundingBox();assert(Math.abs(scale.width/image.rect.width-10000/(48*1024))<=.012,'explicit 10km local projected scale');
    const bbox=await dialog.boundingBox();assert(bbox.x>=-1&&bbox.y>=-1&&bbox.x+bbox.width<=width+1&&bbox.y+bbox.height<=height+1);
    assert.equal(await p.evaluate(()=>{const d=document.querySelector('#impact-dialog');return d.scrollWidth>d.clientWidth+1;}),false,'single dialog has no horizontal scroll');
    assert.equal(await p.locator('#ctx-impact-marker').isVisible(),false);assert.equal(await p.locator('#ctx-fracture-marker').isVisible(),false,'unmodified real view has no misleading model location label');assert.equal(await p.locator('#ctx-observed-trace').isVisible(),false);assert.equal(await p.locator('#ctx-observed-fissure').isVisible(),false);
    if(process.env.MARS_QA_DIR)await p.screenshot({path:path.join(process.env.MARS_QA_DIR,'ctx-real-overlay-off-'+width+'.png')});
    await toggle.focus();await p.keyboard.press('Space');await state(missing==='art'?'error':'ready',true,missing==='art'?false:true);assert.deepEqual(await camera(),overview,'toggle preserves exact camera and source');
    assert.equal(await toggle.getAttribute('aria-pressed'),'true');assert.equal(artRequests(),missing==='art'?2:1,'cached bitmap reused when turned back on; failure can retry');
    if(missing==='art'){
     assert.equal(await pixels(),real,'failed artwork cannot alter observation');assert.match(await p.locator('#ctx-scenario-status').innerText(),/не удалось|недоступ|ошиб/i);
    }else{
     assert.equal(await pixels(),firstPixels,'default and subsequently enabled art are identical');
     const diff=await pixelDiff();assert(diff.changed>1000,'crater must visibly alter real map when enabled');assert.equal(diff.outside,0,'no pixels changed outside independent 24km geographic support');// Color is an artistic choice; exact neutral observation is checked off.
     for(const [key,[x,y]] of Object.entries(edge)){const m=await p.locator('#ctx-'+key+'-marker i').boundingBox();assert(m);assert(Math.abs(m.x+m.width/2-(image.rect.x+x/1024*image.rect.width))<=1.5);assert(Math.abs(m.y+m.height/2-(image.rect.y+y/1024*image.rect.height))<=1.5);}
     assert.match(await p.locator('#ctx-fracture-marker').innerText(),/условн|сценар/i);assert.doesNotMatch(await p.locator('#ctx-fracture-marker').innerText(),/Модельные разломы/);for(const name of ['#ctx-impact-marker','#ctx-fracture-marker','#ctx-observed-fissure']){const label=await p.locator(name+' b').boundingBox();assert(label&&label.x>=image.rect.x-2&&label.x+label.width<=image.rect.x+image.rect.width+2,`visible annotation stays inside map at ${width}: ${name}`);}assert(await p.locator('#ctx-art-badge').isVisible());assert.match(await p.locator('#ctx-art-badge').innerText(),/AI.*СЦЕНАРН/i);
     const trace=await p.locator('#ctx-observed-trace-path').getAttribute('d'),coords=[...trace.matchAll(/[ML](-?\d+(?:\.\d+)?) (-?\d+(?:\.\d+)?)/g)].map(m=>[+m[1],+m[2]]),manual=[[325,628],[350,637],[375,645],[400,656],[425,668],[450,682],[475,696],[500,709],[525,727],[550,744],[575,759],[600,772],[625,781],[650,787],[675,790],[700,791],[715,794],[730,797],[745,801],[760,805],[775,810],[790,816],[805,823],[820,829],[835,835],[850,841],[875,852],[900,863],[925,873],[950,882],[975,888]];assert.equal(coords.length,manual.length);for(let i=0;i<manual.length;i++)for(let j=0;j<2;j++)assert(Math.abs(coords[i][j]-manual[i][j]/1024*image.rect.width)<1.5,'approximate real visible trace uses fixed CTX affine');
     if(process.env.MARS_QA_DIR)await p.screenshot({path:path.join(process.env.MARS_QA_DIR,'ctx-real-overlay-on-'+width+'.png')});
    }
    await flip();await state('off',false,false);assert.equal(await pixels(),real,'all observed RGBA restored pixel-exact');assert.deepEqual(await camera(),overview);assert.equal(await p.locator('#ctx-impact-marker').isVisible(),false);assert.equal(await p.locator('#ctx-fracture-marker').isVisible(),false);assert.equal(await p.locator('#ctx-observed-trace').isVisible(),false);assert.equal(await p.locator('#ctx-art-badge').isVisible(),false);
    if(missing==='none'){
     // Start already at maximum zoom, exactly as with the reported cropping.
     // The focus must fit the whole crater with or without the separate artwork.
     const ip=edge.impact.map(x=>x/1024),fp=[732.9751293/1024,797.7933678/1024],impactButton=p.locator('#ctx-focus-impact'),plus=p.locator('#ctx-zoom-in');
     const zoomToMax=async()=>{
      for(let i=0;i<9;i++){
       const z=(await camera()).z;
       if(z===12.8)return;
       await plus.click();await p.waitForFunction(old=>+document.querySelector('#ctx-view').dataset.ctxZoom>old,z);
      }
      assert.equal((await camera()).z,12.8);
     };
     const fitCrater=async()=>{
      await impactButton.click();await p.waitForFunction(()=>+document.querySelector('#ctx-view').dataset.ctxViewportKm===18);await settled(ip);
      const dims=await view.evaluate(c=>({span:+c.dataset.ctxViewportKm,w:c.clientWidth,h:c.clientHeight}));
      assert.equal(dims.span,18,'a 12 km modeled crater has 3 km of map on each side');
      const fit=Math.min(dims.w,dims.h),rim=fit*6/dims.span;
      for(const size of [dims.w,dims.h])assert(size/2-rim>=fit/6-1e-8,'whole rim fits the short as well as long canvas dimension');
     };
     await zoomToMax();await fitCrater();await saveBaseline();const fitReal=await pixels(),fitCamera=await camera();
     assert.equal(fitCamera.z,49.152/18);await toggle.click();await state('ready',true,true);assert.deepEqual(await camera(),fitCamera);assert((await pixelDiff()).changed>1000);
     await zoomToMax();await fitCrater();await state('ready',true,true);assert.deepEqual(await camera(),fitCamera,'art on and off return the same whole-crater framing');
     if(process.env.MARS_QA_DIR)await view.screenshot({path:path.join(process.env.MARS_QA_DIR,'ctx-whole-crater-'+width+'.png')});
     await view.focus();await p.keyboard.press('ArrowRight');await p.waitForFunction(x=>+document.querySelector('#ctx-view').dataset.ctxCameraX>x,fitCamera.x);await settled();const moved=await camera();assert(moved.x>fitCamera.x&&moved.y===fitCamera.y&&moved.z===fitCamera.z);
     await toggle.click();await state('off',false,false);await saveBaseline();const movedReal=await pixels();await toggle.click();await state('ready',true,true);assert.deepEqual(await camera(),moved);assert((await pixelDiff()).changed>1000);await toggle.click();await state('off',false,false);assert.equal(await pixels(),movedReal);
     await fitCrater();assert.equal(await pixels(),fitReal,'same view, source geometry and sampling unchanged');
     await p.locator('#ctx-focus-fracture').click();await settled(fp);const fractureReal=await pixels(),beforeFracture=await camera();await toggle.click();await state('ready',true,false);assert.equal(await pixels(),fractureReal,'model cannot be pasted over a different, actual lineament');assert.deepEqual(await camera(),beforeFracture);assert.match(await p.locator('#ctx-observed-fissure').innerText(),/борозда/i);const observedBox=await p.locator('#ctx-observed-fissure i').boundingBox(),canvasBox=await view.boundingBox();assert(observedBox&&Math.abs(observedBox.x+observedBox.width/2-(canvasBox.x+canvasBox.width/2))<2&&Math.abs(observedBox.y+observedBox.height/2-(canvasBox.y+canvasBox.height/2))<2,'actual focus centered on independently traced visible axis');assert.equal(await p.locator('#ctx-fracture-marker').isVisible(),false,'original model point remains geographically outside this view');
     if(process.env.MARS_QA_DIR)await p.screenshot({path:path.join(process.env.MARS_QA_DIR,'ctx-real-fracture-'+width+'.png')});
     await flip();await state('off',false,false);
    }
   }
   await p.keyboard.press('Escape');await p.waitForFunction(()=>!document.querySelector('#impact-dialog').open);assert.equal(await p.locator('#fullscreen').getAttribute('aria-pressed'),'true');
   await openPlan();await p.waitForFunction(missing=>document.querySelector('#ctx-map').dataset.state===(missing==='base'?'error':'ready'),missing,{timeout:15000});
   await state(missing==='base'?'off':missing==='art'?'error':'ready',missing!=='base',false);
   assert.equal(await toggle.getAttribute('aria-pressed'),String(missing!=='base'),'reopening restores the default model selection');
   if(missing==='none'){
    const observedFocus=[732.9751293/1024,797.7933678/1024];await settled(observedFocus);
    assert.equal((await camera()).z,8,'reopening also preserves local camera and zoom');
    await p.locator('#ctx-reset').click();await state('ready',true,true);
    assert(await p.locator('#ctx-art-badge').isVisible());
   }
   await p.keyboard.press('Escape');await p.keyboard.press('Escape');await p.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='false');
   assert.deepEqual(await snapshot(),before);assert.deepEqual(errors,[]);assert.deepEqual(outside,[]);
   console.log(`PASS CTX unified map ${width}×${height} DPR${dpr} ${missing}: default model on open/reopen, geographic overlay & full-pixel restore, source/failure, archive unchanged`);
  }finally{await ctx.close();}
 }
}

// Availability belongs to the selected historical instant, not view mode.
// This date is the documented commit-time introduction of the scenario
// estimate, not the physical opening of V or a claimed exact deploy instant.
async function testScenarioAvailability(b,origin,url){
 const epoch=Date.parse('2026-12-25T17:18:24.945Z'),intro=Date.parse('2026-12-26T04:42:17Z'),v5=epoch+86400000,photo=Date.parse('2026-12-26T07:06:22.789Z');
 const introSec=(intro-epoch)/1000;
 function which(ms){return ms>=v5?'species':ms>=intro?'estimate':'partial';}
 for(const [width,height] of [[1440,900],[1366,850],[390,844],[320,760]]){
  const ctx=await b.newContext({viewport:{width,height},reducedMotion:'reduce'});
  try{
   if(width<500)await ctx.addInitScript(()=>{Element.prototype.requestFullscreen=undefined;});
   await ctx.addInitScript(ms=>{window.qaWallClock=ms;Date.now=()=>window.qaWallClock;},intro-1);
   const p=await ctx.newPage(),errors=[],outside=[];p.on('pageerror',e=>errors.push(String(e)));p.on('response',r=>{if(r.status()>=400)errors.push(`${r.status()} ${r.url()}`);});await p.route('**/*',r=>{if(r.request().url().startsWith(origin+'/'))return r.continue();outside.push(r.request().url());return r.abort();});
   await p.goto(url);await p.waitForSelector('html[data-ready=true]');
   const raw=()=>p.evaluate(()=>{const q=id=>document.getElementById(id),txt=id=>q(id).textContent,rows=[...q('air-composition').querySelectorAll('[role=row]')].slice(1).map(r=>[r.querySelector('[role=rowheader]').textContent,...[...r.querySelectorAll('[role=cell]')].map(e=>e.textContent)]);return {mode:txt('mode-label'),rec:q('atmosphere').dataset.record,airMode:txt('air-mode'),rows,P:txt('air-total'),o2:txt('air-o2-partial'),totalTemp:txt('temperature'),time:txt('archive-time'),airPreview:!q('air-preview').hidden,hydroPreview:!q('hydro-preview').hidden,previewIce:txt('preview-ice'),previewSalt:txt('preview-salt'),previewP:txt('preview-local-pressure'),hydroBalance:!q('hydro-observed').hidden,chemistry:!q('chem-active').hidden,airFlux:!q('air-fluxes').hidden,airReservoir:!q('air-reservoirs').hidden,ledger:txt('air-flow-table'),chemFlows:txt('chem-flows'),notes:[...q('entries').querySelectorAll('li[data-journal-key]')].map(e=>[e.dataset.journalKey,e.querySelector('time').dateTime,e.querySelector('h3').textContent,e.querySelector('p').textContent]),pressure:txt('pressure'),heat:txt('heat-reserve'),gas:txt('gas-reserve'),range:q('archive-range').value,max:q('archive-range').max,dock:q('dock-range').value,ms:Number(q('globe').dataset.solarInstant)};});
   const invariant=s=>({rec:s.rec,airMode:s.airMode,rows:s.rows,P:s.P,o2:s.o2,totalTemp:s.totalTemp,airPreview:s.airPreview,hydroPreview:s.hydroPreview,previewIce:s.previewIce,previewSalt:s.previewSalt,previewP:s.previewP,hydroBalance:s.hydroBalance,chemistry:s.chemistry,airFlux:s.airFlux,airReservoir:s.airReservoir,ledger:s.ledger,chemFlows:s.chemFlows,notes:s.notes,pressure:s.pressure,heat:s.heat,gas:s.gas});
   const decimal=s=>Number(s.replaceAll('≈','').replaceAll('%','').replaceAll('−','-').replaceAll(/[\s\u00a0\u202f]/g,'').replace(',','.'));
   const check=async(ms,mode)=>{
    const s=await raw(),kind=which(ms);assert.equal(s.mode,mode);assert.equal(s.rec,kind);assert(s.airPreview&&s.hydroPreview&&s.airFlux&&s.airReservoir&&s.hydroBalance&&s.chemistry,'instruments remain mounted and visible at every date');assert.equal(s.range,s.dock,'both timeline controls share selected cursor');
    const expected=await p.evaluate(async({base,ms})=>{const [{createWorld},{openAtmosphere,diagnoseAtmosphere},spec]=await Promise.all([import(base+'/src/world.js'),import(base+'/src/atmosphere.js'),fetch(base+'/data/world.json').then(r=>r.json())]);const x=createWorld(spec).sample(ms),a=x.atmosphere?.diagnostics.species??(x.geology?diagnoseAtmosphere(openAtmosphere(x.pressure,x.oxygenMbar,x.geology.gas)).species:null);return {P:x.pressure,O:x.oxygenMbar,a,living:x.living};},{base:origin+'/living-mars',ms});
    assert(Math.abs(decimal(s.P)-expected.P)<.00012);assert(Math.abs(decimal(s.o2)-expected.O)<.0001);assert.equal(expected.living,0);
    if(kind==='partial'){
     assert.equal(s.rows.length,6);assert.match(s.rows[5][0],/Остальные газы/);assert(Math.abs(decimal(s.rows[5][1])-(expected.P-expected.O))<.001);for(const n of [0,1,2,4])assert.deepEqual(s.rows[n].slice(1),['—','—']);assert(s.rows.flat().every(x=>!x.includes('≈')));assert.equal(s.previewIce,'24 кг/м²');assert.equal(s.previewSalt,'0,24 кг/м²');assert.match(s.previewP,/приближение CO₂/);
    }else{
     assert.equal(s.rows.length,6);assert.deepEqual(s.rows[5].slice(1),['—','—']);const names={'CO₂':'co2','N₂':'n2',Ar:'ar','O₂':'o2',CO:'co'};
     for(const [name,partial,share] of s.rows.slice(0,5)){const key=names[name.split(' · ')[0]],x=expected.a[key];assert(x);const estimate=kind==='estimate'&&key!=='o2';assert.equal(partial.startsWith('≈'),estimate);assert.equal(share.startsWith('≈'),estimate);assert(Math.abs(decimal(partial)-x.partialMbar)<=Math.max(1e-6,x.partialMbar*.000066));assert(Math.abs(decimal(share)-100*x.moleFraction)<=Math.max(1e-6,100*x.moleFraction*.000066));}
     if(kind==='estimate'){assert.match(s.previewIce,/кг\/м²/);assert.match(s.previewSalt,/кг\/м²/);assert.match(s.previewP,/мбар/);assert.equal(s.airMode,'Состав газовой смеси');assert.match(await p.locator('#air-preview').innerText(),/ОЦЕНКА/);}
    }
    const water=await p.evaluate(()=>{const q=id=>document.getElementById(id);return {
     phases:['ice','liquid','vapor'].map(x=>q('hydro-'+x).textContent),flow:[...q('hydro-flows').querySelectorAll('dd')].map(e=>e.textContent),
     bar:document.querySelector('.phase-bar [data-phase=ice]').style.width,mode:q('subsurface').dataset.record,
     description:q('hydro-reason').textContent,total:q('hydro-stock-intro').textContent,
     gates:['gate-pressure','gate-warmth','gate-wet','gate-life-temp'].map(x=>q(x).dataset.pass),
     source:q('rate-oxygen-source').textContent,escape:q('rate-oxygen-escape').textContent,cooling:q('rate-cooling').dataset.sign};});
    assert.match(water.total,/24 кг\/м²/);assert.deepEqual(water.gates,['true','false','false','false']);assert.equal(water.source,'0');
    assert.equal(water.phases[0],'24');assert.equal(water.phases[1],'0');
    if(kind!=='species'){
     assert.equal(water.mode,'reconstruction');assert(water.flow.every(x=>x!=='—'));assert.match(water.description,/лёд переходит сразу в водяной пар/i);
     const expectedVapor=(ms-epoch)/86400000*.0011497910066376744;assert(Math.abs(decimal(water.phases[2])-expectedVapor)<Math.max(1e-12,expectedVapor*.0005));
     assert.match(await p.locator('#hydro-preview').textContent(),/≈ ретроспективный расчёт/i);assert.match(await p.locator('#hydro-method-note').textContent(),/не переносится/);
     assert.equal(water.escape,'—');assert.equal(water.cooling,'zero');await missingGasFlows(p);await missingChemistry(p);
    }else{
     assert.equal(water.mode,'balance');assert.notEqual(water.escape,'—');assert.equal(water.cooling,'neg');
     assert.equal(water.phases[2]==='0',ms===v5,'vapour starts at 0, then calculated sublimation transfers ice');
    }
    assert.equal(await p.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1),false);
    return s;
   };
   // This is the exact current-vs-End corner: the slider is second-based but
   // both dates here differ by only 1 ms around the introduction and V boundary.
   const restoreNow=async ms=>{await p.evaluate(ms=>{qaWallClock=ms;},ms);await p.locator('#archive-now').evaluate(e=>e.click());return check(ms,'СЕЙЧАС');};
   const seekSec=async(prefix,value)=>{await p.locator('#'+prefix+'-range').evaluate((e,value)=>{e.value=String(value);e.dispatchEvent(new Event('input',{bubbles:true}));},value);};
   const endAt=async(prefix,ms,live)=>{const max=Number(await p.locator('#'+prefix+'-range').getAttribute('max'));await seekSec(prefix,max);const s=await check(ms,'АРХИВ');assert.deepEqual(invariant(s),invariant(live),'same selected millisecond must show identical observations independent of mode');return s;};
   for(const ms of [intro-1,intro,intro+1,v5-1,v5,v5+1]){
    // Enter archive first so Now remains a real enabled control at every step.
    await seekSec('archive',0);const live=await restoreNow(ms);await endAt('archive',ms,live);
   }
   await seekSec('archive',0);const live=await restoreNow(photo);await endAt('archive',photo,live);
   await p.locator('#fullscreen').click();await p.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='true');
   await p.waitForFunction(ms=>Number(document.querySelector('#globe').dataset.solarInstant)===ms,photo); // exact endpoint in a real rendered frame
   await p.locator('#archive-now').click();assert.deepEqual(invariant(await check(photo,'СЕЙЧАС')),invariant(live));
   await p.locator('#archive-range').press('Home');await check(epoch,'АРХИВ');
   await p.locator('#archive-range').press('End');const fullEnd=await check(photo,'АРХИВ');assert.deepEqual(invariant(fullEnd),invariant(live));
   await p.waitForFunction(ms=>Number(document.querySelector('#globe').dataset.solarInstant)===ms,photo);
   await p.keyboard.press('Escape');await p.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='false');
   await p.locator('#atmosphere').scrollIntoViewIfNeeded();await p.waitForFunction(()=>!document.querySelector('#archive-dock').hidden);
   await seekSec('dock',Math.floor(introSec));await check(epoch+Math.floor(introSec)*1000,'АРХИВ');
   await seekSec('dock',Math.ceil(introSec));await check(epoch+Math.ceil(introSec)*1000,'АРХИВ');
   await p.locator('#dock-now').click();assert.deepEqual(invariant(await check(photo,'СЕЙЧАС')),invariant(live));await endAt('dock',photo,live);
   await seekSec('dock',Math.floor(introSec)-5);await check(epoch+(Math.floor(introSec)-5)*1000,'АРХИВ');
   await p.locator('#dock-play').click();await p.waitForFunction(()=>document.querySelector('#atmosphere').dataset.record==='estimate'&&document.querySelector('#mode-label').textContent==='АРХИВ');
   await p.locator('#dock-play').click();const pause=await p.locator('#dock-range').inputValue();await p.waitForTimeout(300);assert.equal(await p.locator('#dock-range').inputValue(),pause,'paused playback does not spring to current time');assert.equal(await p.locator('#atmosphere').getAttribute('data-record'),'estimate');
   await p.locator('#dock-now').click();assert.deepEqual(invariant(await check(photo,'СЕЙЧАС')),invariant(live));assert.deepEqual(errors,[]);assert.deepEqual(outside,[]);
   console.log(`PASS availability ${width}×${height}: exact introduction and V5 boundary ±1ms, same endpoint vs Now (air and H2O), interior historical scrub/fullscreen/sticky/playback, no mutation or future leakage`);
  }finally{await ctx.close();}
 }
}

// Independent two-date UI test: exact captured timestamps, frozen A/B, correct
// comparable quantities and explicitly unknown/incompatible semantics across
// the old estimate introduction and physical V boundary. Selection never
// creates a second world clock or future snapshot.
async function testComparison(b,origin,url){
 const epoch=Date.parse('2026-12-25T17:18:24.945Z'),intro=Date.parse('2026-12-26T04:42:17Z'),v5=epoch+86400000;
 const numerals={'⁻':'-','⁺':'+','⁰':'0','¹':'1','²':'2','³':'3','⁴':'4','⁵':'5','⁶':'6','⁷':'7','⁸':'8','⁹':'9'};
 const number=s=>Number(s.replaceAll('≈','').replaceAll('−','-').replaceAll(',','.').replace('×10','e').replace(/[⁻⁺⁰¹²³⁴⁵⁶⁷⁸⁹]/g,c=>numerals[c]));
 const close=(a,b)=>assert(Number.isFinite(a)&&Math.abs(a-b)<=Math.max(1e-12,Math.abs(b)*(Math.abs(b)<.00001?.0006:.000006)),`${a} vs ${b}`);
 for(const [width,height] of [[1440,900],[390,844],[320,760]]){
  const ctx=await b.newContext({viewport:{width,height},reducedMotion:'reduce'});
  try{
   await ctx.addInitScript(ms=>{window.qaWallClock=ms;Date.now=()=>window.qaWallClock;},intro-1);
   const p=await ctx.newPage(),errors=[],outside=[];p.on('pageerror',e=>errors.push(String(e)));p.on('response',r=>{if(r.status()>=400)errors.push(`${r.status()} ${r.url()}`);});await p.route('**/*',r=>{if(r.request().url().startsWith(origin+'/'))return r.continue();outside.push(r.request().url());return r.abort();});
   await p.goto(url);await p.waitForSelector('html[data-ready=true]');
   const panel=p.locator('#comparison'),timestamp=id=>p.locator('#compare-'+id).evaluate(e=>({ms:Number(e.dataset.ms),iso:e.dateTime})),selected=()=>timestamp('selected');
   const rows=id=>p.locator('#compare-'+id+' tbody tr').evaluateAll(rs=>Object.fromEntries(rs.map(r=>[r.dataset.field,{status:r.dataset.status,a:r.querySelector('[data-col=a]').textContent,b:r.querySelector('[data-col=b]').textContent,delta:r.querySelector('[data-col=delta]').textContent,sourceA:r.querySelector('[data-col=a]').dataset.source,sourceB:r.querySelector('[data-col=b]').dataset.source}])));
   const snapshots=async(a,b)=>p.evaluate(async({base,a,b})=>{const [{createWorld},spec]=await Promise.all([import(base+'/src/world.js'),fetch(base+'/data/world.json').then(r=>r.json())]);const w=createWorld(spec);return [w.sample(a),w.sample(b)];},{base:origin+'/living-mars',a,b});
   const verify=async(a,b)=>{
    const A=await timestamp('a-time'),B=await timestamp('b-time');assert.equal(A.ms,a);assert.equal(B.ms,b);assert.equal(A.iso,new Date(a).toISOString());assert.equal(B.iso,new Date(b).toISOString());
    const R=await rows('table'),[x,y]=await snapshots(a,b),fields={temp:[x.temp,y.temp],pressure:[x.pressure,y.pressure],'oxygen-partial':[x.oxygenMbar,y.oxygenMbar],'oxygen-share':[x.oxygenPct,y.oxygenPct],gas:[x.geology.gas,y.geology.gas],heat:[x.geology.heat,y.geology.heat]};
    for(const [id,[m,n]] of Object.entries(fields)){assert.equal(R[id].status,'comparable');close(number(R[id].a),m);close(number(R[id].b),n);close(number(R[id].delta),n-m);}
    for(const id of ['wet','life']){const comparable=Boolean(x.hydrology)===Boolean(y.hydrology);assert.equal(R[id].status,comparable?'comparable':'incomparable');if(!comparable)assert.equal(R[id].delta,'н/с');}
    assert.equal(await p.locator('#compare-wet-note').isVisible(),Boolean(x.hydrology)!==Boolean(y.hydrology));
    assert.doesNotMatch(await panel.innerText(),/\b(?:NaN|undefined|Infinity)\b/);assert.equal(await p.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1),false);
    if(a!==b)assert.match(await p.locator('#compare-span').innerText(),b>a?/B позже A/:/B раньше A/);else assert.match(await p.locator('#compare-span').innerText(),/Один момент/);
    return R;
   };
   assert.equal(await panel.evaluate(e=>e.open),false);if(width>670)await p.locator('#compare-shortcut').click();else await panel.locator('summary').first().click();await p.waitForFunction(()=>document.querySelector('#comparison').open&&document.querySelector('#compare-a-time').dataset.ms);
   await verify(epoch,intro-1);await p.waitForFunction(()=>!document.querySelector('#archive-dock').hidden);
   await p.locator('#compare-gas-details summary').click();await p.locator('#compare-water-details summary').click();
   const choose=async ms=>{await p.evaluate(ms=>{qaWallClock=ms;},ms);await p.locator('#dock-range').evaluate(e=>{e.value='0';e.dispatchEvent(new Event('input',{bubbles:true}));});await p.locator('#dock-now').click();await p.waitForFunction(ms=>Number(document.querySelector('#compare-selected').dataset.ms)===ms,ms);assert.equal((await selected()).ms,ms);};
   const capture=async (id,ms)=>{await choose(ms);const cursor=await selected();await p.locator('#compare-'+id+'-capture').click();assert.deepEqual(await selected(),cursor,'capturing must not move selected world cursor');assert.equal((await timestamp(id+'-time')).ms,ms);};
   await capture('a',intro-1);await capture('b',intro+1);await verify(intro-1,intro+1);
   let G=await rows('gases'),W=await rows('water');for(const g of Object.values(G)){assert.equal(g.status,'unknown');assert.equal(g.a,'—');assert.match(g.b,/^≈/);assert.equal(g.delta,'—');}assert.equal(W.ice.status,'estimated');assert.equal(W.ice.sourceA,'reconstruction');assert.equal(W.ice.sourceB,'reconstruction');assert.match(W.ice.delta,/^≈/);
   await capture('a',intro);await capture('b',intro+30000);await verify(intro,intro+30000);G=await rows('gases');W=await rows('water');for(const g of Object.values(G)){assert.equal(g.status,'estimated');assert.match(g.delta,/^≈/);}assert.equal(W.ice.status,'estimated');assert.match(W.ice.delta,/^≈/);assert.equal(W.liquid.status,'estimated');
   await capture('a',v5-1);await capture('b',v5);await verify(v5-1,v5);G=await rows('gases');W=await rows('water');for(const g of Object.values(G)){assert.equal(g.status,'incomparable');assert.equal(g.delta,'н/с');}for(const q of Object.values(W)){assert.equal(q.status,'incomparable');assert.equal(q.delta,'н/с');}assert.equal(W.vapor.sourceA,'reconstruction');assert.equal(W.vapor.sourceB,'model');
   await capture('a',v5);await capture('b',v5+3600000);const core=await verify(v5,v5+3600000);G=await rows('gases');W=await rows('water');for(const g of Object.values(G)){assert.equal(g.status,'comparable');assert.notEqual(g.delta,'—');}for(const w of Object.values(W))assert.equal(w.status,'comparable');assert.equal(number(W.ice.a),24);
   await p.locator('#compare-region').selectOption('2');assert.equal(number((await rows('water')).ice.a),2);assert.deepEqual(await rows('table'),core);assert.deepEqual(await rows('gases'),G);
   // Freeze A/B while scrubbing the real shared sticky timeline elsewhere.
   const timeA=await timestamp('a-time'),timeB=await timestamp('b-time'),tableBefore=await rows('table');
   await p.locator('#dock-range').evaluate(e=>{e.value='1000';e.dispatchEvent(new Event('input',{bubbles:true}));});assert.equal((await selected()).ms,epoch+1000000);assert.deepEqual(await timestamp('a-time'),timeA);assert.deepEqual(await timestamp('b-time'),timeB);assert.deepEqual(await rows('table'),tableBefore);
   await p.locator('#compare-b-open').click();assert.equal((await selected()).ms,v5+3600000);assert.equal(await p.locator('#mode-label').textContent(),'АРХИВ');assert.deepEqual(await rows('table'),tableBefore);
   await p.locator('#compare-swap').click();const reversed=await verify(v5+3600000,v5);for(const [id,v] of Object.entries(tableBefore)){if(v.status==='comparable')close(number(v.delta),-number(reversed[id].delta));}
   await p.locator('#compare-b-open').click();assert.equal((await selected()).ms,v5);assert.equal(await p.locator('#mode-label').textContent(),'АРХИВ');
   // If the device clock is corrected backwards, no future stored timestamp
   // can remain displayed as an observed snapshot.
   await choose(intro-1);assert.equal((await timestamp('a-time')).ms,intro-1);assert.equal((await timestamp('b-time')).ms,intro-1);await verify(intro-1,intro-1);
   assert.deepEqual(errors,[]);assert.deepEqual(outside,[]);
   console.log(`PASS comparison ${width}×${height}: exact captured A/B dates and independent core deltas, explicit unknown/estimate/incompatible through V, regional choice, frozen cursors/swap/open/sticky and backwards clock bound`);
  }finally{await ctx.close();}
 }
}

// Q02-b/Q03/Q04 public-entry integration: real external observations stay
// independent of simulated state, while complete-day phase-energy audit
// follows the selected genuine model ledger only after V.
async function testScienceContext(b,origin,url){
 const epoch=Date.parse('2026-12-25T17:18:24.945Z'),ice=JSON.parse(fs.readFileSync(path.join(root,'assets/ice-context/index.json'),'utf8'));
 const sourceSites=[[-13.9,-58.6],[-42.4,70.5],[18.4,-134]],srcAt=(lat,lon)=>ice.water.values[Math.min(35,Math.floor((90-lat)/5))*72+Math.floor(((lon+180)%360+360)%360/5)];
 const sanitize=s=>s.replaceAll('−','-').replaceAll(/[\u00a0\u202f]/g,'').replaceAll(',','.');
 const num=s=>Number((sanitize(s).match(/[+-]?\d+(?:\.\d+)?(?:\s*×\s*10\^[+-]?\d+)?/)||[])[0]?.replace(/\s*×\s*10\^/,'e'));
 const numbers=s=>[...sanitize(s).matchAll(/[+-]?\d+(?:\.\d+)?(?:\s*×\s*10\^[+-]?\d+)?/g)].map(v=>Number(v[0].replace(/\s*×\s*10\^/,'e')));
 for(const [width,height,age,retry] of [[1440,900,null,false],[390,844,43.3,false],[320,760,1.001,true]]){
  const ctx=await b.newContext({viewport:{width,height},reducedMotion:'reduce'});
  try{
   if(age!==null)await ctx.addInitScript(ms=>{Date.now=()=>ms;},epoch+age*86400000);
   const p=await ctx.newPage(),errors=[],outside=[],requests=[];p.on('pageerror',e=>errors.push(String(e)));p.on('response',r=>{if(r.status()>=400)errors.push(`${r.status()} ${r.url()}`);});await ctx.route('**/*',r=>{const u=r.request().url();if(!u.startsWith(origin+'/')){outside.push(u);return r.abort();}if(u.includes('/assets/ice-context/index.json')){requests.push(u);if(retry&&requests.length===1)return r.abort();}return r.continue();});
   await p.goto(url);await p.waitForSelector('html[data-ready=true]');const now=await p.evaluate(()=>Date.now());if(age===null)assert(Math.abs(now-Date.now())<10000);
   const active=(now-epoch)>=86400000, txt=id=>p.locator(id).innerText(),iceBox=p.locator('#ice-context');assert.equal(requests.length,0);assert.equal(await iceBox.getAttribute('data-state'),'idle');
   const select=async i=>p.locator('#hydro-sites button[data-region="'+i+'"]').click();
   await iceBox.locator('summary').click();
   if(retry){await p.waitForFunction(()=>document.querySelector('#ice-context').dataset.state==='error');assert.equal(await p.locator('#ice-context-data').isVisible(),false);assert.match(await txt('#ice-context-status'),/недоступна/);await iceBox.locator('summary').click();await iceBox.locator('summary').click();}
   await p.waitForFunction(()=>document.querySelector('#ice-context').dataset.state==='ready');assert.equal(requests.length,retry?2:1);
   const readings=[];
   for(let i=0;i<3;i++){await select(i);const v=srcAt(...sourceSites[i]),t=await txt('#ice-grs-value');assert(v);const q=numbers(t);assert.equal(q.length,2);assert(Math.abs(q[0]-v[0])<=.0051);assert(Math.abs(q[1]-v[2])<=.0051,'correction-inclusive PDS uncertainty, not raw sigma');assert.match(t,/% массы/);assert.match(await txt('#ice-grs-area'),/5° × 5°.*10°/);assert.match(await txt('#ice-polar-unit'),/ледовая единица не выделена/i);readings.push(t);}
   assert.match(await iceBox.innerText(),/РЕАЛЬНЫЙ МАРС.*НЕ СОСТОЯНИЕ МОДЕЛИ/);assert.match(await iceBox.innerText(),/не отличает лёд от гидратации минералов/);assert.equal(requests.length,retry?2:1);
   // Q04 reference cards: even where calculated carrier names become known,
   // local availability and chemical energy remain explicitly unknown.
   const chem=p.locator('#chem-reference');await chem.locator('summary').click();assert.equal(await chem.getAttribute('data-local-observed'),String(active));
   const checkChem=async has=>{assert.equal(await chem.getAttribute('data-local-observed'),String(has));const list=await p.locator('#chem-reference-rows [data-element]').evaluateAll(x=>x.map(e=>({id:e.dataset.element,text:e.textContent,source:e.querySelector('a').href,local:e.querySelector('.chem-local-unknown').textContent})));assert.deepEqual(list.map(r=>r.id),['C','N','P','S','Fe']);for(const r of list){assert(r.source.startsWith('https://doi.org/'));assert.match(r.local,/Доступность местного вещества не установлена/);if(!has)assert.match(r.local,/не разделены/);}assert.equal(await p.locator('#chem-active').isVisible(),true);};await checkChem(active);
   // Static thought-experiment, independently recomputed dimensionally from
   // the stated analog inputs rather than from the runtime diagnostic helper.
   const budget=p.locator('#energy-budget');await budget.locator(':scope > summary').click();await p.locator('#energy-constraints summary').click();const analog=numbers(await txt('#energy-analogue-j')),step=numbers(await txt('#energy-step-j')),R=3389500,S=586.2,A=4*Math.PI*R**2;
   const expectedAnalog=[1.1e7*1000*630*200,2.8e7*3000*1200*1000],expectedStep=[180,605].map(g=>2*g*Math.sqrt(86400/Math.PI)*A);
   for(let k=0;k<2;k++){assert(Math.abs(analog[k]/expectedAnalog[k]-1)<.006);assert(Math.abs(step[k]/expectedStep[k]-1)<.006);}
   const olr=numbers(await txt('#energy-constraint-olr')),net=numbers(await txt('#energy-constraint-net')),black=5.670374419e-8*273.15**4;
   for(const [q,v] of [[olr[0],black/2],[olr[1],black],[net[0],S/4*(1-.26)-black],[net[1],S/4*(1-.23)-black/2]])assert(Math.abs(q-v)<=.051);
   for(const id of ['#energy-geological-flux','#energy-net-flux','#energy-reservoir-j'])assert.match(await txt(id),/не рассчитан/);
   assert.match(await p.locator('#energy-constraints').innerText(),/НЕ ПРОГНОЗ/);
   const proof=await p.evaluate(async({base,ms})=>{const [{createWorld},spec]=await Promise.all([import(base+'/src/world.js'),fetch(base+'/data/world.json').then(r=>r.json())]);const w=createWorld(spec),s=w.sample(ms);return {P:s.pressure,columns:s.hydrology?.sites??null};},{base:origin+'/living-mars',ms:now});
   if(active){
    const fold=p.locator('.hydro-fold').filter({has:p.locator('#hydro-energy')});await fold.locator('summary').click();await select(1);
    const er=()=>p.locator('#hydro-energy > div').evaluateAll(rs=>Object.fromEntries(rs.map(r=>[r.querySelector('dt').textContent,r.querySelector('dd').textContent])));
    const row=await er(),f=proof.columns[1].flows,absorbed=334000*f.melt+2500000*f.evaporation+2834000*f.sublimation,released=334000*f.freeze+2500000*f.condensation+2834000*f.deposition;
    for(const [k,v] of [['Поглощено фазами',absorbed],['Выделено фазами',released]])assert(Math.abs(num(row[k])-v)<=Math.max(1e-6,Math.abs(v)*.0006),`${k} ${row[k]} vs ${v}`);
    assert.match(row['Невязка баланса'],/≈\s*0 Дж\/м²/);assert.equal(Object.keys(row).length,6);
   }else assert.equal(await p.locator('#hydro-observed').isVisible(),true);
   const beforeRef=await txt('#ice-grs-value');await p.locator('#origin').click();await checkChem(false);assert.equal(await p.locator('#hydro-observed').isVisible(),true);assert.equal(await txt('#ice-grs-value'),beforeRef,'historical real-world data independent of simulation dates');
   await p.locator('#live').click();await checkChem(active);assert(Math.abs(num(await txt('#pressure'))-proof.P)<.003);assert.equal(await txt('#ice-grs-value'),beforeRef);
   // Both legacy pole shortcuts are real geographic reference points, not
   // blanket claims about ice at the pole. GRS has no polar-bin estimate.
   await p.getByRole('button',{name:'Высоты',exact:true}).click();await p.locator('#pole-north').click();assert.match(await txt('#pole-note'),/ледовая геологическая единица не выделена/);assert.match(await txt('#pole-note'),/Северный остаточный водяной лёд/);assert.match(await txt('#pole-note'),/GRS: нет оценки/);
   await p.locator('#pole-south').click();assert.match(await txt('#pole-note'),/Гесперийские ледосодержащие/);assert.match(await txt('#pole-note'),/Южный остаточный лёд, главным образом CO₂/);assert.match(await txt('#pole-note'),/GRS: нет оценки/);assert.match(await txt('#pole-note'),/запасы и таяние льда модель не рассчитывает/i);assert.equal(requests.length,retry?2:1);
   assert.equal(await p.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1),false);assert.deepEqual(errors,[]);assert.deepEqual(outside,[]);
   console.log(`PASS Q02/Q03/Q04 context ${width}×${height} ${active?'calculated hydrology':'current pre-V'}${retry?' failed ice source retry':''}: independent physical values/units, exact raw GRS rows, static USGS and chemical references, no fabricated stock or energy, archive restore`);
  }finally{await ctx.close();}
 }
}

// Real V01 local CTX viewer: one bounded geographic map, native 6m source
// only inside two windows, lower measured levels elsewhere. No world time
// changes or full-atlas downloads; the separate scenario art stays switchable.
async function testContextDetail(b,origin,url){
 const native=['2-1','2-2','3-1','3-2','4-5','4-6','5-5','5-6'],spanKm=49.152;
 for(const [width,height,dpr,missing] of [[1919,1079,1,false],[390,844,2,false],[1440,900,1,true]]){
  const ctx=await b.newContext({viewport:{width,height},deviceScaleFactor:dpr,reducedMotion:'reduce',hasTouch:width<500});
  try{
   if(width<500)await ctx.addInitScript(()=>{Element.prototype.requestFullscreen=undefined;});
   const p=await ctx.newPage(),requested=[],errors=[],outside=[];p.on('pageerror',e=>errors.push(String(e)));p.on('response',r=>{if(r.status()>=400)errors.push(`${r.status()} ${r.url()}`);});
   await ctx.route('**/*',r=>{const u=r.request().url();if(!u.startsWith(origin+'/')){outside.push(u);return r.abort();}if(u.includes('/assets/context/')){requested.push(u.split('/assets/context/')[1]);if(missing&&u.includes('/detail/6/'))return r.abort();}return r.continue();});
   await ctx.addInitScript(()=>{window.ctxPerf={long:[],inputs:[]};try{new PerformanceObserver(l=>ctxPerf.long.push(...l.getEntries().map(e=>e.duration))).observe({entryTypes:['longtask']});}catch{};for(const type of ['wheel','pointermove','pointerdown','pointerup'])addEventListener(type,e=>{if(e.target?.id==='ctx-view'&&(type!=='pointermove'||e.buttons))ctxPerf.inputs.push({type,delay:Math.max(0,performance.now()-e.timeStamp)});},true);});
   await p.goto(url);await p.waitForSelector('html[data-ready=true]');assert.equal(requested.length,0);
   await p.locator('#fullscreen').click();await p.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='true');await p.locator('#archive-range').evaluate(e=>{e.value='0';e.dispatchEvent(new Event('input',{bubbles:true}));});
   const P=await p.locator('#pressure').textContent(),notes=await p.locator('#entries').textContent(),cursor=await p.locator('#archive-range').inputValue(),view=p.locator('#ctx-view');
   const t=performance.now();await p.locator('#impact-plan-open').click();
   const read=()=>view.evaluate(c=>{const d=c.dataset;return {x:+d.ctxCameraX,y:+d.ctxCameraY,zoom:+d.ctxZoom,tier:d.ctxTier,status:d.ctxStatus,target:+d.ctxRequestedMetres,source:+d.ctxSourceMetres,finest:+d.ctxFinestMetres,coverage:+d.ctxCoverage,available:+d.ctxAvailableCoverage,loaded:+d.ctxLoadedTiles,needed:+d.ctxNeededTiles,cache:+d.ctxCacheTiles,bytes:+d.ctxCacheBytes,inflight:+d.ctxInflight,km:+d.ctxKmPerCssPixel,span:+d.ctxViewportKm,w:c.width,h:c.height,reason:d.ctxReason,rendered:d.ctxRendered,rect:c.getBoundingClientRect().toJSON()};});
   const awaitTile=async({z,tier,status,target,coverage,available}={})=>{try{await p.waitForFunction(o=>{const d=document.querySelector('#ctx-view').dataset;return d.ctxRendered==='true'&&(o.z===undefined||Math.abs(+d.ctxZoom-o.z)<1e-8)&&(!o.tier||d.ctxTier===o.tier)&&(!o.status||d.ctxStatus===o.status)&&(o.target===undefined||+d.ctxRequestedMetres===o.target)&&(o.coverage===undefined||Math.abs(+d.ctxCoverage-o.coverage)<1e-8)&&(o.available===undefined||Math.abs(+d.ctxAvailableCoverage-o.available)<1e-8)&&+d.ctxInflight===0;},{z,tier,status,target,coverage,available},{timeout:12000});}catch(e){console.error('CTX DETAIL DEBUG',width,{z,tier,status,target,coverage,available},await read(),requested);throw e;}const r=await read();assert(r.cache<=12&&r.inflight<=2);assert.equal(r.bytes,r.cache*1028**2*4);assert(Math.abs(r.span-spanKm/r.zoom)<1e-9);assert(Math.abs(r.km-spanKm/(Math.min(r.rect.width,r.rect.height)*r.zoom))<1e-6);return r;};
   const overview=await awaitTile({z:1,tier:'48m',status:'ready',target:48,coverage:1});const overviewMs=performance.now()-t;
   await p.waitForFunction(()=>document.querySelector('#ctx-view').dataset.ctxScenarioRendered==='true');assert.deepEqual(requested,['elysium-ctx-48m.webp','scenario/impact-art-v1.webp'],'observational overview and separate artwork only, no manifest or fine tile prefetch');
   await p.locator('#ctx-scenario-toggle').click();await p.waitForFunction(()=>document.querySelector('#ctx-view').dataset.ctxScenarioStatus==='off');
   const scale=async r=>{const v=await p.locator('#ctx-scale').evaluate(e=>({distance:+e.dataset.km,line:e.querySelector('i').getBoundingClientRect().width}));assert(Math.abs(v.line*r.km-v.distance)<Math.max(.03,r.km*1.6));};await scale(overview);
   const markCenter=async(name,r)=>{const target=name==='impact'?[265.728549059364/1024,327.16688659496504/1024]:[732.9751293/1024,797.7933678/1024];assert(Math.abs(r.x-target[0])<1e-8&&Math.abs(r.y-target[1])<1e-8,'scene coordinate remains precisely centered when focused');};
   const fitZoom=spanKm/18,detailZoom=fitZoom*1.35**4;
   const focusImpactDetail=async()=>{
    await p.locator('#ctx-focus-impact').click();await markCenter('impact',await awaitTile({z:fitZoom}));
    // Impact focus frames the crater; manual zoom still exercises native tiles.
    for(let i=0;i<4;i++)await p.locator('#ctx-zoom-in').click();
    const focused=await awaitTile({z:detailZoom,tier:missing?'12m':'6m',status:missing?'partial':'ready',target:6,coverage:missing?0:1,available:1});await markCenter('impact',focused);await scale(focused);
    return focused;
   };
   let focused=await focusImpactDetail();
   assert(requested.some(u=>u.startsWith('detail/6/')));assert(requested.filter(u=>u.startsWith('detail/6/')).every(u=>native.includes(u.split('/').at(-1).replace('.webp',''))),'no requests outside available native windows');
   assert(new Set(requested.filter(u=>u.startsWith('detail/6/'))).size<=4,'only visible native impact neighbors requested');
   assert.match(await p.locator('#ctx-resolution').innerText(),missing?/12 м\/пиксель/:/6 м\/пиксель/);if(missing){assert.match(await p.locator('#ctx-detail-status').innerText(),/0%/);assert.notEqual(focused.reason,'ready');}
   else{
    const firstPixel=await view.evaluate(c=>{const a=c.getContext('2d').getImageData(0,0,c.width,c.height).data;let nonzero=0;for(let i=3;i<a.length;i+=4)if(a[i]===255)nonzero++;return nonzero/(a.length/4);});assert(firstPixel>.99,'source has no blank geometric holes');
    if(process.env.MARS_QA_DIR)await p.screenshot({path:path.join(process.env.MARS_QA_DIR,'ctx-native-impact-'+width+'.png')});
    await p.locator('#ctx-focus-fracture').click();let other=await awaitTile({z:detailZoom,tier:'mixed',status:'partial',target:6});assert(other.coverage>0&&other.coverage<1,'real observed trace crosses the native coverage boundary');await markCenter('fracture',other);await scale(other);assert(requested.some(u=>/detail\/6\/[45]-[56]\.webp/.test(u)));
    // Reset and use the actual plus controls at the map centre. The requested
    // 6m level is not available here, and actual 12m fallback must stay visible.
    await p.locator('#ctx-reset').click();await awaitTile({z:1,tier:'48m',status:'ready',target:48});
    for(let i=0;i<7;i++)await p.locator('#ctx-zoom-in').click();const outsideNative=await awaitTile({z:1.35**7,tier:'12m',status:'partial',target:6,coverage:0,available:0});assert.equal(outsideNative.reason,'coverage-limit');assert.match(await p.locator('#ctx-resolution').innerText(),/12 м\/пиксель/);assert.match(await p.locator('#ctx-detail-status').innerText(),/0%/);await scale(outsideNative);
    focused=await focusImpactDetail();
    // Only actual pointer interactions can move the camera; the marker shifts
    // by the pan in CSS pixels, preserving source and scale while dragged.
    await view.scrollIntoViewIfNeeded();const box=await view.boundingBox(),mid={x:box.x+box.width/2,y:box.y+box.height/2};const dx=Math.min(45,box.width*.12);
    await p.evaluate(()=>{ctxPerf.long=[];ctxPerf.inputs=[];});
    if(width<500){
     const cd=await ctx.newCDPSession(p);await cd.send('Input.dispatchTouchEvent',{type:'touchStart',touchPoints:[{x:mid.x-35,y:mid.y,id:1},{x:mid.x+35,y:mid.y,id:2}]});await cd.send('Input.dispatchTouchEvent',{type:'touchMove',touchPoints:[{x:mid.x-60,y:mid.y,id:1},{x:mid.x+60,y:mid.y,id:2}]});await cd.send('Input.dispatchTouchEvent',{type:'touchEnd',touchPoints:[]});await cd.detach();
     await p.waitForFunction(z=>+document.querySelector('#ctx-view').dataset.ctxZoom>z,focused.zoom);const pinch=await awaitTile({tier:'6m',status:'ready',target:6,coverage:1,available:1});assert(pinch.zoom<=12.8);await markCenter('impact',pinch);await scale(pinch);
    }else{
     await p.mouse.move(mid.x-80,mid.y);await p.mouse.down();await p.mouse.move(mid.x-80+dx,mid.y,{steps:5});await p.mouse.up();await p.waitForFunction(({x,dx,fit,z})=>Math.abs(+document.querySelector('#ctx-view').dataset.ctxCameraX-(x-dx/(fit*z)))<.001,{x:focused.x,dx,fit:box.width,z:focused.zoom});
     const afterDrag=await awaitTile({z:focused.zoom});assert(Math.abs(afterDrag.km-focused.km)<1e-9);
     await p.mouse.move(mid.x-100,mid.y+70);await p.mouse.wheel(0,-510);await p.waitForFunction(()=>+document.querySelector('#ctx-view').dataset.ctxZoom===12.8);const max=await awaitTile({z:12.8});assert(max.source>=6&&max.source<=48);await scale(max);
    }
    const perf=await p.evaluate(()=>window.ctxPerf);console.log(`CTX interaction diagnostics ${width}: base ready ${Math.round(overviewMs)}ms; ${perf.inputs.length} input events, max delay ${Math.round(Math.max(0,...perf.inputs.map(x=>x.delay)))}ms; ${perf.long.length} long tasks total ${Math.round(perf.long.reduce((s,n)=>s+n,0))}ms (cloud only)`);
   }
   await p.keyboard.press('Escape');await p.waitForFunction(()=>!document.querySelector('#impact-dialog').open);assert.equal(await p.locator('#fullscreen').getAttribute('aria-pressed'),'true');const count=requested.length;await p.waitForTimeout(300);assert.equal(requested.length,count,'closed observational view no background atlas requests');
   await p.keyboard.press('Escape');await p.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='false');assert.equal(await p.locator('#archive-range').inputValue(),cursor);assert.equal(await p.locator('#pressure').textContent(),P);assert.equal(await p.locator('#entries').textContent(),notes);assert.equal(await p.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1),false);
   assert.deepEqual(errors,[]);assert.deepEqual(outside,[]);console.log(`PASS CTX detail ${width}×${height} DPR${dpr}: ${missing?'native tile failure fallback':'6m only inside actual windows; 12m outside; pointer/pinch, scale and cache'}, no world changes/external loads`);
  }finally{await ctx.close();}
 }
}

(async()=>{let b;try{await new Promise(r=>server.listen(0,'127.0.0.1',r));const origin='http://127.0.0.1:'+server.address().port,url=origin+'/living-mars/';
 b=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE||undefined,headless:true,args:process.env.BROWSER_EXECUTABLE?['--no-sandbox','--disable-gpu','--disable-dev-shm-usage']:[]});
 if(process.env.MARS_ENERGY_ONLY==='1'){await testEnergyDiagnostic(b,origin,url);return;}
 if(process.env.MARS_AVAILABILITY_ONLY==='1'){await testScenarioAvailability(b,origin,url);return;}
 if(process.env.MARS_OBSERVATION_REGRESSION_ONLY==='1'){await testV5(b,origin,url);await testV5(b,origin,url,true);return;}
 if(process.env.MARS_ARCHIVE_REGRESSION_ONLY==='1'){await testDock(b,origin,url);await testDockActual(b,origin,url);await testEnergyDiagnostic(b,origin,url);await testScenarioAvailability(b,origin,url);await testV5(b,origin,url);await testV5(b,origin,url,true);return;}
 if(process.env.MARS_COMPARISON_ONLY==='1'){await testComparison(b,origin,url);return;}
 if(process.env.MARS_SCIENCE_ONLY==='1'){await testScienceContext(b,origin,url);return;}
 if(process.env.MARS_FINE_ONLY==='1'){await testFineDetail(b,origin,url);return;}
 if(process.env.MARS_CTX_ONLY==='1'){await testContextMap(b,origin,url);return;}
 if(process.env.MARS_CTX_DETAIL_ONLY==='1'){await testContextDetail(b,origin,url);return;}
 if(process.env.MARS_IMPACT_REGRESSION_ONLY==='1'){await testImmersive(b,origin,url);await testImpact(b,origin,url);return;}
 if(process.env.MARS_QUALITY_ONLY==='1'){await testSettlingRace(b,origin,url);return;}
 await testMotionBudget(b,origin,url);
 await testSettlingRace(b,origin,url);
 if(process.env.MARS_PERF_ONLY==='1')return;
 await testFineDetail(b,origin,url);
 await testContextMap(b,origin,url);
 await testContextDetail(b,origin,url);
 await testImmersive(b,origin,url);
 if(process.env.MARS_IMMERSIVE_ONLY==='1')return;
 await testImpact(b,origin,url);
 if(process.env.MARS_IMPACT_ONLY==='1')return;
 if(process.env.MARS_RENDER_REGRESSION_ONLY!=='1'){await testDock(b,origin,url);await testDockActual(b,origin,url);await testEnergyDiagnostic(b,origin,url);await testScenarioAvailability(b,origin,url);await testComparison(b,origin,url);await testScienceContext(b,origin,url);}
 if(process.env.MARS_RELEASE_ONLY!=='1'&&process.env.MARS_DOCK_ONLY!=='1'){
 for(const [w,h] of [[1440,900],[390,844],[320,760]]){
   const ctx=await b.newContext({viewport:{width:w,height:h},reducedMotion:'reduce',hasTouch:w<500}),p=await ctx.newPage(),errors=[],outside=[];
   await p.route('**/*',route=>{if(route.request().url().startsWith(origin+'/'))return route.continue();outside.push(route.request().url());return route.abort();});
   p.on('pageerror',e=>errors.push(String(e)));p.on('response',r=>{if(r.status()>=400)errors.push(r.status()+' '+r.url());});
   if(w<500)await ctx.addInitScript(()=>{Element.prototype.requestFullscreen=undefined;});
   // Test both early and distant history reproducibly, independent of the
   // real date the suite is run. Production still uses real Date.now().
   await ctx.addInitScript(day=>{const wall=Date.now(),now=Date.now.bind(Date);Date.now=()=>Date.parse('2026-12-25T17:18:24.945Z')+day*86400000+(now()-wall);},w>=500?90.4:.25);
   // All original 0.5.0-specific outcomes stay covered under their original world spec.
   await useV3Snapshot(p);
   await p.goto(url);await p.waitForSelector('html[data-ready=true]');await p.waitForFunction(()=>document.querySelector('#globe').width>100);
   const texture=await p.locator('#globe').evaluate(c=>{const a=c.getContext('2d').getImageData(0,0,c.width,c.height).data;let colored=0;for(let i=0;i<a.length;i+=4)if(a[i+3]&&a[i]>a[i+2]+4)colored++;return colored;});assert(texture>8000,'visible textured planet');
   const overflow=await p.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1);assert.equal(overflow,false,'horizontal overflow at '+w);
   const presentPressure=await p.locator('#pressure').innerText(),presentNotes=await p.locator('#entries li').count();
   assert.match(await p.locator('#rate-volatiles').innerText(),/^\+/);
   if(w>=500){assert.match(await p.locator('#rate-oxygen-source').innerText(),/^\+/);assert(presentNotes>1);assert.equal(await p.locator('#rule-tag').innerText(),'Модель III · недра');}
   else assert.equal(await p.locator('#rate-oxygen-source').innerText(),'—');
   assert.equal(await p.locator('#origin-card').isVisible(),true);assert.match(await p.locator('#origin-card').innerText(),/Удар, разбудивший недра/);
   const stock=async key=>p.locator('#'+key+'-bar').evaluate(el=>({value:el.value,max:el.max}));
   const currentGas=await stock('gas'),currentHeat=await stock('heat');
   assert(currentGas.value<currentGas.max&&currentHeat.value<currentHeat.max,'stock spent since genesis');
   assert.equal(await p.locator('#pressure-escape-row').isVisible(),true);
   assert.equal(await p.locator('#oxygen-escape-row').isVisible(),true);
   assert.match(await p.locator('#geology-status').innerText(),w>=500?/Извлечение ограничено остатком/:/Ранняя запись/);
   if(w>=500){assert.match(await p.locator('#rate-pressure-escape').innerText(),/^−/);assert.match(await p.locator('#rate-oxygen-escape').innerText(),/^−/);}
   if(process.env.MARS_QA_DIR)await p.locator('#origin-card').screenshot({path:path.join(process.env.MARS_QA_DIR,'origin-'+w+'.png')});
   if(process.env.MARS_QA_DIR)await p.screenshot({path:path.join(process.env.MARS_QA_DIR,'causal-initial-'+w+'.png'),fullPage:true});
   await p.locator('#origin').click();
   assert.deepEqual(await stock('gas'),{max:260,value:260});assert.deepEqual(await stock('heat'),{max:600,value:600});
   assert.equal(await p.locator('#pressure-escape-row').isVisible(),true);assert.equal(await p.locator('#oxygen-escape-row').isVisible(),true);
   assert.match(await p.locator('#geology-status').innerText(),/Ранняя запись/);
   await p.locator('#reset').click();await p.locator('#globe').scrollIntoViewIfNeeded();
   await p.waitForFunction(()=>Number(document.querySelector('#globe').dataset.solarInstant)===Date.parse('2026-12-25T17:18:24.945Z'));
   const archivedSun=await p.locator('#globe').getAttribute('data-sun-lon'),incidence=Number(await p.locator('#globe').getAttribute('data-center-incidence'));
   assert(Math.abs(Number(archivedSun)+118)<1e-6);
   let pb=await p.locator('#globe').boundingBox();await p.mouse.move(pb.x+pb.width/2,pb.y+pb.height/2);
   await p.waitForFunction(()=>!document.querySelector('#probe-info').hidden&&document.querySelector('#probe-height').textContent.includes('Высота MOLA ≈'));
   assert.match(await p.locator('#probe-temp').innerText(),/^≈/);assert.match(await p.locator('#probe-local').innerText(),/Местное время сола/);assert.match(await p.locator('#probe-near').innerText(),/Вне расчётных точек/);
   // Mouse hover is transient, INCLUDING after a click. A click at one
   // coordinate must never prevent observations at other coordinates.
   const cx=pb.x+pb.width/2,cy=pb.y+pb.height/2,hoverPoint=await p.locator('#probe-info').evaluate(e=>[e.dataset.lat,e.dataset.lon]);
   assert.equal(await p.locator('#probe-info').getAttribute('data-pinned'),'false');
   await p.mouse.click(cx,cy);assert.equal(await p.locator('#probe-info').getAttribute('data-pinned'),'false');
   await p.mouse.move(cx+28,cy-16);await p.waitForFunction(old=>{const e=document.querySelector('#probe-info');return !e.hidden&&e.dataset.pinned==='false'&&(e.dataset.lat!==old[0]||e.dataset.lon!==old[1]);},hoverPoint);
   await p.mouse.move(pb.x+3,pb.y+3);assert.equal(await p.locator('#probe-info').isVisible(),false,'outside disc hides hover');
   await p.mouse.move(cx,cy);assert.equal(await p.locator('#probe-info').isVisible(),true);
   await p.locator('#reset').hover();assert.equal(await p.locator('#probe-info').isVisible(),false,'mouseleave after click hides hover');
   await p.mouse.move(cx,cy);await p.locator('#reset').focus();await p.keyboard.press('Escape');
   assert.equal(await p.locator('#probe-info').isVisible(),false,'Escape clears hover even outside canvas focus');
   // Touch and keyboard retain deliberately selected observations.
   if(w<500){await p.touchscreen.tap(cx,cy);}else{await p.locator('#globe').focus();await p.keyboard.press('Enter');}
   await p.waitForFunction(()=>!document.querySelector('#probe-info').hidden&&document.querySelector('#probe-info').dataset.pinned==='true');
   const pointBefore=await p.locator('#probe-info').evaluate(e=>[e.dataset.lat,e.dataset.lon]),tempBefore=await p.locator('#probe-temp').innerText(),clockBefore=await p.locator('#probe-local').innerText();
   await p.locator('#globe').focus();await p.keyboard.press('ArrowRight');await p.waitForFunction(old=>Math.abs(Number(document.querySelector('#globe').dataset.centerIncidence)-old)>.005,incidence);
   assert.equal(await p.locator('#globe').getAttribute('data-sun-lon'),archivedSun);
   assert.deepEqual(await p.locator('#probe-info').evaluate(e=>[e.dataset.lat,e.dataset.lon]),pointBefore);assert.equal(await p.locator('#probe-temp').innerText(),tempBefore);assert.equal(await p.locator('#probe-local').innerText(),clockBefore);
   const archiveSeconds=await p.locator('#archive-range').evaluate(e=>Math.min(44387,Math.max(1,Math.floor(Number(e.max)/2))));
   await p.locator('#archive-range').evaluate((e,v)=>{e.value=String(v);e.dispatchEvent(new Event('input',{bubbles:true}));},archiveSeconds);
   await p.waitForFunction(v=>Number(document.querySelector('#globe').dataset.solarInstant)===Date.parse('2026-12-25T17:18:24.945Z')+1000*v,archiveSeconds);
   assert.notEqual(await p.locator('#globe').getAttribute('data-sun-lon'),archivedSun);assert.notEqual(await p.locator('#probe-local').innerText(),clockBefore);
   assert.deepEqual(await p.locator('#probe-info').evaluate(e=>[e.dataset.lat,e.dataset.lon]),pointBefore);
   if(process.env.MARS_QA_DIR)await p.locator('#planet-observer').screenshot({path:path.join(process.env.MARS_QA_DIR,'solar-probe-'+w+'.png')});
   if(w<500)await p.locator('#probe-clear').tap();else await p.locator('#probe-clear').click();
   assert.equal(await p.locator('#probe-info').isVisible(),false);
   await p.locator('#globe').focus();await p.keyboard.press('Enter');assert.equal(await p.locator('#probe-info').getAttribute('data-pinned'),'true');await p.keyboard.press('Enter');assert.equal(await p.locator('#probe-info').isVisible(),false);
   await p.locator('#live').click();await p.locator('#reset').click();
   await p.getByRole('button',{name:'Среда',exact:true}).click();
   await p.waitForFunction(()=>document.querySelector('#globe').dataset.layer==='environment');
   assert.equal(await p.locator('#environment-tools').isVisible(),true);assert.equal(await p.locator('#layer-legend .legend-item').count(),3);
   await p.locator('#inspect-region').selectOption('1');await p.waitForFunction(()=>!document.querySelector('.model-point[data-region="1"]').hidden);
   assert.match(await p.locator('#inspect-name').innerText(),/Эллада/);assert.match(await p.locator('.model-point[data-region="1"]').getAttribute('aria-label'),/Температура района/);
   await p.locator('#environment-field').selectOption('water');const wetNow=await p.locator('.model-point[data-region="1"] .point-val').innerText();
   if(w>=500)assert.notEqual(wetNow,'0,00%');else assert.equal(wetNow,'0,00%');
   await p.locator('#origin').click();assert.equal(await p.locator('.model-point[data-region="1"] .point-val').innerText(),'0,00%');
   assert.match(await p.locator('#layer-moment').innerText(),/АРХИВ/);await p.locator('#live').click();
   if(w>=500)assert.notEqual(await p.locator('.model-point[data-region="1"] .point-val').innerText(),'0,00%');
   await p.locator('#environment-field').selectOption('life');assert.match(await p.locator('.model-point[data-region="1"]').getAttribute('aria-label'),/Живой покров/);
   await p.locator('.model-point[data-region="1"]').click();assert.match(await p.locator('#inspect-name').innerText(),/Эллада/);
   if(process.env.MARS_QA_DIR)await p.locator('#planet-observer').screenshot({path:path.join(process.env.MARS_QA_DIR,'environment-'+w+'.png')});
   assert.equal(await p.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1),false);
   await p.getByRole('button',{name:'На весь экран',exact:true}).click();await p.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='true');
   assert(await p.locator('#planet-observer').evaluate(el=>el===document.fullscreenElement||el.classList.contains('is-expanded')));
   if(w<500)assert(await p.locator('#planet-observer').evaluate(el=>el.classList.contains('is-expanded')));
   const expanded=await p.locator('#planet-observer').boundingBox();assert(expanded.width>=w-2&&expanded.height>=h-2,'expanded planet spans the whole viewport');
   await showFullscreenTools(p);assert.equal(await p.locator('#environment-tools').isVisible(),true);assert.equal(await p.locator('#inspect-region').isVisible(),true);
   await p.locator('#globe').focus();await p.keyboard.press('Enter');assert.equal(await p.locator('#probe-info').getAttribute('data-pinned'),'true');
   const envBounds=await p.locator('#environment-tools').boundingBox();assert(envBounds.y+envBounds.height<=expanded.height+1);
   await p.keyboard.press('Escape');await p.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='false');
   assert.equal(await p.locator('#probe-info').isVisible(),false,'fullscreen Escape dismisses observation');
   await p.getByRole('button',{name:'Высоты',exact:true}).click();
   await p.waitForFunction(()=>document.querySelector('#map-detail').dataset.height==='ready');
   assert.match(await p.locator('#map-detail').innerText(),/MOLA/);assert.equal(await p.locator('.height-scale').isVisible(),true);
   await p.locator('#pole-north').click();await p.waitForFunction(()=>!document.querySelector('#marker').hidden&&document.querySelector('#marker-name').textContent.includes('Северная'));
   assert.match(await p.locator('#coord').innerText(),/76.0° С/);assert.match(await p.locator('#pole-note').innerText(),/статична/);
   await p.waitForFunction(()=>document.querySelector('#map-detail').dataset.state==='ready',{},{timeout:20000});
   if(process.env.MARS_QA_DIR)await p.locator('#planet-observer').screenshot({path:path.join(process.env.MARS_QA_DIR,'polar-'+w+'.png')});
   await p.locator('#pole-south').click();await p.waitForFunction(()=>document.querySelector('#coord').textContent.includes('76.0° Ю'));assert.match(await p.locator('#marker-name').innerText(),/Южная/);
   await p.getByRole('button',{name:'Мир',exact:true}).click();await p.locator('#reset').click();assert.equal(await p.locator('#zoom').innerText(),'100%');

   await p.getByRole('button',{name:'Приблизить',exact:true}).click();assert.equal(await p.locator('#zoom').innerText(),'113%');
   await p.locator('#minus').click();assert.equal(await p.locator('#zoom').innerText(),'100%');
   await p.locator('[data-layer=environment]').click();await p.locator('#inspect-region').selectOption('1');await p.locator('[data-layer=world]').click();await p.waitForFunction(()=>!document.querySelector('#marker').hidden);assert.match(await p.locator('#marker-name').innerText(),/Эллада/);
   await p.locator('#globe').focus();await p.keyboard.press('ArrowRight');assert.match(await p.locator('#globe-help').innerText(),/Наведите или коснитесь точки/);assert.equal(await p.locator('#atlas').count(),0);
   await p.locator('#reset').click();assert.equal(await p.locator('#zoom').innerText(),'100%');
   await p.getByRole('button',{name:'На весь экран',exact:true}).click();await p.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='true');
   let globe=await p.locator('#globe').boundingBox();await p.mouse.move(globe.x+globe.width/2,globe.y+globe.height/2);
   for(let j=0;j<5;j++)await p.mouse.wheel(0,-510);await p.waitForFunction(()=>document.querySelector('#zoom').innerText==='1280%');
   try{await p.waitForFunction(()=>document.querySelector('#map-detail').dataset.state==='ready',{},{timeout:20000});}catch(e){console.error('DETAIL DEBUG',await p.evaluate(()=>({state:document.querySelector('#map-detail').dataset.state,zoom:document.querySelector('#zoom').innerText,tiles:document.querySelector('#globe').dataset.detailTiles,hidden:document.hidden,fs:document.fullscreenElement?.id,canvas:document.querySelector('#globe').getBoundingClientRect().toJSON(),detailRequests:performance.getEntriesByType('resource').filter(r=>r.name.includes('/detail/')).map(r=>[r.name,r.transferSize])})),errors);throw e;}
   assert(Number(await p.locator('#globe').getAttribute('data-detail-tiles'))>0,'fine relief tiles decoded and rendered');
   const coarseCoord=await p.locator('#coord').innerText();await p.mouse.down();
   assert.equal(await p.locator('#probe-info').isVisible(),false,'drag starts by hiding the hover');
   await p.mouse.move(globe.x+globe.width/2+57,globe.y+globe.height/2+23,{steps:5});
   assert.equal(await p.locator('#probe-info').isVisible(),false,'no hover obstructs panning');
   await p.mouse.up();
   await p.waitForFunction(old=>document.querySelector('#coord').innerText!==old,coarseCoord);
   await p.waitForFunction(()=>!document.querySelector('#probe-info').hidden&&document.querySelector('#probe-info').dataset.pinned==='false');
   await p.mouse.click(globe.x+globe.width/2,globe.y+globe.height/2);
   assert.equal(await p.locator('#probe-info').getAttribute('data-pinned'),'false','fullscreen deep zoom mouse click never pins');
   await showFullscreenTools(p);await p.locator('#plus').hover();assert.equal(await p.locator('#probe-info').isVisible(),false,'fullscreen mouseleave after click hides hover');
   if(process.env.MARS_QA_DIR)await p.screenshot({path:path.join(process.env.MARS_QA_DIR,'zoom-'+w+'.png')});
   assert.equal(await p.locator('#zoom').innerText(),'1280%');await p.getByRole('button',{name:'Выйти из полноэкранного режима'}).click();await p.waitForFunction(()=>document.querySelector('#fullscreen').getAttribute('aria-pressed')==='false');
   await p.locator('#reset').click();assert.equal(await p.locator('#zoom').innerText(),'100%');
   await p.locator('#origin').click();assert.equal(await p.locator('#temperature').innerText(),'−63,00');assert.equal(await p.locator('#clock').innerText(),'00:00:00');
   assert.equal(await p.locator('#pressure').innerText(),'6,360');assert.equal(await p.locator('#entries li').count(),presentNotes);assert.equal(await p.locator('#entries li[data-position=selected]').getAttribute('data-journal-key'),'genesis');assert.equal(await p.locator('#gate-pressure').getAttribute('data-pass'),'unknown');assert.equal(await p.locator('#gate-wet').getAttribute('data-pass'),'unknown');
   assert.match(await p.locator('#water-reason').innerText(),/разрежена/);assert.match(await p.locator('#life-reason').innerText(),/воды недостаточно/);
   assert.equal(await p.locator('#rate-oxygen-source').innerText(),'—');
   if(w>=500){const day=p.locator('#archive-day');await day.fill('21');await day.press('Enter');assert.equal(await p.locator('#day-label').innerText(),'ДЕНЬ 21');assert.equal(await p.locator('#clock').innerText(),'00:00:00');
    assert.equal(await p.locator('#entries li').count(),presentNotes);assert(await p.locator('#entries li[data-position=later]').count()>0);assert.notEqual(await p.locator('#pressure').innerText(),presentPressure);
    await p.locator('#archive-prev').click();assert.equal(await p.locator('#day-label').innerText(),'ДЕНЬ 20');await p.locator('#archive-next').click();assert.equal(await p.locator('#day-label').innerText(),'ДЕНЬ 21');}
   await p.locator('#archive-range').evaluate(el=>{el.value=String(Math.floor(Number(el.max)/2));el.dispatchEvent(new Event('input',{bubbles:true}));});
   assert.equal(await p.locator('#mode-label').innerText(),'АРХИВ');assert.notEqual(await p.locator('#pressure').innerText(),'6,360');
   await p.locator('#archive-speed').selectOption('0.5');await p.locator('#archive-play').click();await p.waitForFunction(()=>document.querySelector('#archive-play').getAttribute('aria-label')==='Пауза таймлапса');
   const startValue=Number(await p.locator('#archive-range').inputValue());await p.waitForFunction(old=>Number(document.querySelector('#archive-range').value)>old,startValue);
   await p.locator('#archive-play').click();const pauseValue=await p.locator('#archive-range').inputValue();await p.waitForTimeout(300);assert.equal(await p.locator('#archive-range').inputValue(),pauseValue);
   await p.locator('#archive-speed').selectOption('4');await p.locator('#archive-play').click();await p.waitForFunction(()=>document.querySelector('#mode-label').textContent==='СЕЙЧАС',{},{timeout:20000});assert.equal(await p.locator('#archive-now').isDisabled(),true);
   assert(await p.locator('#entries li').count()>=presentNotes);
   await p.locator('#live').click();assert.equal(await p.locator('#mode-label').innerText(),'СЕЙЧАС');
   assert((await stock('gas')).value<=currentGas.value);assert((await stock('heat')).value<=currentHeat.value);
   await p.locator('#rotate').click();assert.equal(await p.locator('#rotate').getAttribute('aria-pressed'),'true');await p.locator('#rotate').click();
   await p.locator('#about summary').click();assert.equal(await p.locator('#about').evaluate(d=>d.open),true);
   assert.deepEqual(errors,[]);assert.deepEqual(outside,[]);console.log('PASS',w+'×'+h,'body-fixed Sun, transient mouse hover/click/drag, intentional touch/keyboard pin, historical probes, real MOLA, three layers, historical region markers, both poles, fullscreen, Esc, deep zoom, actual relief, panning, atlas, causal balances and genesis/remaining stocks, timeline scrub/day/pause/speed/live, no overflow/external network');await ctx.close();
 }
 const exhausted=await b.newContext({viewport:{width:1280,height:850},reducedMotion:'reduce'}),pe=await exhausted.newPage();
 await exhausted.addInitScript(()=>{Date.now=()=>Date.parse('2026-12-25T17:18:24.945Z')+6000*86400000;});
 await useV3Snapshot(pe);await pe.goto(url);await pe.waitForSelector('html[data-ready=true]');
 for(const key of ['gas','heat']){assert.equal(await pe.locator('#'+key+'-bar').evaluate(el=>el.value),0);}
 assert.match(await pe.locator('#geology-status').innerText(),/Оба запаса иссякли/);assert.equal(await pe.locator('#rate-volatiles').innerText(),'0');assert.equal(await pe.locator('#rate-heat').innerText(),'0');
 const totalEvents=await pe.locator('#entries li').count();await pe.locator('#entries .journal-older summary').click();assert.match(await pe.locator('#entries').innerText(),/Глубинное тепло иссякло/);assert.match(await pe.locator('#entries').innerText(),/Дегазация прекратилась/);
 await pe.locator('#origin').click();assert.equal(await pe.locator('#gas-bar').evaluate(el=>el.value),260);
 assert.equal(await pe.locator('#entries li').count(),totalEvents);assert.equal(await pe.locator('#entries li[data-position=selected]').getAttribute('data-journal-key'),'genesis');await exhausted.close();
 console.log('PASS depleted reserves and journal rewind (legacy v3 scenario)');
 }
 if(process.env.MARS_DOCK_ONLY!=='1'&&process.env.MARS_RENDER_REGRESSION_ONLY!=='1'){
  if(process.env.MARS_V5_ONLY!=='1')await testV4(b,origin,url);
  if(process.env.MARS_UNIFIED_ONLY!=='1')await testV5(b,origin,url);
  await testV5(b,origin,url,true);
 }
 }finally{if(b)await b.close();server.close();}})().catch(e=>{console.error(e);process.exitCode=1;});

