// Frozen VIII golden scenario on the current production UI; actual IX is verified separately.
// New ground section on production page, using only existing navigation. No extra physics or app hooks.
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict'),{chromium}=require('playwright');
const root=path.resolve(__dirname,'..'),types={'.html':'text/html','.js':'application/javascript','.css':'text/css','.json':'application/json','.jpg':'image/jpeg','.webp':'image/webp','.png':'image/png','.svg':'image/svg+xml','.bin':'application/octet-stream'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(!u.pathname.startsWith('/living-mars/'))return res.writeHead(404).end();
 const rel=u.pathname.slice('/living-mars/'.length)||'index.html',f=path.resolve(root,rel==='data/world.json'?'docs/research/frozen-v8/data/world.json':rel);if(!f.startsWith(root+path.sep)||!fs.existsSync(f)||!types[path.extname(f)])return res.writeHead(404).end();
 res.writeHead(200,{'Content-Type':types[path.extname(f)],'Cache-Control':'no-store'});fs.createReadStream(f).pipe(res);});
let browser;
(async()=>{
  await new Promise(r=>server.listen(0,'127.0.0.1',r));
  const spec=JSON.parse(fs.readFileSync(path.join(root,'docs/research/frozen-v8/data/world.json'))),v7=spec.chapters[0].engine==='climate-v7',v8=spec.chapters[0].engine==='climate-v8',epoch=Date.parse(spec.epoch),day=86400000,t0=epoch+70.25*day/30;
  const expected=v8?{mass:'1,23 кг',space:'969 г',mm:'3,08 мм',valles:'624 г',before:66.5,full:67,out:'71,9 г'}:v7?{mass:'1,14 кг',space:'1,06 кг',mm:'2,86 мм',valles:'575 г',before:69.5,full:70,out:'5,83 г'}:{mass:'1,36 кг',space:'835 г',mm:'3,41 мм',valles:'688 г',before:64.5,full:65,out:'66,5 г'};
  const url='http://127.0.0.1:'+server.address().port+'/living-mars/';
  browser=await chromium.launch({executablePath:process.env.BROWSER_EXECUTABLE||undefined,headless:true,args:['--disable-dev-shm-usage']});
  let checks=0;
  for(const [width,height] of [[1440,900],[390,844],[320,740]]){
    const page=await browser.newPage({viewport:{width,height},reducedMotion:'reduce'}),errors=[];
    page.on('pageerror',err=>errors.push(String(err)));
    await page.addInitScript(ts=>{Date.now=()=>ts;},t0);await page.goto(url);await page.waitForSelector('html[data-ready=true]');
    const id=s=>page.locator('#'+s),t=s=>id(s).textContent(),selector=s=>page.locator(s);
    const eq=(x,y,n='')=>{assert.equal(x,y,n);checks++;},ok=(x,n)=>{assert.ok(x,n);checks++;};
    const seek=async(age,range='archive-range')=>{
      const sec=Math.round(age*86400);await id(range).evaluate((n,s)=>{n.value=String(s);n.dispatchEvent(new Event('input',{bubbles:true}));},sec);
      await page.waitForFunction(([e,n])=>Number(document.getElementById('archive-time').dataset.modelMs)===e+n*1000,[epoch,sec]);};
    const site=async n=>selector('#hydro-sites [data-region="'+n+'"]').click();
    const state=()=>id('ground-diagram').getAttribute('data-water');
    const pore=()=>page.locator('#ground-diagram .depth-has-pore').evaluate(e=>getComputedStyle(e).visibility);
    const surface=()=>page.locator('#ground-diagram .depth-has-open').evaluate(e=>getComputedStyle(e).visibility);
    const doScroll=()=>id('ground-slice').scrollIntoViewIfNeeded();
    await site(1);await seek(0);eq(await t('depth-site'),'Равнина Эллада');eq(await state(),'ice');eq(await t('depth-ice'),'24 кг');eq(await t('depth-vapor'),'0 г');eq(await pore(),'hidden');eq(await surface(),'hidden');
    const header=await t('depth-date');eq(header,'День 1 · архив');eq(await id('depth-probe').inputValue(),'10');
    eq(await t('depth-pct-diurnal'),'5 %');eq(await t('depth-pct-annual'),'88,6 %');
    await seek(v8?41:43);eq(await state(),'ice-vapor');eq(await t('depth-inside'),'0 г');eq(await pore(),'hidden');eq(await t('depth-vapor'),v8?'8,55 г':'8,28 г');
    await seek(57.1163385);eq(await t('depth-inside'),expected.mass);eq(await t('depth-outside'),'0 г');eq(await pore(),'visible');eq(await surface(),'hidden');
    ok((await t('depth-threshold')).includes(expected.space),'Hellas finite outstanding capacity');
    const geometry=selector('.depth-method>summary');await geometry.focus();await page.keyboard.press('Enter');ok(await selector('.depth-method').getAttribute('open')!==null,'method opened from keyboard');
    ok((await t('depth-geometry')).includes(expected.mm),'clearly conditional geometry');await page.keyboard.press('Enter');
    const snap=await id('archive-time').getAttribute('data-model-ms');await id('depth-probe').focus();
    await page.keyboard.press('Home');eq(await t('depth-pct-diurnal'),'100 %');eq(await t('depth-pct-annual'),'100 %');
    await page.keyboard.press('End');eq(await t('depth-pct-diurnal'),'< 0,1 %');eq(await t('depth-pct-annual'),'69,6 %');ok((await t('depth-extrapolation')).includes('не замер'),'deep extrapolation labelled');
    await page.keyboard.press('ArrowLeft');eq(await t('depth-probe-output'),'29 см');eq(await t('depth-inside'),expected.mass);eq(await id('archive-time').getAttribute('data-model-ms'),snap);
    await site(0);eq(await t('depth-inside'),expected.valles);eq(await t('depth-probe-output'),'29 см');eq(await pore(),'visible');
    await site(2);eq(await t('depth-inside'),'0 г');eq(await state(),'ice-vapor');eq(await pore(),'hidden');eq(await t('depth-ice'),'2 кг');
    await site(1);await seek(expected.before,'dock-range');eq(await state(),'pore');eq(await t('depth-outside'),'0 г');eq(await surface(),'hidden');
    await seek(expected.full,'dock-range');eq(await state(),'open');eq(await t('depth-outside'),expected.out);eq(await surface(),'visible');
    await page.locator('#comparison>summary').click();await id('compare-a-capture').click();await seek(0);eq(await state(),'ice');await id('compare-a-open').click();
    eq(await state(),'open');eq(await t('depth-outside'),expected.out);
    await id('archive-now').click();eq(await t('depth-date'),'День 71 · сейчас');eq(await state(),'open');
    await seek(57.1163385);await doScroll();
    await id('depth-probe').evaluate(n=>{n.value='10';n.dispatchEvent(new Event('input',{bubbles:true}));});
    const rects=await page.evaluate(()=>{const box=s=>document.querySelector(s).getBoundingClientRect().toJSON();return {root:box('#ground-slice'),left:box('.depth-ledger'),right:box('.depth-thermal'),overflow:document.documentElement.scrollWidth>innerWidth+1};});
    eq(rects.overflow,false);ok(rects.root.x>=0&&rects.root.right<=width+.5,'section in frame');
    if(width>750){ok(Math.abs(rects.left.y-rects.right.y)<2,'side by side');}
    else {ok(rects.right.y>=rects.left.bottom-1,'mobile stacks');ok(rects.root.width>240,'no tiny mobile copy');}
    if(process.env.GROUND_SCREEN_DIR){fs.mkdirSync(process.env.GROUND_SCREEN_DIR,{recursive:true});await id('ground-slice').screenshot({path:path.join(process.env.GROUND_SCREEN_DIR,'src-ground-'+width+'.png')});}
    eq(errors.length,0,'no uncaught page errors');await page.close();
  }
  console.log('Ground section: '+checks+' browser checks; 1440/390/320, selected fractional stocks, visual states, keyboard, archive/sticky/compare/live, independent wave probe.');
})().catch(err=>{console.error(err);process.exitCode=1;}).finally(async()=>{await browser?.close();server.close();});
