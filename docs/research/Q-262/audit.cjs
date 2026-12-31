/** Locked Chromium browser canonical IX oxygen audit. Serve immutable public
 * engine files + isolated counterfactual atmosphere module, never edit IX. */
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),crypto=require('node:crypto'),assert=require('node:assert/strict');
const root=path.resolve(__dirname,'../../..'),P=__dirname,rt=process.env.Q262_RUNTIME||'/tmp/q252-runtime';
const pw=require(path.join(rt,'node_modules/playwright')),browserExe=path.join(rt,'chrome-headless-shell-linux64/chrome-headless-shell');
const sha=x=>crypto.createHash('sha256').update(x).digest('hex'),read=p=>fs.readFileSync(path.join(root,p)),same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const spec=JSON.parse(read('data/world.json')),clockPolicy=JSON.parse(read('data/observation-clock.json')),index=JSON.parse(read('data/checkpoints/index.json')),lock=JSON.parse(read('.github/checkpoints/runtime.json'));
const observedUtc='2026-12-31T15:40:13.000Z',horizon=1000;
const modes={'canonical':null,'zero-mineral-uptake':['defaultOxidationFraction:.015','defaultOxidationFraction:0'],'half-rate':['defaultOxidationFraction:.015','defaultOxidationFraction:.0075'],'half-opening-capacity':['oxygenBindingCapacityMbarEq:.02','oxygenBindingCapacityMbarEq:.003041646880207827']};
const fileMap=new Map(index.engineFiles.map(([p,h])=>{const b=read(p);assert.equal(sha(b),h);return[p,b]}));
for(const p of ['src/checkpoint-schema.js','src/causes.js','src/water-basis.js'])fileMap.set(p,read(p));
assert.equal(sha(read('data/world.json')),index.worldSha256);assert.equal(sha(read('data/observation-clock.json')),index.clockSha256);assert.equal(sha(JSON.stringify(index.engineFiles)),index.engineSha256);
const changes={};
for(const [mode,patch]of Object.entries(modes)){
 if(!patch)continue;
 const old=fileMap.get('src/atmosphere.js').toString('utf8');assert.equal(old.split(patch[0]).length,2);const text=old.replace(...patch);
 changes[mode]={file:'src/atmosphere.js',from:patch[0],to:patch[1],sha256:sha(text),baseSha256:sha(old)};
}
const server=http.createServer((req,res)=>{
 if(req.method!=='GET'){res.writeHead(405).end();return}
 if(req.url==='/'){res.writeHead(200,{'Content-Type':'text/html'}).end('<!doctype html><meta charset="utf-8"><title>Q262 local audit</title>');return}
 const [empty,mode,...parts]=req.url.split('/'),rel=parts.join('/');
 if(!Object.hasOwn(modes,mode)||!fileMap.has(rel)){res.writeHead(404).end();return}
 let b=fileMap.get(rel);if(rel==='src/atmosphere.js'&&modes[mode])b=Buffer.from(b.toString('utf8').replace(...modes[mode]));
 res.writeHead(200,{'Content-Type':'application/javascript; charset=utf-8','Cache-Control':'no-store'});res.end(b);
});
function write(name,x){const b=Buffer.from(JSON.stringify(x)+'\n');assert(b.length<900000,name+' size '+b.length);fs.writeFileSync(path.join(P,name),b);return{file:name,bytes:b.length,sha256:sha(b)}}
(async()=>{let browser;
 try{
 await new Promise((ok,fail)=>{server.once('error',fail);server.listen(0,'127.0.0.1',ok)});
 assert.equal(process.versions.node,lock.node);assert.equal(require(path.join(rt,'node_modules/playwright/package.json')).version,lock.playwright);
 browser=await pw.chromium.launch({executablePath:browserExe,headless:true,args:['--no-sandbox','--disable-dev-shm-usage']});assert.equal(browser.version(),lock.chrome);
 const page=await browser.newPage();await page.goto('http://127.0.0.1:'+server.address().port+'/');
 const output=await page.evaluate(async({spec,clockPolicy,observedUtc,horizon,modes})=>{
  const keys=['co2','n2','ar','o2','co','other'],res=['air','deep','bound','escaped'],flow=['degassed','bound','escaped'],carry=['air','escaped'];
  const {createWorld,DAY}=await import('/canonical/src/world.js'),{resolvedAirStep}=await import('/canonical/src/airclimate.js'),{mathFingerprintInput}=await import('/canonical/src/checkpoint-schema.js');
  const {createObservationClock}=await import('/canonical/src/observation-clock.js'),{causeView}=await import('/canonical/src/causes.js');
  const w=createWorld(spec),epoch=w.epoch,clock=createObservationClock(epoch,clockPolicy),modelMs=clock.modelAtUtc(Date.parse(observedUtc)),age=(modelMs-epoch)/DAY,completed=Math.floor(age);
  const c=spec.chapters[0],initial=spec.geology,noise=(seed,day,i)=>{let n=Math.imul(seed+day*101+i*113,0x45d9f3b);n=Math.imul(n^(n>>>16),0x45d9f3b);return ((n^(n>>>16))>>>0)/4294967296;};
  const weather=d=>.88+.16*noise(spec.seed,d,4)+.04*Math.sin(d*.27);
  const eq=(x,y,n)=>{if(JSON.stringify(x)!==JSON.stringify(y))throw Error('canonical mismatch '+n)};
  const columns=['day','weather','pressure','temp','pO2','ppm','meanMolarMass','geologyGas','geologyHeat','gasActivity','heatActivity','o2PartialMixing','o2PartialBinding','o2PartialEscapeOther','phototrophy','grossDegasEq','grossBoundEq','grossEscapeEq',...res.flatMap(r=>keys.map(k=>r+'_'+k)),...flow.flatMap(r=>keys.map(k=>'flow_'+r+'_'+k)),...carry.flatMap(r=>keys.map(k=>'carry_'+r+'_'+k))];
  const rows=[];let old=null;
  for(let day=0;day<=horizon;day++){
    const cp=w.checkpoint(day).frame,st=cp.gasState;
    let a=null;if(day){
      a=resolvedAirStep(old,c,weather(day),initial);
      eq(a.gasState,cp.gasState,'gas '+day);eq(a.escapeCarry,cp.escapeCarry,'carry '+day);eq(a.oxygenMbar,cp.oxygenMbar,'oxygen '+day);eq(a.pressure,cp.pressure,'pressure '+day);eq(a.temp,cp.temp,'temperature '+day);
    }
    const mol=keys.reduce((s,k)=>s+st.air[k]/({co2:44.0095,n2:28.0134,ar:39.948,o2:31.9988,co:28.0101,other:40}[k]),0);
    rows.push([day,day?weather(day):null,cp.pressure,cp.temp,cp.oxygenMbar,1e6*cp.oxygenMbar/cp.pressure,cp.pressure/mol,cp.geology.gas,cp.geology.heat,a?.gasActivity??null,a?.heatActivity??null,a?.oxygenMixingDelta??0,-(a?.oxygenBindingPartial??0),-(a?.oxygenEscape??0),a?.phototrophy??0,a?.volatiles??0,a?.oxidation??0,a?.escape??0,...res.flatMap(r=>keys.map(k=>st[r][k])),...flow.flatMap(r=>keys.map(k=>a?.gasFlows[r][k]??0)),...carry.flatMap(r=>keys.map(k=>cp.escapeCarry?.[r][k]??0))]);
    old=cp;
  }
  const keyDays=[0,1,7,30,60,90,120,128,177,178,200,365,730,1000],sampleDays={};
  function simple(s){return {day:s.day,age:s.age,temp:s.temp,pressure:s.pressure,oxygenMbar:s.oxygenMbar,oxygenPct:s.oxygenPct,ppm:10000*s.oxygenPct,wet:s.wet,living:s.living,daily:s.daily,geology:s.geology,atmosphere:{state:s.atmosphere.state,diagnostics:s.atmosphere.diagnostics,flows:s.atmosphere.flows,escapeMethod:s.atmosphere.escapeMethod}}}
  for(const d of keyDays)sampleDays[d]=simple(w.sample(epoch+d*DAY));
  const now=w.sample(modelMs),dom=new Map(),fake={getElementById(id){if(!dom.has(id))dom.set(id,{textContent:'',dataset:{},parentElement:{dataset:{}},setAttribute(){}});return dom.get(id)}};
  causeView(now,0,fake);
  const ids=['oxygen-current','oxygen-stock','oxygen-reason','oxygen-formula-text','rate-oxygen','rate-oxygen-source','rate-oxygen-sink','rate-oxygen-escape','oxygen-escape-label','rate-oxygen-mixing','rate-oxygen-share','pressure-current','rate-pressure-loss','rate-pressure-escape','pressure-reason'];
  const ui=Object.fromEntries(ids.map(k=>[k,dom.get(k)?.textContent]));
  const fmt=(x,n)=>x.toLocaleString('ru-RU',{minimumFractionDigits:n,maximumFractionDigits:n}).replace('-','−');
  ui.mainOxygenPct=fmt(now.oxygenPct,4);ui.mainPressure=fmt(now.pressure,3);ui.mainTemperature=fmt(now.temp,2);
  const firstUIZero=rows.find(r=>fmt(r[5]/10000,4)==='0,0000')?.[0]??null;
  // Counterfactuals use actual same canonical browser engine except one isolated
  // atmosphere scalar each. No additional oxygen source or altered deep stock.
  const alternatives={};for(const mode of modes){
    if(mode==='canonical')continue;
    const {createWorld}=await import('/'+mode+'/src/world.js'),ww=createWorld(spec),aRows=[];
    const altKeys=['day','pressure','temp','pO2','ppm','airO2','boundO2','escapedO2','deepO2','deepTotal','wet','living'];
    for(let d=0;d<=horizon;d++){
      const b=ww.checkpoint(d).frame,st=b.gasState;
      aRows.push([d,b.pressure,b.temp,b.oxygenMbar,1e6*b.oxygenMbar/b.pressure,st.air.o2,st.bound.o2,st.escaped.o2,st.deep.o2,b.geology.gas,b.sites.reduce((s,x)=>s+x.water,0)/b.sites.length,b.sites.reduce((s,x)=>s+x.life,0)/b.sites.length]);
    }
    const a=ww.sample(modelMs);alternatives[mode]={columns:altKeys,rows:aRows,atObservation:{day:a.day,age:a.age,pressure:a.pressure,temp:a.temp,pO2:a.oxygenMbar,ppm:1e6*a.oxygenPct/100,airO2:a.atmosphere.state.air.o2,boundO2:a.atmosphere.state.bound.o2,living:a.living,wet:a.wet},keyDays:Object.fromEntries(keyDays.map(d=>[d,aRows[d]]))};
  }
  const genesis=w.checkpoint(0),cp177=w.checkpoint(177),cp178=w.checkpoint(178);
  return {mathFingerprint:mathFingerprintInput(spec),rows,columns,completed,age,modelMs,observedUtc,now:simple(now),ui,firstUIZero,sampleDays,alternatives,checkpoints:{genesis,cp177,cp178},canonicalReplayComparisons:horizon*5};
 },{spec,clockPolicy,observedUtc,horizon,modes:Object.keys(modes)});
 assert.equal(sha(output.mathFingerprint),index.mathSha256);assert.equal(output.completed,177);
 const actualGenesis=JSON.parse(read('data/checkpoints/'+index.shards.find(s=>s.day===0).href));assert(same(actualGenesis,output.checkpoints.genesis));
 const receipts=[];for(let i=0;i<output.rows.length;i+=200)receipts.push(write('canonical-'+String(i/200).padStart(2,'0')+'.json',{columns:output.columns,rows:output.rows.slice(i,i+200)}));
 const alts={};for(const [mode,a]of Object.entries(output.alternatives)){const r=write('alternative-'+mode+'.json',{columns:a.columns,rows:a.rows});alts[mode]={file:r,atObservation:a.atObservation,keyDays:a.keyDays,columns:a.columns};}
 const sample=write('samples.json',output.sampleDays),cp=write('checkpoints.json',output.checkpoints);
 const r=write('result.json',{status:'PASS exact canonical locked browser; alternatives research-only',publicHead:'ce3e89b6283cf180a3acc46c8a0f5cb7e79e5af5',localBase:'d4bac031da93b8a634d683678370a0eb8434a6aa',publicCanonicalDiffEmpty:true,worldSHA:index.worldSha256,clockSHA:index.clockSha256,engineSHA:index.engineSha256,engineFiles:index.engineFiles,mathSHA:index.mathSha256,browser:browser.version(),node:process.versions.node,playwright:lock.playwright,observationUtc:observedUtc,completedDay:output.completed,age:output.age,modelMs:output.modelMs,horizon,canonicalReplayComparisons:output.canonicalReplayComparisons,genesisShardExact:true,now:output.now,actualCauseView:output.ui,firstMainOxygenRoundedZeroDay:output.firstUIZero,canonicalFiles:receipts,sampleFile:sample,checkpointFile:cp,alternativeChanges:changes,alternatives:alts});
 console.log(r,output.age,output.completed,output.now.pressure,output.now.oxygenMbar,output.now.ppm,output.ui.mainOxygenPct,output.firstUIZero);
 }finally{if(browser)await browser.close();if(server.listening)await new Promise(r=>server.close(r));}
})().catch(e=>{console.error(e);process.exitCode=1});
