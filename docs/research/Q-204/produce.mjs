/** Q204 offline rollup builder. Only exact published cursors, same locked canonical runtime. */
import fs from 'node:fs'; import path from 'node:path'; import {createHash} from 'node:crypto';
import {createServer} from 'node:http'; import {createRequire} from 'node:module';
import {gzipSync} from 'node:zlib'; import {fileURLToPath,pathToFileURL} from 'node:url';
import {identity as engineIdentity,sha} from '../../../scripts/produce-checkpoints.mjs';
import {loadPrevious} from '../Q-196/producer.mjs';
const require=createRequire(import.meta.url), root=fileURLToPath(new URL('../../../',import.meta.url));
const day=86400000, max=768*1024, must=(x,m)=>{if(!x)throw Error(m)}, same=(a,b)=>JSON.stringify(a)===JSON.stringify(b), json=x=>Buffer.from(JSON.stringify(x)+'\n');
// Closed graph for the exact canonical readers. All source hashes recorded.
function graph(files){const found=new Map();function visit(f){if(found.has(f))return;must(/^src\/[A-Za-z0-9-]+\.js$/.test(f),'unknown module');const b=fs.readFileSync(path.join(root,f));found.set(f,b);for(const m of b.toString().matchAll(/from ['"]\.\/([^'"?]+)['"]/g))visit(path.posix.join(path.posix.dirname(f),m[1]));}for(const f of files)visit(f);return found;}
export async function produce(fixture,out,exe=process.env.BROWSER_EXECUTABLE,rawDir=null){
 const t0=performance.now(), runtime=JSON.parse(fs.readFileSync(path.join(root,'.github/checkpoints/runtime.json')));must(process.versions.node===runtime.node&&require('playwright/package.json').version===runtime.playwright&&exe,'locked producer runtime required');
 const x=await engineIdentity(root), files=graph(['src/world.js','src/checkpoint-schema.js','src/surface-observer.js','src/observation-window.js','src/observation-window-view.js']);
 const allowed=new Map([...files].map(([f,b])=>['/'+f,b]));const html=fs.readFileSync(path.join(root,'index.html'),'utf8').replace(/<script\b[^>]*>[\s\S]*?<\/script>/gi,'');
 const server=createServer((req,res)=>{if(req.method!=='GET')return res.writeHead(405).end();if(req.url==='/')return res.writeHead(200,{'Content-Type':'text/html'}).end(html);const b=allowed.get(req.url);if(!b)return res.writeHead(404).end();res.writeHead(200,{'Content-Type':'text/javascript'}).end(b)});
 let browser;try{
  await new Promise((ok,fail)=>{server.once('error',fail);server.listen(0,'127.0.0.1',ok)});browser=await require('playwright').chromium.launch({executablePath:exe,headless:true});must(browser.version()===runtime.chrome,'Chrome version mismatch');
  const page=await browser.newPage(), base='http://127.0.0.1:'+server.address().port;await page.route('**/*',r=>r.request().url()===base+'/'||allowed.has(r.request().url().slice(base.length))&&r.request().url().startsWith(base+'/')?r.continue():r.abort());await page.goto(base+'/');
  const fingerprint=await page.evaluate(async({spec,policy})=>{
   const {createWorld,DAY,SITES}=await import('/src/world.js'),{mathFingerprintInput}=await import('/src/checkpoint-schema.js'),{createObservationClock}=await import('/src/observation-clock.js'),{createSurfaceHistory,chartGeometry,installSurfaceObserver}=await import('/src/surface-observer.js'),{createIntervalObserver}=await import('/src/observation-window.js'),{installInterval}=await import('/src/observation-window-view.js');
   // Caching merely reuses exact immutable values, with fresh genesis source. Never approximate time.
   const w=createWorld(spec),cache=new Map(),anchors=new Map(),restored=new Map(),preserved=new Map();let anchored=false,last=0,forecast=null,restores=0,preservedHits=0;
   // Optional production continuation: daily raw states already independently
   // checked. Restore just the day containing a requested sample; never replay
   // elapsed history. The bounded future reserve may advance from the latest tip.
   function anchorWorld(t){const d=Math.floor((t-w.epoch)/DAY);needDay(d);
     if(d>last){if(!forecast)forecast=createWorld(spec,{checkpoint:anchors.get(last)});return forecast}
     if(restored.has(d)){const v=restored.get(d);restored.delete(d);restored.set(d,v);return v}
     const cp=anchors.get(d);if(!cp)throw Error('missing authenticated daily anchor');
     const v=createWorld(spec,{checkpoint:cp});restores++;restored.set(d,v);if(restored.size>64)restored.delete(restored.keys().next().value);return v
   }
   function needDay(d){if(!Number.isSafeInteger(d)||d<0)throw Error('invalid anchored day')}
   function installAnchors(cps){if(anchored||!cps.length||cps.some((p,i)=>p.day!==i))throw Error('incomplete daily anchors');
    for(const cp of cps)anchors.set(cp.day,cp);last=cps.length-1;anchored=true}
   function installPreserved(rows){if(!anchored)throw Error('anchors required first');for(const r of rows){if(preserved.has(r.modelMs))throw Error('duplicate reused sample');preserved.set(r.modelMs,r.s)}}
   const world={epoch:w.epoch,sample(t){if(preserved.has(t)){preservedHits++;return preserved.get(t)}if(cache.has(t))return cache.get(t);const s=(anchored?anchorWorld(t):w).sample(t);cache.set(t,s);if(cache.size>200)cache.delete(cache.keys().next().value);return s;}};
   const clock=createObservationClock(world.epoch,policy),surface=createSurfaceHistory(world),interval=createIntervalObserver(world,clock);
   window.q204={world,w,clock,DAY,SITES,surface,interval,chartGeometry,installSurfaceObserver,installInterval,installAnchors,installPreserved,anchorStats:()=>({anchored,restores,last,preserved:preserved.size,preservedHits})};return mathFingerprintInput(spec);
  },{spec:x.spec,policy:JSON.parse(fs.readFileSync(path.join(root,'data/observation-clock.json')))});
  x.binding.mathSha256=sha(Buffer.from(fingerprint)); x.runtime={};x.identity={worldId:x.spec.worldId,historyRevision:x.spec.historyRevision,epoch:x.spec.epoch,clockId:x.clock.id,worldSha256:x.binding.worldSha256,clockSha256:x.binding.clockSha256,engineSha256:x.binding.engineSha256,mathSha256:x.binding.mathSha256};x.identitySha256=sha(Buffer.from(JSON.stringify(x.identity)));x.producerRuntime='Chromium '+browser.version();x.clockPolicy=JSON.parse(fs.readFileSync(path.join(root,'data/observation-clock.json')));
  const previous=loadPrevious(fixture,x), m=previous.m, manifestBytes=fs.readFileSync(path.join(fixture,'manifest.json')), snapshotManifestSha256=sha(manifestBytes);must(same(JSON.parse(manifestBytes),m),'base changed during validation');
  if(rawDir){
   const proof=JSON.parse(fs.readFileSync(path.join(rawDir,'proof.json'))),ib=fs.readFileSync(path.join(rawDir,'index.json')),idx=JSON.parse(ib);
   must(proof.manifestSha256===sha(ib)&&proof.presentationManifestSha256===snapshotManifestSha256&&proof.generatedUtc===m.generatedUtc&&proof.lastCompletedDay===idx.lastCompletedDay,'anchor proof/manifest pin');
   must(Array.isArray(proof.history)&&proof.history.length===idx.lastCompletedDay+1,'anchor history complete');
   const cps=proof.history.map((d,i)=>{must(d.day===i&&/^[a-f0-9]{64}$/.test(d.sha256)&&d.href==='shards/'+i+'-'+d.sha256+'.json'&&Number.isInteger(d.bytes)&&d.bytes>0&&d.bytes<=65536,'anchor descriptor');const b=fs.readFileSync(path.join(rawDir,d.href));must(b.length===d.bytes&&sha(b)===d.sha256,'anchor digest');const cp=JSON.parse(b);must(cp.day===i,'anchor payload');return cp});
   await page.evaluate(cps=>window.q204.installAnchors(cps),cps);
   const times=proof.reusedPresentationModelMs;
   must(proof.mode==='warm-suffix-daily'&&Array.isArray(times)&&times.length>0&&times.every((t,i)=>Number.isSafeInteger(t)&&(i===0||t>times[i-1])&&previous.byModel.has(t)),'authenticated preserved sample coordinates');
   for(let i=0;i<times.length;i+=64){const rows=times.slice(i,i+64).map(t=>previous.byModel.get(t));await page.evaluate(rows=>window.q204.installPreserved(rows),rows)}

  }
  // Independently validate canonical checkpoints in the locked runtime as well.
  await page.evaluate(async cps=>{const{createWorld}=await import('/src/world.js');for(const cp of cps)createWorld(JSON.parse(cp.worldKey),{checkpoint:cp});},previous.cps);
  const records=[...previous.byModel.values()].sort((a,b)=>a.modelMs-b.modelMs), groups=[], rows=[];let checks=0;
  for(let i=0;i<records.length;i+=8){const points=records.slice(i,i+8).map(({modelMs,utcMs})=>({modelMs,utcMs}));const batch=await page.evaluate(points=>{
   const q=window.q204,{world,clock,DAY,SITES,surface,interval}=q,e=world.epoch,need=(x,m)=>{if(!x)throw Error(m)};let checks=0;const ck=(x,m)=>{need(x,m);checks++};const eq=(a,b,m)=>ck(JSON.stringify(a)===JSON.stringify(b),m);
   return points.map(({modelMs,utcMs})=>{
    const s=world.sample(modelMs),windows={};for(const span of [7,30])windows[span]=SITES.map((site,index)=>surface(modelMs,s,index,span));
    const r=interval(modelMs,utcMs,{detail:true,selectedSnapshot:s,live:false});
    // Independent shape, identity and endpoint/phase/ledger checks directly on canonical samples.
    ck(r.end===modelMs&&r.utcEnd===utcMs,'exact interval end');ck(r.start>=e&&r.start<=r.end&&r.realMs<=DAY,'elapsed interval bound');
    if(!clock.rateAtModel(r.start)||!clock.rateAtModel(r.end))throw Error('clock');
    const a=world.sample(r.start);eq(r.global,{temp:s.temp-a.temp,pressure:s.pressure-a.pressure,oxygen:s.oxygenMbar-a.oxygenMbar},'global endpoint differences');
    const times=[r.start];for(let n=e+(Math.floor((r.start-e)/DAY)+1)*DAY;n<r.end;n+=DAY)times.push(n);if(times.at(-1)!==r.end)times.push(r.end);
    if(r.modelMs){let gross=0,heat={source:0,greenhouse:0,relaxation:0}, partial=[];
     for(let i=1;i<times.length;i++){const t=times[i-1],len=times[i]-t,d=world.sample(t).daily;heat.source+=len/DAY*d.heat;heat.greenhouse+=len/DAY*d.greenhouse;heat.relaxation+=len/DAY*d.cooling;if(len===DAY&&(t-e)%DAY===0){gross++;partial.push(t);}}
     eq(r.heat,heat,'direct heat contributions');ck(r.water?.fullSteps===gross,'gross count');
     for(let j=0;j<SITES.length;j++){const c=r.water.columns[j];for(const k of ['ice','liquid','vapor']){const values=times.map(t=>world.sample(t).hydrology.sites[j][k]),p=c.phases[k];eq([p.start,p.end,p.min,p.max,p.maxAt],[values[0],values.at(-1),Math.min(...values),Math.max(...values),times[values.indexOf(Math.max(...values))]],'phase history/extrema');}for(const k of Object.keys(c.flows)){const sum=partial.reduce((acc,t)=>acc+world.sample(t).hydrology.sites[j].flows[k],0);ck(sum===c.flows[k],'full-day gross transfers');}}
    }
    for(const span of [7,30])for(let j=0;j<SITES.length;j++){
     const w=windows[span][j];const start=Math.max(e,modelMs-span*DAY);ck(w.start===start&&w.end===modelMs,'surface exact bounds');const pts=[start];for(let t=e+(Math.floor((start-e)/DAY)+1)*DAY;t<modelMs;t+=DAY)pts.push(t);if(pts.at(-1)!==modelMs)pts.push(modelMs);eq(w.rows.map(x=>x.ms),pts,'surface sample grid');
     for(const row of w.rows){const col=world.sample(row.ms).hydrology.sites[j],d=col.diagnostics,reading=row.reading;ck(reading&&reading.liquid===col.liquid&&reading.pore===d.poreRetainedKgM2&&reading.outside===d.exposedLiquidKgM2&&reading.coverage===d.coverage&&reading.areaCm2===d.coverage*10000,'surface stock and diagnostics');}
    }
    const output={modelMs,utcMs,s,windows,interval:r,checks};checks=0;return output;
   });
  },points);
  for(let j=0;j<batch.length;j++){const entry=batch[j], expected=records[i+j];must(same(entry.s,expected.s),'full sample mismatch '+entry.modelMs);checks+=entry.checks+1;delete entry.s;delete entry.checks;rows.push(entry);}}
  // Preserve descriptor-local grouping in independently hashed sidecar. Stable sorted chunks.
  for(let i=0;i<rows.length;i+=24)groups.push(rows.slice(i,i+24));
  must(!fs.existsSync(out),'fresh output directory');fs.mkdirSync(path.join(out,'chunks'),{recursive:true});let compressed=0,rawBytes=0,maxCompressed=0,maxRaw=0;
  const chunks=groups.map(group=>{const raw=json({schema:'living-mars-rollup-chunk-v1',identitySha256:x.identitySha256,rows:group});must(raw.length<=max,'raw budget');const b=gzipSync(raw,{level:9,mtime:0});must(b.length<=max,'compressed budget');const h=sha(b),href='chunks/'+h+'.json.gz';fs.writeFileSync(path.join(out,href),b,{flag:'wx'});compressed+=b.length;rawBytes+=raw.length;maxCompressed=Math.max(maxCompressed,b.length);maxRaw=Math.max(maxRaw,raw.length);return {href,sha256:h,rawSha256:sha(raw),bytes:b.length,rawBytes:raw.length,count:group.length,startModelMs:group[0].modelMs,endModelMs:group.at(-1).modelMs};});
  const manifest={schema:'living-mars-rollups-v1',identitySha256:x.identitySha256,snapshotManifestSha256,producerRuntime:x.producerRuntime,sourceFiles:[...files].sort(([a],[b])=>a.localeCompare(b)).map(([f,b])=>[f,sha(b)]),coverage:m.coverage,count:rows.length,chunks};const mb=json(manifest);must(mb.length<=max,'index budget');fs.writeFileSync(path.join(out,'manifest.json'),mb,{flag:'wx'});
  // Fresh canonical UI render oracle: invoke ORIGINAL presentation functions using canonical world,
  // no access to produced report. Capture labels and SVG for comparison with static overlay.
  const picks=[rows[0],rows[10],rows[Math.min(30,rows.length-1)],rows.find(r=>r.modelMs===x.epoch+68*day), rows.find(r=>r.utcMs===Date.parse(m.generatedUtc)),rows.at(-1)].filter(Boolean);
  const oracle=await page.evaluate(picks=>{
    const q=window.q204,{world,clock,DAY,SITES,installInterval,installSurfaceObserver}=q;const surf=installSurfaceObserver({world,seek:()=>{}}),iv=installInterval(world,clock);const origNow=Date.now;const get=id=>document.getElementById(id);get('interval').open=true;const observed=[];
    for(const p of picks){Date.now=()=>p.utcMs;const s=world.sample(p.modelMs);iv.sync(p.modelMs,s,'archive');const intervals=[];const surface=[];
      for(let j=0;j<3;j++){get('interval-site').value=String(j);get('interval-site').dispatchEvent(new Event('change'));const ids=['interval-status','interval-preview','interval-age','interval-air-net','interval-heat','interval-air-bal','interval-gases','interval-water-net','interval-water-range','interval-water-flow'];intervals.push({hidden:get('interval-readings').hidden,labels:Object.fromEntries(ids.map(id=>[id,get(id).textContent])),start:get('interval-start').dateTime,end:get('interval-end').dateTime});
       for(const span of [7,30]){surf.sync(s,SITES[j],j,{ms:p.modelMs,day:Math.floor((p.modelMs-world.epoch)/DAY),mode:'archive'});document.querySelector('[data-window="'+span+'"]').click();const ids=['surface-area','surface-share','surface-open-mass','surface-explain','surface-axis-top','surface-limit','surface-begin','surface-current','surface-span','surface-from','surface-to','surface-graph-desc'];surface.push({j,span,labels:Object.fromEntries(ids.map(id=>[id,get(id).textContent])),line:get('surface-line').getAttribute('d'),fill:get('surface-fill').getAttribute('d'),start:get('surface-band').dataset.start,end:get('surface-band').dataset.end});}}
      observed.push({modelMs:p.modelMs,utcMs:p.utcMs,intervals,surface});}
    Date.now=origNow;return observed;
  },picks.map(({modelMs,utcMs})=>({modelMs,utcMs})));
  return {checks,frames:rows.length,chunks:groups.length,compressedBytes:compressed,rawBytes,maxCompressed,maxRaw,manifestBytes:mb.length,manifestSha256:sha(mb),sourceManifestSha256:snapshotManifestSha256,browser:browser.version(),anchorStats:await page.evaluate(()=>window.q204.anchorStats()),elapsedMs:performance.now()-t0,oracle};
 }finally{await browser?.close();if(server.listening)await new Promise(r=>server.close(r));}
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url){const [fixture,out,proof,rawDir]=process.argv.slice(2);must(fixture&&out&&proof,'Usage produce.mjs FIXTURE OUTPUT PROOF');const result=await produce(fixture,out,process.env.BROWSER_EXECUTABLE,rawDir);fs.writeFileSync(proof,JSON.stringify(result,null,2)+'\n');console.log(JSON.stringify({...result,oracle:result.oracle.length},null,2));}
