import fs from 'node:fs'; import path from 'node:path'; import {createHash} from 'node:crypto'; import {execFileSync} from 'node:child_process';
const [root,site,oldDir,esbuild]=process.argv.slice(2).map(p=>path.resolve(p));const p=JSON.parse(fs.readFileSync(oldDir+'/pointer.json')),base=site+'/docs/research/Q-295/'+p.release,dst=site+'/docs/research/Q-301/view',src=dst+'/src/',own=root+'/docs/research/Q-301';
const need=(v,m)=>{if(!v)throw Error(m)},sha=b=>createHash('sha256').update(b).digest('hex');fs.mkdirSync(dst,{recursive:true});fs.cpSync(base,dst,{recursive:true});
const sub=(file,a,b)=>{const s=fs.readFileSync(file,'utf8');need(s.split(a).length===2,'unique '+file+' '+a.slice(0,30));fs.writeFileSync(file,s.replace(a,b))};
// Initial worker is still the exact immutable Q295 edition, not a copied worker with wrong pool base.
const index=dst+'/index.html';const i=fs.readFileSync(index,'utf8');const w=i.match(/\.\/src\/history-worker\.bundle\.js\?v=[a-f0-9]+/g);need(w?.length===1,'initial worker');sub(index,w[0],'../../Q-295/'+p.release+'/'+w[0].slice(2));
sub(src+'resource-cache.mjs','Q-295\\/ed-[a-f0-9]{64}','Q-301\\/view');
sub(src+'bundle-reader.mjs','export async function openPrefix(){\n const b=await openBundle(),worker=window.q266Worker,meta=b.meta,frames=new Map(),genesis=b.genesis.s;',`export async function openPrefix(init=openBundle(),worker=window.q266Worker,active=()=>true){\n const b=await init,meta=b.meta,frames=new Map(),genesis=b.genesis.s;`);
sub(src+'bundle-reader.mjs','function notify(){document.documentElement','function notify(){if(!active())return;document.documentElement');
sub(src+'bundle-reader.mjs','return {meta,select,cursor,availableStart,preload,','return {meta,select,cursor,availableStart,preload,notify,close(){worker.terminate()},');
sub(src+'static-adapter.js','stats:reader.stats,cursor:reader.cursor,exact:reader.exact,exactRow:reader.exactRow,preload:reader.preload','stats:reader.stats,cursor:reader.cursor,exact:reader.exact,exactRow:reader.exactRow,preload:reader.preload');
// Bridge keeps one renderer; dynamic data callbacks use current reader.
sub(src+'app.js',"import {openBundle} from './bundle-reader.mjs';", "import {openBundle,openPrefix} from './bundle-reader.mjs';\nimport {installSwap} from './single-swap.mjs';");
sub(src+'app.js','let reader=await openStatic();','let reader=await openStatic();let activeWorker=window.q266Worker;');
sub(src+'app.js','availableStart:reader.availableStart,historyStats:reader.stats,','availableStart:()=>reader.availableStart(),historyStats:()=>reader.stats(),');
sub(src+'app.js',"document.documentElement.dataset.ready='true';$('q281-map-status').hidden=true;reader.preload();",`document.documentElement.dataset.ready='true';$('q281-map-status').hidden=true;reader.preload();
 window.q301ModelUtc=observationClock.firstUtc;
 installSwap({startPointer:${JSON.stringify(p)},getReader:()=>reader,getWorker:()=>activeWorker,openPrefix,
  selected:()=>lastView.v,comparison:()=>comparison.capture(),idle:()=>!pending&&!lastView.v.playing,
  commit(next,worker,snap,head){
   // All I/O and exact comparisons succeeded before synchronous commit. No await while painting.
   const old=reader,oldWorker=activeWorker,oldV=lastView.v,oldHead=journalHead,oldAt=journalAt;
   ++serial;pending=false;
   try{reader=next;activeWorker=worker;timeline.setCoverage(next.manifest.coverage.endModelMs);journalHead=head.s;journalAt=head.modelMs;if(oldV.mode==='live')timeline.live(modelNow());else timeline.seek(oldV.ms,modelNow());paintVerified(timeline.view(modelNow(),performance.now()),snap,snap.frame.utcMs);}
   catch(e){reader=old;activeWorker=oldWorker;timeline.setCoverage(old.manifest.coverage.endModelMs);journalHead=oldHead;journalAt=oldAt;if(oldV.mode==='live')timeline.live(modelNow());else timeline.seek(oldV.ms,modelNow());try{paintVerified(oldV,{status:oldV.mode==='live'&&old.cursor(Date.now(),true).expired?'after-coverage':'ready',frame:{modelMs:oldV.ms,utcMs:oldV.utcMs,s:old.world.sample(oldV.ms)}},oldV.utcMs)}catch{ $('planet').hidden=true;$('loading-shell').hidden=false;$('shell-loading').textContent='Не удалось восстановить проверенное представление. Перезагрузите страницу.';}throw e;}
   window.q266Resident=window.q264Resident=Object.freeze({stats:next.stats,cursor:next.cursor,exact:next.exact,exactRow:next.exactRow,preload:next.preload});oldWorker.terminate();
  },restore:()=>showState(),
 });`);
fs.copyFileSync(own+'/single-swap.mjs',src+'single-swap.mjs');
execFileSync(esbuild,[src+'app.js','--bundle','--format=esm','--target=es2022','--minify','--outfile='+src+'app.bundle.js']);
const a=fs.readFileSync(index,'utf8').match(/app\.bundle\.js\?v=[a-f0-9]+/g);need(a?.length===1,'app cache bust');sub(index,a[0],'app.bundle.js?v='+sha(fs.readFileSync(src+'app.bundle.js')).slice(0,12));
need(fs.readFileSync(dst+'/style.css').equals(fs.readFileSync(base+'/style.css')),'CSS exact'); console.log(JSON.stringify({status:'PASS',css:sha(fs.readFileSync(dst+'/style.css')),app:sha(fs.readFileSync(src+'app.bundle.js'))}));
