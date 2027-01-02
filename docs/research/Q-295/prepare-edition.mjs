/** Build isolated Q295 immutable edition from the exact published Q286
 * renderer and CSS. Pool URLs independent of release directory; no assets
 * duplicated between editions. */
import fs from 'node:fs'; import path from 'node:path'; import {createHash} from 'node:crypto'; import {gunzipSync} from 'node:zlib'; import {execFileSync} from 'node:child_process';
const [root,transportDir,site,esbuild]=process.argv.slice(2).map(p=>path.resolve(p)),old=path.join(root,'docs/research/Q-286/demo'),out=path.join(site,'docs/research/Q-295'),pool=path.join(out,'pool'),T=JSON.parse(fs.readFileSync(transportDir+'/transport.json'));
const need=(x,m)=>{if(!x)throw Error(m)},sha=b=>createHash('sha256').update(b).digest('hex');
need(T.poolSchema==='living-mars-shared-pool-v1','normalized pool only');fs.mkdirSync(out,{recursive:true});const dst=fs.mkdtempSync(out+'/build-');
try{
 fs.cpSync(old,dst,{recursive:true,filter:s=>!s.endsWith('.bin')&&!s.endsWith('/bundle-pin.mjs')});
 for(const p of [T.boot,...T.shards,...T.groups]){const b=fs.readFileSync(pool+'/'+p.file);need(b.length===p.bytes&&sha(b)===p.sha256,'pool payload')}
 const boot=JSON.parse(gunzipSync(fs.readFileSync(pool+'/'+T.boot.file))),src=dst+'/src/', sub=(p,a,b)=>{const s=fs.readFileSync(p,'utf8');need(s.split(a).length===2,'unique patch '+p+' '+a.slice(0,40));fs.writeFileSync(p,s.replace(a,b))};
 const baseCss=fs.readFileSync(old+'/style.css');need(fs.readFileSync(dst+'/style.css').equals(baseCss),'published Q293 CSS exact');
 // Pool URLs are identical for both editions, include content hashes, and
 // undergo the existing strict same-origin/length/digest validation.
 sub(src+'history-worker.mjs',"new URL('../'+p.file,import.meta.url)","new URL('../../pool/'+p.file,import.meta.url)");
 // A new daily edition may be opened after HTTP max-age. Store only exact
 // verified public pool bytes in bounded best-effort CacheStorage. Revalidate
 // cached bytes on every decode, falling back to HTTP if storage is unavailable.
 sub(src+'history-worker.mjs','async function fetchFile(p){',`let cacheHits=0,cacheBytes=0,networkRequests=0,networkBytes=0,cacheWrites=0,cacheRejected=0;
 const durablePool=typeof caches==='undefined'?Promise.resolve(null):caches.open('living-mars-observation-pool-q295-v1').catch(()=>null);
 async function cachedPacket(url,p){try{const c=await durablePool;if(!c)return null;const hit=await c.match(url);if(!hit)return null;try{const bytes=await exactStream(hit.body,p.bytes);need(await sha(bytes)===p.sha256,'cached pool SHA');cacheHits++;cacheBytes+=bytes.length;return bytes}catch{cacheRejected++;await c.delete(url);return null}}catch{return null}}
 async function cachePacket(url,b){try{const c=await durablePool;if(!c)return;await c.put(url,new Response(b,{headers:{'Content-Type':'application/octet-stream','Content-Length':String(b.length)}}));cacheWrites++;const keys=await c.keys();if(keys.length>1024)for(const k of keys.slice(0,keys.length-1024))await c.delete(k)}catch{}}
 async function fetchFile(p){`);
 sub(src+'history-worker.mjs',"requests++;const r=await fetch(url,","requests++;const hit=await cachedPacket(url,p);if(hit){received+=hit.length;return exactStream(new Blob([hit]).stream().pipeThrough(new DecompressionStream('gzip')),p.rawBytes)}networkRequests++;const r=await fetch(url,");
 sub(src+'history-worker.mjs',"received+=b.length;return exactStream(new Blob([b])","received+=b.length;networkBytes+=b.length;await cachePacket(url,b);return exactStream(new Blob([b])");
 sub(src+'history-worker.mjs',"function stats(){return {requests,received,rows:","function stats(){return {requests,received,cacheHits,cacheBytes,networkRequests,networkBytes,cacheWrites,cacheRejected,rows:");
 sub(src+'history-worker.mjs',"x.schema==='living-mars-independent-chunk-v1'&&x.slot===p.index","x.schema==='living-mars-shared-group-v1'&&x.slot===p.packetSlot&&Array.isArray(x.shapes)");
 sub(src+'history-worker.mjs','n[0]<boot.shapes.length','n[0]<x.shapes.length');
 sub(src+'history-worker.mjs','function read(nodes,id,memo){','function read(nodes,id,memo,shapes){');
 sub(src+'history-worker.mjs','read(nodes,x[0],memo)','read(nodes,x[0],memo,shapes)');
 sub(src+'history-worker.mjs','const s=boot.shapes[a[0]]','const s=shapes[a[0]]');
 sub(src+'history-worker.mjs','s:read(g.nodes,f[2],m),interval:read(g.nodes,f[3],m),windows:expandWindows(read(g.nodes,f[4],m),p)','s:read(g.nodes,f[2],m,g.shapes),interval:read(g.nodes,f[3],m,g.shapes),windows:expandWindows(read(g.nodes,f[4],m,g.shapes),p)');
 sub(src+'resource-cache.mjs','Q-286\\/demo','Q-295\\/ed-[a-f0-9]{64}'); // same exact root guard, only release route
 sub(src+'bundle-reader.mjs','return {meta,select,cursor,availableStart,preload,async exact(ms,utc){',"return {meta,select,cursor,availableStart,preload,async exactRow(ms,utc){need(utc<=cutoff(),'record after present');if(ms===b.genesis.modelMs&&utc===b.genesis.utcMs)return b.genesis;need(utc>=residentStart().utcMs,'row not yet resident');const r=await localRow(utc,false);need(r.modelMs===ms&&r.utcMs===utc,'exact archive row unavailable');return r},async exact(ms,utc){");
 sub(src+'static-adapter.js','exact:reader.exact,preload:','exact:reader.exact,exactRow:reader.exactRow,preload:');
 sub(src+'app.js',"document.documentElement.dataset.ready='true';$('q281-map-status').hidden=true;reader.preload();",`document.documentElement.dataset.ready='true';$('q281-map-status').hidden=true;reader.preload();
 window.q295SelectExact=async v=>{
   if(v.mode==='live')timeline.live(modelNow());
   else{await source.exact(v.modelMs,v.utcMs);timeline.seek(v.modelMs,modelNow())}
   const r=await showState(timeline.view(modelNow(),performance.now()));
   if(!r)throw Error('Verified frame not painted');
   const d=document.documentElement.dataset;
   if(v.mode!=='live'&&(+d.staticFrame!==v.modelMs||+d.staticUtc!==v.utcMs))throw Error('Selected frame changed');
   return {modelMs:+d.staticFrame,utcMs:+d.staticUtc,mode:d.staticMode};
 };`);
 fs.writeFileSync(src+'transport-pin.mjs','export const TRANSPORT=Object.freeze('+JSON.stringify(T)+');\n');
 for(const [entry,name] of [['app.js','app.bundle.js'],['history-worker.mjs','history-worker.bundle.js']]){execFileSync(esbuild,[src+entry,'--bundle','--format=esm','--target=es2022','--minify','--outfile='+src+name]);const p=dst+'/index.html',s=fs.readFileSync(p,'utf8'),re=new RegExp(name.replaceAll('.','\\.')+'\\?v=[a-f0-9]+','g');need(s.match(re)?.length===1,'cache bust '+name);fs.writeFileSync(p,s.replace(re,name+'?v='+sha(fs.readFileSync(src+name)).slice(0,12)))}
 function list(dir,prefix=''){let arr=[];for(const ent of fs.readdirSync(dir,{withFileTypes:true}).sort((a,b)=>a.name.localeCompare(b.name))){const f=dir+'/'+ent.name,rel=prefix+ent.name;need(!ent.isSymbolicLink(),'edition symlink');if(ent.isDirectory())arr.push(...list(f,rel+'/'));else{const b=fs.readFileSync(f);arr.push({path:rel,bytes:b.length,sha256:sha(b)})}}return arr}
 const files=list(dst),descriptor={schema:'living-mars-rollover-release-v1',identity:T.identity,sourceCommit:T.sourceCommit,generatedUtc:boot.meta.generatedUtc,coverage:boot.meta.coverage,projectedRowsSha256:T.projectedRowsSha256,transportSha256:sha(JSON.stringify(T)),cssSha256:sha(baseCss),files};const raw=Buffer.from(JSON.stringify(descriptor)),id=sha(raw),release='ed-'+id;fs.writeFileSync(dst+'/release.json',raw);fs.renameSync(dst,out+'/'+release);
 const pointer={schema:'living-mars-active-release-v1',release,descriptorSha256:id,identity:T.identity,generatedUtc:boot.meta.generatedUtc,end:T.end};
 fs.writeFileSync(transportDir+'/pointer.json',JSON.stringify(pointer,null,2));console.log(JSON.stringify({status:'PASS',pointer,files:files.length+1,bytes:files.reduce((n,f)=>n+f.bytes,raw.length),cssSha256:descriptor.cssSha256},null,2));
}catch(e){fs.rmSync(dst,{recursive:true,force:true});throw e}
