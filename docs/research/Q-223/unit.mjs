import assert from 'node:assert/strict';import {createHash} from 'node:crypto';import fs from 'node:fs';import path from 'node:path';import {pathToFileURL,fileURLToPath} from 'node:url';
const here=path.dirname(fileURLToPath(import.meta.url)),root=path.resolve(here,'../../..');
globalThis.window={};globalThis.location={origin:'https://test.invalid'};globalThis.document={baseURI:'https://test.invalid/living-mars/preview/lm09-full/releases/'+ 'a'.repeat(64)+'/index.html'};
const {createBlobPool,createAtlasCache,createScheduler,POOL_LIMITS}=await import('./resource-cache.mjs');
let checks=0;const eq=(a,b,m)=>{assert.deepEqual(a,b,m);checks++},ok=(a,m)=>{assert.ok(a,m);checks++};const nap=ms=>new Promise(r=>setTimeout(r,ms));
const base=globalThis.location.origin+'/living-mars/preview/lm09-full/shared-assets/'+ 'b'.repeat(64)+'/';
const urls=[];for(const dir of ['detail','detail-fine'])for(const n of fs.readdirSync(path.join(root,'assets',dir)).filter(x=>x.endsWith('.webp')).sort())urls.push(dir+'/'+n);eq(urls.length,40);
let transfers=0;const p=createBlobPool('globe',{pinFor:async u=>{const b=fs.readFileSync(path.join(root,'assets',u.slice(base.length)));return {bytes:b.length,sha256:createHash('sha256').update(b).digest('hex')}},fetcher:async u=>{transfers++;const rel=u.slice(base.length),b=fs.readFileSync(path.join(root,'assets',rel));return new Response(b,{headers:{'content-length':String(b.length),'content-type':'image/webp'}})}});
let expected=0;for(let i=0;i<urls.length;i+=2){const arr=await Promise.all(urls.slice(i,i+2).map(u=>p.get(base+u)));for(const [j,b] of arr.entries()){const raw=fs.readFileSync(path.join(root,'assets',urls[i+j]));eq(Buffer.from(await b.arrayBuffer()),raw);expected+=raw.length}}
for(const u of urls.slice().reverse())ok((await p.get(base+u)).size>0);eq(transfers,40);eq(p.stats().bytes,expected);eq(p.stats().entries,40);eq(p.stats().evictions,0);ok(expected<POOL_LIMITS.globe.bytes);
// Bounded small pool: active cancelled consumers do not trigger immediate refetch,
// queued stale consumers never start, and two independent waiters coalesce.
const names=['detail/0-0.webp','detail/0-1.webp','detail/0-2.webp','detail/0-3.webp','detail/1-0.webp'];let count=0,gates=[];
const f=createBlobPool('globe',{pinFor:async()=>null,limit:{bytes:12,entries:2,file:8,concurrency:1,queued:3},fetcher:async u=>{count++;await new Promise(r=>gates.push(r));return new Response(Uint8Array.of(1,2,3,4,5,6),{headers:{'content-length':'6'}})}});
const A=new AbortController(),B=new AbortController(),C=new AbortController();let a=f.get(base+names[0],A.signal).catch(e=>e.name),a2=f.get(base+names[0]),b=f.get(base+names[1],B.signal).catch(e=>e.name),c=f.get(base+names[2],C.signal);
A.abort();B.abort();await nap(5);eq(await a,'AbortError');eq(await b,'AbortError');eq(count,1);gates.shift()();eq((await a2).size,6);await nap(5);eq(count,2);gates.shift()();eq((await c).size,6);eq(f.stats().bytes,12);eq(f.stats().joined,1);eq(f.stats().abandoned,1);
const x=new AbortController(),d=f.get(base+names[3],x.signal).catch(e=>e.name);await nap(3);x.abort();eq(await d,'AbortError');const d2=f.get(base+names[3]);eq(count,3);gates.shift()();eq((await d2).size,6);eq(count,3);eq(f.stats().entries,2);eq(f.stats().evictions,1);ok(f.stats().peakBytes<=12&&f.stats().peakActive===1&&f.stats().peakIncoming<=8);
// Reject wrong origin/path, oversized declared body, and understated stream.
await assert.rejects(f.get('https://else.invalid/a.webp'));checks++;await assert.rejects(f.get(base+'regional-atlas/hellas-mola.webp'));checks++;
const too=createBlobPool('globe',{pinFor:async()=>null,limit:{bytes:16,entries:2,file:8,concurrency:1,queued:2},fetcher:async()=>new Response(new Uint8Array(9),{headers:{'content-length':'9'}})});await assert.rejects(too.get(base+names[0]));checks++;eq(too.stats().entries,0);eq(too.stats().bytes,0);
const lied=createBlobPool('globe',{pinFor:async()=>null,limit:{bytes:16,entries:2,file:8,concurrency:1,queued:2},fetcher:async()=>new Response(new Uint8Array(9),{headers:{'content-length':'4'}})});await assert.rejects(lied.get(base+names[0]));checks++;eq(lied.stats().entries,0);eq(lied.stats().incomingBytes,0);
let bad=true;const protectedPool=createBlobPool('globe',{pinFor:async()=>({bytes:6,sha256:createHash('sha256').update(Uint8Array.of(1,2,3,4,5,6)).digest('hex')}),limit:{bytes:16,entries:2,file:8,concurrency:1,queued:2},fetcher:async()=>new Response(bad?Uint8Array.of(6,5,4,3,2,1):Uint8Array.of(1,2,3,4,5,6),{headers:{'content-length':'6'}})});await assert.rejects(protectedPool.get(base+names[0]));checks++;eq(protectedPool.stats().entries,0);bad=false;eq((await protectedPool.get(base+names[0])).size,6);eq(protectedPool.stats().rejected,1);
// Atlas actual decoder ownership contract: never dispose current pinned entry,
// warm LRU bounded at 2; latest queued supersedes stale without decoding.
let disposed=[],loads=[];const ac=createAtlasCache({load:async(key)=>{loads.push(key);await nap(3);return {pic:{width:1024,height:1024,id:key},grid:new Int16Array(512*512)}},dispose:v=>disposed.push(v.pic.id)});
for(let i=0;i<6;i++)await ac.get('m'+i);eq(ac.stats().count,2);eq(ac.stats().closed,4);ok(!disposed.includes('m5'));eq(ac.stats().bytes,2*(1024*1024*4+512*512*2));
await nap(5);const rr=ac.get('r0'),r1=ac.get('r1').catch(e=>e.name),r2=ac.get('r2');eq(await r1,'AbortError');await rr;await r2;eq(loads.includes('r1'),false);eq(ac.stats().desired,'r2');ok(ac.stats().count<=2&&ac.stats().peak===2&&!disposed.includes('r2'));eq(ac.stats().abandoned,1);
const sched=createScheduler(2);let n=0,peak=0;await Promise.all(Array.from({length:10},()=>sched.run(async()=>{n++;peak=Math.max(peak,n);await nap(2);n--})));eq(peak,2);eq(sched.stats().peak,2);
// Exact tile-cache soft trim independently in the actual disposable patched
// module. New requested visible keys are never thrown away by trim.
let tileChecks=0;if(process.argv[2]){
 const m=await import(pathToFileURL(path.resolve(process.argv[2])).href);const loaded=[];let cache=m.createDetailCache({level:{tileSize:2,rows:2,columns:4},limit:6,concurrency:2,load:async i=>{loaded.push(i);return Uint8Array.of(i,i,i,i)}});const mask=(...ids)=>Uint32Array.from({length:8},(_,i)=>ids.includes(i)?1:0);
 async function wait(){for(let i=0;i<100&&cache.summary(mask()).inflight;i++)await nap(1)}
 cache.update(mask(0,1,2,3,4,5));await wait();eq(cache.summary(mask()).cached,6);cache.update(mask(4,5));cache.trimUnused(1);eq(cache.summary(mask(4,5)).cached,3);eq(cache.summary(mask(4,5)).ready,2);ok(cache.tiles[4]&&cache.tiles[5]);
 cache.update(mask(6,7));await wait();eq(cache.summary(mask(6,7)).ready,2);ok(cache.tiles[6]&&cache.tiles[7]);ok(cache.summary(mask()).cached<=3);cache.update(mask());cache.trimUnused(2);ok(cache.summary(mask()).cached<=2);tileChecks=7;
}
const report={status:'PASS',checks,tileChecks,actualGlobeCompressedBytes:expected,actualGlobeFiles:urls.length,globe:p.stats(),small:f.stats(),atlas:ac.stats(),scheduler:sched.stats()};console.log(JSON.stringify(report,null,2));
