import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {createHash} from 'node:crypto';
import {ELYSIUM_CTX,contextPosition} from '../src/context-map.js';
import {IMPACT_SITE,FRACTURE_SITE} from '../src/impact.js';
import {CONTEXT_WIDTH_KM,CONTEXT_TILE_SIZE,CONTEXT_GUTTER,CONTEXT_MAX_ZOOM,CONTEXT_CACHE_LIMIT,CONTEXT_INFLIGHT_LIMIT,
 CONTEXT_LEVELS,contextTileAvailable,contextTileURL,clampCamera,contextViewport,contextMapPoint,contextScreenPoint,contextTransform,
 contextRequestedMetres,contextTilePlan,contextCoverage,createContextTileStore} from '../src/context-viewer.js';
const close=(a,b,tol=1e-10)=>assert.ok(Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=tol,`${a} vs ${b}`);
const view=(zoom,x=.5,y=.5)=>contextViewport({zoom,x,y},700,700);
const flush=()=>new Promise(resolve=>setImmediate(resolve));

test('CTX new observation pyramid uses documented true source windows and authenticated tiles, not global 6m',()=>{
 const folder=new URL('../assets/context/detail/',import.meta.url),m=JSON.parse(fs.readFileSync(new URL('manifest.json',folder)));
 assert.equal(m.schema,1);assert.equal(m.source.nativeMetres,6);assert(m.source.copyright.includes('Public domain'));
 assert.equal(m.projectedWidthMetres,CONTEXT_WIDTH_KM*1000);assert.equal(m.coreTileSize,CONTEXT_TILE_SIZE);assert.equal(m.gutter,CONTEXT_GUTTER);
 for(const k of ['west','east','south','north'])close(m.bounds[k],ELYSIUM_CTX[k],1e-10);
 assert.deepEqual(m.base,{file:'../elysium-ctx-48m.webp',pixelMetres:48,width:1024,height:1024,sha256:'2d0c5058f43d5015d3364519767096568894913dfcb27ed6329d3402866a7db8'});
 assert.deepEqual(m.rawWindows.map(w=>[w.size,w.transform[1],w.overview]),[[[4096,4096],12,'0'],[[2048,2048],6,'NONE'],[[2048,2048],6,'NONE']]);
 for(const w of m.rawWindows)assert.equal(w.validPixels,w.size[0]*w.size[1]);
 assert.equal(m.stretch.dnLow,-23766);assert.equal(m.stretch.dnHigh,-22151);
 let bytes=0;const actual=new Set();
 for(const t of m.tiles){
  assert(contextTileAvailable(t.metres,t.row,t.column));
  assert.equal(contextTileURL(t.metres,t.row,t.column),'./assets/context/detail/'+t.file);
  const a=fs.readFileSync(new URL(t.file,folder));bytes+=a.length;actual.add(t.file);
  assert.equal(a.length,t.bytes);assert.equal(createHash('sha256').update(a).digest('hex'),t.sha256);
  assert.equal(a.toString('ascii',0,4),'RIFF');assert.equal(a.toString('ascii',8,12),'WEBP');
  const chunk=a.toString('ascii',12,16),size=CONTEXT_TILE_SIZE+2*CONTEXT_GUTTER;
  if(chunk==='VP8L'){
   const v=a.readUInt32LE(21);assert.equal(a[20],0x2f);assert.equal((v&0x3fff)+1,size);assert.equal(((v>>>14)&0x3fff)+1,size);assert.equal(t.lossless,true);
  }else{
   assert.equal(chunk,'VP8 ');assert.equal(a.readUInt16LE(26)&0x3fff,size);assert.equal(a.readUInt16LE(28)&0x3fff,size);
  }
  assert.equal(t.width,size);assert.equal(t.height,size);
 }
 for(const l of CONTEXT_LEVELS.slice(1))for(let r=0;r<l.grid;r++)for(let c=0;c<l.grid;c++)
  assert.equal(actual.has(`${l.metres}/${r}-${c}.webp`),contextTileAvailable(l.metres,r,c));
 assert.equal(actual.size,28);assert.equal(bytes,m.totalTileBytes);assert(bytes<16_000_000);
 assert.equal(m.tiles.filter(t=>t.metres===6&&t.lossless).length,8);
});
test('north-up camera viewport and physical scale remain inside exact CTX edge bounds',()=>{
 assert.deepEqual(clampCamera({zoom:0,x:0,y:1}),{zoom:1,x:.5,y:.5});
 const base=view(1);close(base.viewportKm,49.152);close(base.kmPerCssPixel,49.152/700);
 const deep=view(CONTEXT_MAX_ZOOM,0,1);close(deep.viewportKm,3.84);close(deep.left,0);close(deep.bottom,1);
 for(const p of [IMPACT_SITE,FRACTURE_SITE]){
  const n=contextPosition(p),q=contextScreenPoint(p,base);
  close(q.x,n.x*700);close(q.y,n.y*700);assert(q.visible);
  const focused=view(8,n.x,n.y),m=contextScreenPoint(p,focused);close(m.x,350);close(m.y,350);
  close(focused.viewportKm,6.144);
 }
 const rectangular=contextViewport({zoom:2,x:.5,y:.5},900,600);
 close(rectangular.offsetX,150);close(rectangular.offsetY,0);close(rectangular.fit,600);
 const pt=contextMapPoint(rectangular,450,300);close(pt.x,.5);close(pt.y,.5);
});
test('wheel and pinch keep the geographic anchor fixed until a true map edge limits the camera',()=>{
 const a={zoom:2,x:.51,y:.49},old=view(a.zoom,a.x,a.y),p={x:390,y:330},q={x:405,y:315},geo=contextMapPoint(old,p.x,p.y);
 const b=contextTransform(a,700,700,4,p,q),next=view(b.zoom,b.x,b.y),after=contextMapPoint(next,q.x,q.y);
 close(after.x,geo.x);close(after.y,geo.y);
 const max=contextTransform({zoom:12.8,x:.5,y:.5},700,700,99,p,p);close(max.zoom,12.8);close(max.x,.5);close(max.y,.5);
 const edge=contextTransform({zoom:1,x:.5,y:.5},700,700,4,{x:0,y:0},{x:700,y:700});
 close(view(edge.zoom,edge.x,edge.y).left,0);close(view(edge.zoom,edge.x,edge.y).top,0);
});
test('device-aware LOD starts from the old observation, then actual 24/12/6 samples',()=>{
 assert.equal(contextRequestedMetres(1,1600),48);assert.equal(contextRequestedMetres(2,700),24);
 assert.equal(contextRequestedMetres(4,700),12);assert.equal(contextRequestedMetres(8,700),6);
 assert.equal(contextRequestedMetres(12.8,700),6);assert.equal(contextRequestedMetres(12.8,346),6);
 assert.equal(contextRequestedMetres(12.8,300),12); // no unnecessary dense data on a tiny raster
 assert.equal(contextRequestedMetres(1,0),48);
});
test('native six-metre coverage is exactly two limited windows; real larger fallbacks cover the rest',()=>{
 const all=view(1),allNative=contextCoverage(all,6,()=>true);close(allNative.availableCoverage,.125);close(allNative.coverage,.125);
 assert.equal(allNative.tier,'mixed');assert.equal(allNative.finestPixelMetres,6);assert.equal(allNative.sourcePixelMetres,12);
 for(const p of [IMPACT_SITE,FRACTURE_SITE]){
  const q=contextPosition(p),v=view(8,q.x,q.y),c=contextCoverage(v,6,()=>true);
  close(c.availableCoverage,1);close(c.coverage,1);assert.equal(c.tier,'6m');
  assert(contextTilePlan(v,6).every(t=>t.metres===6));
 }
 const center=view(12.8,.5,.5);const fallback=contextCoverage(center,6,()=>true);
 close(fallback.availableCoverage,0);close(fallback.coverage,0);assert.equal(fallback.tier,'12m');
 assert(contextTilePlan(center,6).every(t=>t.metres===12));
 const partial=view(8,.375,.375),c=contextCoverage(partial,6,()=>true);
 close(c.availableCoverage,.5);close(c.coverage,.5);assert.equal(c.tier,'mixed');
 const waits=contextCoverage(partial,6,()=>false);assert.equal(waits.tier,'48m');close(waits.coverage,0);
 const planned=contextTilePlan(partial,6);assert(planned.some(t=>t.metres===6)&&planned.some(t=>t.metres===12));
 const failed=contextTilePlan(partial,6,key=>key.startsWith('6/')?'error':'new');
 assert(failed.every(t=>t.metres===12));assert(failed.every(t=>t.url));
});
test('local tile store requests only the view, bounds in-flight/cache and cancels abandoned loads',async()=>{
 const jobs=new Map(),starts=[],closed=[];
 const store=createContextTileStore({limit:2,concurrency:1,load:(t,signal)=>new Promise(resolve=>{
  starts.push(t.key);jobs.set(t.key,{resolve,signal});
 })});
 const tile=key=>({key,url:'./'+key+'.webp'});
 function complete(key){const j=jobs.get(key);j.resolve({close(){closed.push(key);}});jobs.delete(key);}
 assert.equal(store.summary().cached,0);
 store.update([tile('a'),tile('b')]);await flush();assert.deepEqual(starts,['a']);
 store.update([tile('c'),tile('d')]);assert(jobs.get('a').signal.aborted);complete('a');await flush();
 assert(closed.includes('a'));assert.deepEqual(starts,['a','c']);complete('c');await flush();complete('d');await flush();
 assert.equal(store.summary([tile('c'),tile('d')]).ready,2);assert.equal(store.summary().cached,2);
 store.update([tile('d'),tile('e')]);await flush();complete('e');await flush();
 assert.equal(store.bitmap('c'),null);assert(closed.includes('c'));assert(store.bitmap('d')&&store.bitmap('e'));
 store.update([tile('f')]);await flush();store.close();assert(jobs.get('f').signal.aborted);complete('f');await flush();
 assert(closed.includes('f'));assert(closed.includes('d')&&closed.includes('e'));assert.equal(store.summary().cached,0);
 assert.equal(CONTEXT_CACHE_LIMIT,12);assert.equal(CONTEXT_INFLIGHT_LIMIT,2);
});
test('failed local tile is not retried on every view frame; reopening permits a new request',async()=>{
 let attempts=0;const store=createContextTileStore({load:async()=>{attempts++;throw Error('missing');}});
 const plan=[{key:'12/0-0',url:'./x'}];
 store.update(plan);await flush();assert.equal(store.status(plan[0].key),'error');
 store.update(plan);store.update(plan);await flush();assert.equal(attempts,1);
 assert.equal(store.summary(plan).failed,1);store.close();store.update(plan);await flush();assert.equal(attempts,2);store.close();
});

test('reset notifies the view when abandoned tile promises actually settle, including abort',async()=>{
 let finish,signal,store;const notifications=[],tile={key:'6/2-2',url:'./native.webp'};
 store=createContextTileStore({concurrency:1,load:(t,s)=>new Promise((resolve,reject)=>{
  signal=s;finish={resolve,reject};
 }),onChange:()=>notifications.push(store.summary().inflight)});
 store.update([tile]);await flush();assert.equal(store.summary().inflight,1);
 store.update([]);assert(signal.aborted);assert.equal(store.summary().inflight,1);
 let bitmapClosed=false;finish.resolve({close(){bitmapClosed=true;}});await flush();
 assert(bitmapClosed);assert.equal(store.summary().inflight,0);
 assert.deepEqual(notifications,[0]);assert.equal(store.summary().cached,0);
 store.update([tile]);await flush();store.update([]);assert(signal.aborted);
 finish.reject(new Error('aborted'));await flush();assert.deepEqual(notifications,[0,0]);
 assert.equal(store.summary().inflight,0);assert.equal(store.summary().cached,0);store.close();
});
