import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {createHash} from 'node:crypto';
import {FINE_LEVEL,DETAIL_LEVEL,OVERVIEW_WIDTH,FINE_CACHE_LIMIT,FINE_INFLIGHT_LIMIT,
 equatorialPixelKm,sourcePixelKm,fineBlend,sampleDetailLevel,blendRelief,createDetailCache,createFineLoader,fineTileURL} from '../src/detail-lod.js';
import {renderExtent,MAX_ZOOM} from '../src/globe.js';
const close=(a,b,tol=1e-10)=>assert.ok(Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=tol,`${a} vs ${b}`);

test('tiled global 12K is a real 2x sampled atlas, with all source/provenance assets authenticated',()=>{
 const folder=new URL('../assets/detail-fine/',import.meta.url),m=JSON.parse(fs.readFileSync(new URL('manifest.json',folder)));
 assert.equal(m.schema,1);assert.equal(m.id,FINE_LEVEL.id);assert.equal(m.source.sha1,'47824122f0d0ddb38743d756ad0af60673cdd5a7');
 assert.deepEqual([m.source.width,m.source.height],[21339,10670]);
 assert(m.source.width>FINE_LEVEL.width&&m.source.height>FINE_LEVEL.height); // never upscale
 assert(m.source.copyright.includes('Public Domain'));
 for(const k of ['width','height','tileSize','columns','rows'])assert.equal(m.raster[k],FINE_LEVEL[k]);
 assert.equal(FINE_LEVEL.width,2*DETAIL_LEVEL.width);assert.equal(FINE_LEVEL.height,2*DETAIL_LEVEL.height);
 assert.equal(m.tiles.length,FINE_LEVEL.columns*FINE_LEVEL.rows);
 close(m.raster.equatorialKmPerPixel,equatorialPixelKm(FINE_LEVEL.width));
 assert.equal(MAX_ZOOM,12.8);
 const names=new Set();let bytes=0;
 for(const t of m.tiles){
  const id=t.row*FINE_LEVEL.columns+t.column;
  assert.equal(fineTileURL(id),'./assets/detail-fine/'+t.file);assert(!names.has(t.file));names.add(t.file);
  const a=fs.readFileSync(new URL(t.file,folder));bytes+=a.length;assert.equal(a.length,t.bytes);
  assert.equal(createHash('sha256').update(a).digest('hex'),t.sha256);
  assert.equal(a.toString('ascii',0,4),'RIFF');assert.equal(a.toString('ascii',8,12),'WEBP');
  // Generated tiles are simple lossy VP8 WebP; dimensions are in the frame header.
  assert.equal(a.toString('ascii',12,16),'VP8 ');
  assert.deepEqual([...a.subarray(23,26)],[0x9d,1,0x2a]);
  assert.equal(a.readUInt16LE(26)&0x3fff,FINE_LEVEL.tileSize);assert.equal(a.readUInt16LE(28)&0x3fff,FINE_LEVEL.tileSize);
 }
 assert.equal(bytes,m.totalTileBytes);assert(bytes<8_000_000&&bytes>2_000_000);
 close(sourcePixelKm('mdim-6k')/sourcePixelKm('mdim-12k'),2);
 close(sourcePixelKm('mixed'),sourcePixelKm('mdim-6k'));close(sourcePixelKm('overview'),equatorialPixelKm(OVERVIEW_WIDTH));
});

test('screen footprint LOD: no fine imagery at startup, smooth actual fine at reasonable magnification',()=>{
 const radius=(w,h,zoom,dpr=1,moving=false)=>Math.min(w*.447,h*.45)*zoom*renderExtent(w,h,dpr,zoom,moving).w/w;
 assert.equal(fineBlend(radius(1919,1079,1)),0);
 assert.equal(fineBlend(radius(703,488,1)),0);
 assert.equal(fineBlend(radius(1919,1079,6.4)),1);
 assert.equal(fineBlend(radius(703,488,6.4)),1);
 assert.equal(fineBlend(radius(390,844,12.8,2)),1);
 const texelsPerRad=DETAIL_LEVEL.width/(Math.PI*2);
 let prev=0;
 for(let a=.7;a<=1.5;a+=.01){const b=fineBlend(a*texelsPerRad);
  assert(b>=prev-1e-12&&b>=0&&b<=1);prev=b;
 }
 assert.equal(fineBlend(NaN),0);
 assert.equal(blendRelief(90,null,1),90);close(blendRelief(90,110,.25),95);
 close(blendRelief(90,110,1),110);
 assert.deepEqual(renderExtent(1919,1079,1,12.8),{w:1600,h:900});assert.deepEqual(renderExtent(1919,1079,1,12.8,true),{w:600,h:337});
});

function testGrid(){
 const level={width:8,height:4,tileSize:2,columns:4,rows:2};
 const tiles=Array.from({length:8},(_,id)=>Uint8Array.from({length:4},(_,i)=>
  (Math.floor(id/4)*2+Math.floor(i/2))*10+(id%4)*2+i%2));
 return {level,tiles};
}
test('fine sampling across tile boundaries, polar clamp and longitude seam uses one geographic origin',()=>{
 const {level,tiles}=testGrid(),need=new Uint32Array(8),read=(u,v)=>sampleDetailLevel(tiles,need,u,v,level);
 close(read(1.5/8,.5/4),6.5); // seam within first row
 close(read(2.5/8,1.5/4),17.5); // row seam
 close(read(1.5/8,1.5/4),16.5); // both row/column
 close(read(7.5/8,.5/4),8.5); // 7 -> 0 wrap
 close(read(-.5/8,.5/4),8.5);close(read(1+7.5/8,.5/4),8.5);
 close(read(2.5/8,1.5),32.5);close(read(2.5/8,-1),2.5);
 assert(need[0]>0&&need[1]>0&&need[3]>0&&need[4]>0&&need[5]>0);
});
test('not-yet-ready or failed neighboring fine imagery returns null; caller uses whole lower-level sample',()=>{
 const {level,tiles}=testGrid();
 let need=new Uint32Array(8);tiles[1]=null;
 assert.equal(sampleDetailLevel(tiles,need,1.75/8,.5/4,level),null);
 assert(need[0]>0&&need[1]>0);assert.equal(blendRelief(113,null,.99),113);
 need=new Uint32Array(8);tiles[3]=null;
 assert.equal(sampleDetailLevel(tiles,need,7.8/8,.5/4,level),null);
 assert(need[0]>0&&need[3]>0);
});
const flush=()=>new Promise(resolve=>setImmediate(resolve));
const mockLevel={width:12,height:2,tileSize:2,columns:6,rows:1};
const need=(...counts)=>Uint32Array.from([...counts,...Array(6-counts.length).fill(0)]);
function controllable(){
 const requests=[],jobs=new Map();
 const load=id=>new Promise((resolve,reject)=>{requests.push(id);jobs.set(id,{resolve,reject});});
 const resolve=id=>{jobs.get(id).resolve(Uint8Array.of(id,id,id,id));jobs.delete(id);};
 return {requests,jobs,load,resolve};
}
test('fine tiles are strictly lazy, concurrency capped, visible tiles protected and cache bounded under changing views',async()=>{
 const fake=controllable(),change=[],cache=createDetailCache({level:mockLevel,limit:2,concurrency:1,load:fake.load,onChange:()=>change.push(1)});
 cache.update(need());await flush();assert.deepEqual(fake.requests,[]);
 cache.update(need(10,9));await flush();assert.deepEqual(fake.requests,[0]);assert.equal(cache.summary(need(10,9)).inflight,1);
 fake.resolve(0);await flush();assert.deepEqual(fake.requests,[0,1]);fake.resolve(1);await flush();
 assert.deepEqual(cache.summary(need(10,9)),{requested:2,ready:2,loading:0,failed:0,limited:0,cached:2,inflight:0,bytes:8});
 cache.update(need(10,9));await flush();assert.deepEqual(fake.requests,[0,1]);
 cache.update(need(0,12,11));await flush();assert.deepEqual(fake.requests,[0,1,2]);fake.resolve(2);await flush();
 assert.equal(cache.tiles[0],null);assert(cache.tiles[1]&&cache.tiles[2]);assert.equal(cache.summary(need(0,12,11)).cached,2);
 // A wider footprint than the hard cap is an honest bounded partial view,
 // not an endless request/evict cycle.
 cache.update(need(0,12,11,1,1));await flush();const s=cache.summary(need(0,12,11,1,1));
 assert.equal(s.requested,4);assert.equal(s.ready,2);assert.equal(s.limited,2);assert.deepEqual(fake.requests,[0,1,2]);
 assert(change.length>=3);assert.equal(FINE_CACHE_LIMIT,16);assert.equal(FINE_INFLIGHT_LIMIT,2);
});
test('stale completions cannot displace current visible tiles; errors do not retry every animation frame',async()=>{
 const f=controllable(),c=createDetailCache({level:mockLevel,limit:2,concurrency:2,load:f.load});
 c.update(need(9,8));await flush();
 c.update(need(0,0,9,8));await flush();assert.deepEqual(f.requests,[0,1]);
 f.resolve(0);await flush();assert.deepEqual(f.requests,[0,1,2]);
 f.resolve(1);await flush();assert.deepEqual(f.requests,[0,1,2,3]);
 f.resolve(2);f.resolve(3);await flush();assert(c.tiles[2]&&c.tiles[3]);assert.equal(c.summary(need(0,0,9,8)).cached,2);
 c.update(need(0,0,9,0,8));await flush();f.jobs.get(4).reject(Error('missing tile'));await flush();
 const s=c.summary(need(0,0,9,0,8));assert.equal(s.ready,1);assert.equal(s.failed,1);
 c.update(need(0,0,9,0,8));await flush();assert.equal(f.requests.filter(id=>id===4).length,1);assert(c.tiles[2]);
 const loader=createFineLoader();assert.equal(loader.mode,'idle'); // worker not started on construction
});
