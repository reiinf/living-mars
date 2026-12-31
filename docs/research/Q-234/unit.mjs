import fs from 'node:fs';import path from 'node:path';import assert from 'node:assert/strict';import {pathToFileURL} from 'node:url';
const [base,cand]=process.argv.slice(2);let checks=0;const eq=(a,b,m)=>{assert.deepEqual(a,b,m);checks++};
function geometry(src){
 const t=fs.readFileSync(src,'utf8'),start=t.indexOf(" let shapeKey='';const allocation="),end=t.indexOf(' function canDraw()',start);assert.ok(start>=0&&end>start);
 return new Function('mw','mh',`const T=Math.PI*2,clamp=(v,a,b)=>Math.max(a,Math.min(b,v));let geom=null,buffer=null,geoKey='';const ctx={createImageData(w,h){return {width:w,height:h,data:new Uint8ClampedArray(w*h*4)}}};${t.slice(start,end)}
 return {geometry,read:()=>({geom,buffer,allocation}),park:()=>{geom=null;buffer=null;geoKey='';shapeKey='';}};`)(1440,720);
}
const a=geometry(path.join(base,'globe.js')),b=geometry(path.join(cand,'globe.js'));
let pixels=0,steps=0;
for(const [w,h,r] of [[53,41,20],[72,68,35.8],[160,145,680],[280,247,650],[280,268,125],[319,281,220],[714,628,2500],[280,247,650],[72,68,91],[55,45,20]]){
 for(const [j,tilt] of [-1.56,-.91,-.44,-.01,0,.01,.39,1.56].entries()){
  const preview=j!==7;a.geometry(w,h,r,tilt,preview);b.geometry(w,h,r,tilt,preview);
  const x=a.read(),y=b.read();eq(x.geom.count,y.geom.count,'count');eq(x.geom.capacity,y.geom.capacity,'capacity');
  for(const k of ['idx','rows','us','vs','nx','ny','nz','rim'])eq(Buffer.from(x.geom[k].buffer,0,x.geom.count*4),Buffer.from(y.geom[k].buffer,0,y.geom.count*4),k);
  // Actual renderer overwrites RGB, preserving geometry alpha. Emulate it to
  // prove reused buffer exterior remains transparent and visible alpha exact.
  for(let i=0;i<x.buffer.data.length;i+=4){eq(x.buffer.data[i+3],y.buffer.data[i+3],'alpha');}
  for(let i=0;i<x.geom.count;i++){let p=x.geom.idx[i];for(let j=0;j<3;j++){x.buffer.data[p+j]=(i+j)%256;y.buffer.data[p+j]=(i+j)%256;}}
  pixels+=x.geom.count;steps++;
 }
}
const A=a.read().allocation,B=b.read().allocation;eq(A.geometryAllocations,B.geometryAllocations,'same geometry allocations');eq(A.imageAllocations,B.imageAllocations,'same image allocations');assert.ok(B.shapeReuses>0);checks++;
a.park();b.park();a.geometry(320,270,120,.2,true);b.geometry(320,270,120,.2,true);eq(a.read().buffer.data,b.read().buffer.data,'exact park rebuild alpha and exterior');
// Run actual scheduler export from patched detail-lod module in Node; DOM globals
// are not needed until immutable pool.get. Verify coarse priority and motion cap.
const {createMotionScheduler,createDetailCache}=await import(pathToFileURL(path.join(cand,'detail-lod.js')));
const s=createMotionScheduler(),order=[],pending=[];const work=id=>()=>new Promise(res=>{order.push(id);pending.push(res)});
s.setMotion(true);const p1=s.run(work('start'),1),p2=s.run(work('fine'),1),p3=s.run(work('coarse'),0);
await new Promise(r=>setImmediate(r));eq(order,['start']);eq(s.stats().active,1);pending.shift()();await new Promise(r=>setImmediate(r));eq(order,['start','coarse']);eq(s.stats().active,1);pending.shift()();await new Promise(r=>setImmediate(r));eq(order,['start','coarse','fine']);pending.shift()();await Promise.all([p1,p2,p3]);await new Promise(r=>setImmediate(r));
s.setMotion(false);const p4=s.run(work('stationary-a')),p5=s.run(work('stationary-b'));await new Promise(r=>setImmediate(r));eq(s.stats().active,2);s.setMotion(true);let p6=s.run(work('new-motion'));await new Promise(r=>setImmediate(r));eq(s.stats().active,2);pending.shift()();await new Promise(r=>setImmediate(r));eq(s.stats().active,1);assert.ok(!order.includes('new-motion'));checks++;pending.shift()();await new Promise(r=>setImmediate(r));eq(s.stats().active,1);eq(order.at(-1),'new-motion');pending.shift()();await Promise.all([p4,p5,p6]);await new Promise(r=>setImmediate(r));eq(s.stats().active,0);
// Actual cache's deferred load wants predicate: obsolete decode is retryable,
// not a permanent missing tile. Same small synthetic exact gray payload.
let deferredResolve;const tileLevel={columns:2,rows:1,tileSize:2};let stale=0;
const cache=createDetailCache({level:tileLevel,limit:2,concurrency:1,load:(id,wanted)=>id===0&&stale===0?new Promise((res,rej)=>{deferredResolve=()=>{if(!wanted()){stale++;const err=Error('stale');err.code='tile-stale';rej(err);}else res(Uint8Array.of(1,2,3,4));}}):Promise.resolve(Uint8Array.of(id,1,2,3))});
cache.update(Uint8Array.of(1,0));await new Promise(r=>setImmediate(r));cache.update(Uint8Array.of(0,1));deferredResolve();await new Promise(r=>setImmediate(r));await new Promise(r=>setImmediate(r));eq(cache.entries[0].status,'new');eq(cache.entries[1].status,'ready');eq(stale,1);
cache.update(Uint8Array.of(1,0));await new Promise(r=>setImmediate(r));eq(cache.entries[0].status,'ready');eq(Array.from(cache.tiles[0]),[0,1,2,3]);
// Geometry-only ABBA diagnostic (not browser FPS); exact same 40 tilt values.
const timings=[];const stat=a=>{const s=[...a].sort((a,b)=>a-b);return {p50:s[Math.floor(s.length/2)],p95:s[Math.ceil(s.length*.95)-1]}};
for(const [w,h,r] of [[280,247,650],[280,268,125],[600,500,1300]])for(const variant of ['base','candidate','candidate','base']){
 const z=geometry(path.join(variant==='base'?base:cand,'globe.js'));z.geometry(w,h,r,.001,true);for(let j=0;j<20;j++)z.geometry(w,h,r,Math.sin(j*.31),true);
 const samples=[];for(let j=0;j<40;j++){const t=performance.now();z.geometry(w,h,r,Math.sin((j+20)*.31),true);samples.push(performance.now()-t);}
 timings.push({w,h,r,variant,stats:stat(samples),samples,allocation:z.read().allocation});
}
console.log(JSON.stringify({status:'PASS',checks,steps,pixels,base:A,candidate:B,scheduler:s.stats(),order,timings},null,2));
