import {globeBlobs,decodeImage,releaseImage,createScheduler} from './resource-cache.mjs';
// Multi-resolution geographic brightness residuals, not an elevation estimate.
// 6k and 12k are independently sampled from the same verified public MDIM source.
export const MAP_RADIUS_KM=3389.5;
export const OVERVIEW_WIDTH=1440;
export const DETAIL_LEVEL=Object.freeze({id:'mdim-6k',width:6144,height:3072,tileSize:1536,columns:4,rows:2});
export const FINE_LEVEL=Object.freeze({id:'mdim-12k',width:12288,height:6144,tileSize:1536,columns:8,rows:4});
export const FINE_CACHE_LIMIT=16,FINE_INFLIGHT_LIMIT=2;
const T=Math.PI*2,clamp=(v,a,b)=>Math.max(a,Math.min(b,v));
export const equatorialPixelKm=width=>T*MAP_RADIUS_KM/width;
export const sourcePixelKm=tier=>equatorialPixelKm(tier==='mdim-12k'?FINE_LEVEL.width:tier==='mdim-6k'||tier==='mixed'?DETAIL_LEVEL.width:OVERVIEW_WIDTH);
export const fineTileURL=id=>'../../../../../../assets/detail-fine/'+Math.floor(id/FINE_LEVEL.columns)+'-'+id%FINE_LEVEL.columns+'.webp';
// A displayed source texel has width r*2π/W pixels at the disk centre.
// Transition toward fine when the previous source is becoming oversampled.
// Use actual render-pixel radius (not CSS pixels), so reduced moving buffers
// naturally request less detail and small screens do not load useless tiles.
export function fineBlend(radiusPx){
 if(!Number.isFinite(radiusPx)||radiusPx<=0)return 0;
 const ratio=radiusPx*T/DETAIL_LEVEL.width,f=clamp((ratio-.86)/(.43),0,1);
 return f*f*(3-2*f);
}
/** Bilinear fine-level sample. Missing texels return null, NEVER neutral 128
 * for half a seam: the caller falls back to the fully sampled lower level.
 * Longitude wraps; latitude clamps. needed counts visible references to plan
 * a bounded cache; no extrapolation or automatic upscaling of missing imagery.
 */
export function sampleDetailLevel(tiles,needed,u,v,level=FINE_LEVEL){
 const {width:W,height:H,tileSize:s,columns:cols}=level,
  fx0=((u%1+1)%1)*W,fy0=clamp(v*H,0,H-1),
  x0=Math.floor(fx0),x1=x0===W-1?0:x0+1,y0=Math.floor(fy0),y1=Math.min(H-1,y0+1),
  fx=fx0-x0,fy=fy0-y0,c0=Math.floor(x0/s),c1=Math.floor(x1/s),r0=Math.floor(y0/s),r1=Math.floor(y1/s),
  p0=r0*cols+c0;
 needed[p0]++;
 if(c0===c1&&r0===r1){
  const d=tiles[p0];if(!d)return null;
  const k=(y0%s)*s+x0%s,next=k+(y1-y0)*s;
  return (d[k]+(d[k+1]-d[k])*fx)*(1-fy)+(d[next]+(d[next+1]-d[next])*fx)*fy;
 }
 const p1=r0*cols+c1,p2=r1*cols+c0,p3=r1*cols+c1;
 // Mark all distinct neighboring tiles before any early return. A polar row
 // or antimeridian seam cannot disappear because one tile decoded first.
 if(p1!==p0)needed[p1]++;if(p2!==p0&&p2!==p1)needed[p2]++;
 if(p3!==p0&&p3!==p1&&p3!==p2)needed[p3]++;
 const d0=tiles[p0],d1=tiles[p1],d2=tiles[p2],d3=tiles[p3];
 if(!d0||!d1||!d2||!d3)return null;
 const a=d0[(y0%s)*s+x0%s],b=d1[(y0%s)*s+x1%s],
   c=d2[(y1%s)*s+x0%s],d=d3[(y1%s)*s+x1%s];
 return (a+(b-a)*fx)*(1-fy)+(c+(d-c)*fx)*fy;
}
export function blendRelief(coarse,fine,weight){return fine===null?coarse:coarse+(fine-coarse)*clamp(weight,0,1);}

/** Bounded asynchronous tile cache. Loaded buffers and in-flight work are
 * independently limited. Never evict a protected visible tile in favor of a
 * stale download. A very wide footprint beyond the cache limit deliberately
 * keeps a coarse fallback instead of thrashing between visible tiles.
 */
export function createDetailCache({level=FINE_LEVEL,limit=FINE_CACHE_LIMIT,concurrency=FINE_INFLIGHT_LIMIT,load,onChange=()=>{}}){
 const count=level.columns*level.rows,expected=level.tileSize**2;
 if(!Number.isInteger(limit)||limit<1||limit>count||!Number.isInteger(concurrency)||concurrency<1||typeof load!=='function')
  throw Error('Некорректный кэш карты');
 const entries=Array.from({length:count},()=>({status:'new',last:0})),tiles=Array(count).fill(null);
 let desired=new Set(),queue=[],active=0,turn=0,warm=limit,evictions=0;
 function loaded(){let n=0;for(const x of tiles)if(x)n++;return n;}
 function prune(){
  while(loaded()>Math.min(limit,desired.size+warm)){
   let choice=-1;
   for(let id=0;id<count;id++)if(tiles[id]&&!desired.has(id)&&(choice<0||entries[id].last<entries[choice].last))choice=id;
   if(choice<0)throw Error('Кэш защищённых плиток больше лимита');
   tiles[choice]=null;entries[choice].status='new';evictions++;
  }
 }
 function pump(){
  while(active<concurrency&&queue.length){
   const id=queue.shift(),e=entries[id];
   if(!desired.has(id)||e.status!=='new')continue;
   e.status='loading';active++;
   Promise.resolve().then(()=>load(id,()=>desired.has(id))).then(data=>{
    if(!(data instanceof Uint8Array)||data.length!==expected)throw Error('Размер детальной плитки');
    tiles[id]=data;e.status='ready';e.last=++turn;prune();
   }).catch(err=>{tiles[id]=null;e.status=err?.code==='tile-stale'?'new':'error';}).finally(()=>{
    active--;pump();onChange();
   });
  }
 }
 return {
  entries,tiles,trimUnused(keep=2){warm=keep;prune();},allowWarm(){warm=limit;},
  update(needed){
   const requested=[];
   for(let i=0;i<count;i++)if(needed[i]>0)requested.push(i);
   requested.sort((a,b)=>needed[b]-needed[a]||a-b);
   desired=new Set(requested.slice(0,limit));const stamp=++turn;
   for(const id of desired)if(entries[id].status==='ready')entries[id].last=stamp;
   prune();queue=[...desired].filter(id=>entries[id].status==='new');pump();
   return this.summary(needed);
  },
  summary(needed){
   let requested=0,ready=0,loading=0,failed=0,limited=0;
   for(let i=0;i<count;i++)if(needed[i]>0){requested++;
    if(tiles[i])ready++;else if(entries[i].status==='error')failed++;
    else if(desired.has(i))loading++;else limited++;
   }
   return {requested,ready,loading,failed,limited,cached:loaded(),inflight:active,evictions,warm,limit,
      bytes:loaded()*expected};
  }
 };
}
function unavailable(){const e=Error('Worker decoding unavailable');e.code='worker-unavailable';return e;}
async function decodeOnMain(blob,size){
 const image=await decodeImage(blob);
 if(image.naturalWidth!==size||image.naturalHeight!==size)throw Error('Размер детальной плитки');
 const canvas=document.createElement('canvas');canvas.width=canvas.height=size;
 const ctx=canvas.getContext('2d',{willReadFrequently:true});if(!ctx)throw Error('Canvas 2D недоступен');
 try{
  ctx.drawImage(image,0,0);const gray=new Uint8Array(size*size);
  // No-worker fallback yields between rows of an exact same RGB decode rather
  // than freezing the window to extract the entire tile in one emplaced loop.
  for(let y=0;y<size;y+=128){
   const rows=Math.min(128,size-y),rgba=ctx.getImageData(0,y,size,rows).data,offset=y*size;
   for(let i=0;i<size*rows;i++)gray[offset+i]=rgba[i*4];
   if(y+rows<size)await new Promise(r=>setTimeout(r,0));
  }
  return gray;
 }finally{canvas.width=canvas.height=1;releaseImage(image);}
}
// Two stationary jobs; at most one new decode while moving. Running tasks
 // finish normally, queued coarse fallback precedes queued fine detail.
 export function createMotionScheduler(){let active=0,peak=0,moving=false,seq=0,startedMoving=0,peakQueued=0;const queue=[];
 function pump(){while(active<(moving?1:2)&&queue.length){queue.sort((a,b)=>a.priority-b.priority||a.seq-b.seq);const q=queue.shift();active++;peak=Math.max(peak,active);if(moving)startedMoving++;Promise.resolve().then(q.work).then(q.ok,q.no).finally(()=>{active--;pump()})}}
 return {run(work,priority=1){if(queue.length>=8)throw Error('Decode queue budget');return new Promise((ok,no)=>{queue.push({work,priority,seq:++seq,ok,no});peakQueued=Math.max(peakQueued,queue.length);pump()})},setMotion(v){if(moving===!!v)return;moving=!!v;pump();},stats:()=>({active,queued:queue.length,peak,limit:2,moving,startedMoving,peakQueued})};
 }
 export function createFineLoader(){
 const scheduler=createMotionScheduler();const decodeProfile={workerCoarse:0,workerFine:0,mainCoarse:0,mainFine:0,finished:0,decodeMs:0,staleSkipped:0};
 let worker=null,workerDisabled=false,serial=0,decodeMode='idle';const pending=new Map();
 function disableWorker(){
  if(worker){worker.terminate();worker=null;}
  workerDisabled=true;for(const p of pending.values())p.reject(unavailable());pending.clear();
 }
 function workerOrNull(){
  if(workerDisabled)return null;if(worker)return worker;
  if(typeof Worker!=='function'){workerDisabled=true;return null;}
  try{
   worker=new Worker(new URL(window.q217WorkerUrl||'./detail-worker.js',import.meta.url),{type:'module'});
   worker.onmessage=e=>{
    const msg=e.data;if(msg?.unsupported){disableWorker();return;}
    const p=pending.get(msg?.id);if(!p)return;pending.delete(msg.id);
    if(msg.ok&&msg.buffer instanceof ArrayBuffer)p.resolve(new Uint8Array(msg.buffer));
    else p.reject(Error('Не удалось декодировать детальную плитку'));
   };
   worker.onerror=()=>disableWorker();
   worker.onmessageerror=()=>disableWorker();
   return worker;
  }catch{disableWorker();return null;}
 }
 async function tile(url,coarse){
  url=new URL(url,document.baseURI).href;const blob=await globeBlobs.get(url),w=workerOrNull();
  if(w){
   decodeMode='worker';decodeProfile[coarse?'workerCoarse':'workerFine']++;
   try{return await new Promise((resolve,reject)=>{
    const seq=++serial;pending.set(seq,{resolve,reject});
    try{w.postMessage({id:seq,url,size:FINE_LEVEL.tileSize,blob});}
    catch{disableWorker();}
   });}
   catch(e){if(e?.code!=='worker-unavailable')throw e;}
  }
  decodeMode='fallback';decodeProfile[coarse?'mainCoarse':'mainFine']++;return decodeOnMain(blob,FINE_LEVEL.tileSize);
 }
 async function measured(work){const t=performance.now();try{return await work();}finally{decodeProfile.finished++;decodeProfile.decodeMs+=performance.now()-t;}}
 async function loadWanted(url,coarse,wanted){if(wanted&&!wanted()){decodeProfile.staleSkipped++;const e=Error('Superseded tile demand');e.code='tile-stale';throw e;}return measured(()=>tile(url,coarse));}
 return {load:(id,wanted)=>scheduler.run(()=>loadWanted(fineTileURL(id),false,wanted),1),coarse:(url,wanted)=>scheduler.run(()=>loadWanted(url,true,wanted),0),setMotion:scheduler.setMotion,get mode(){return decodeMode;},stats:()=>({...scheduler.stats(),...decodeProfile})};
}
