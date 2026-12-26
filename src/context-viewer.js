// V-01: an independent north-up view of the bounded, REAL USGS CTX crop.
// No planet clock, heights or model state enter this module. The opt-in artistic
// crater is a separate, bounded alpha layer; it never replaces the observed tiles.
import {ELYSIUM_CTX,contextPosition,OBSERVED_FISSURE_SITE,OBSERVED_FISSURE_TRACE} from './context-map.js';
import {IMPACT_SITE,FRACTURE_SITE} from './impact.js';

export const CONTEXT_WIDTH_KM=49.152; // in the source cylindrical projection
const artCenter=contextPosition(IMPACT_SITE),artSpan=24/CONTEXT_WIDTH_KM;
export const CONTEXT_SCENARIO_ART=Object.freeze({
 src:'./assets/context/scenario/impact-art-v1.webp',spanKm:24,
 left:artCenter.x-artSpan/2,top:artCenter.y-artSpan/2,right:artCenter.x+artSpan/2,bottom:artCenter.y+artSpan/2
});
export const CONTEXT_TILE_SIZE=1024,CONTEXT_GUTTER=2,CONTEXT_MAX_ZOOM=12.8;
export const CONTEXT_CACHE_LIMIT=12,CONTEXT_INFLIGHT_LIMIT=2;
export const CONTEXT_LEVELS=Object.freeze([
 Object.freeze({metres:48,grid:1}),Object.freeze({metres:24,grid:2}),
 Object.freeze({metres:12,grid:4}),Object.freeze({metres:6,grid:8})
]);
const nativeKeys=new Set(['6/2-1','6/2-2','6/3-1','6/3-2','6/4-5','6/4-6','6/5-5','6/5-6']);
const clamp=(v,lo,hi)=>Math.max(lo,Math.min(hi,v));
const EPS=1e-10;
const tileKey=(metres,row,col)=>metres+'/'+row+'-'+col;
const levelOf=metres=>CONTEXT_LEVELS.find(l=>l.metres===metres);
export function contextTileAvailable(metres,row,col){
 const l=levelOf(metres);
 return !!l&&Number.isInteger(row)&&Number.isInteger(col)&&row>=0&&col>=0&&row<l.grid&&col<l.grid&&
   (metres!==6||nativeKeys.has(tileKey(metres,row,col)));
}
export function contextTileURL(metres,row,col){
 if(metres===48||!contextTileAvailable(metres,row,col))return null;
 return './assets/context/detail/'+tileKey(metres,row,col)+'.webp';
}
export function clampCamera(camera){
 const z=Number.isFinite(camera?.zoom)?clamp(camera.zoom,1,CONTEXT_MAX_ZOOM):1,half=.5/z;
 return {zoom:z,x:clamp(Number.isFinite(camera?.x)?camera.x:.5,half,1-half),y:clamp(Number.isFinite(camera?.y)?camera.y:.5,half,1-half)};
}
export function contextFocusCamera(camera,point){
 const p=point&&contextPosition(point);
 if(!p)return null;
 // At the impact, show the full modeled rim and a quarter-diameter margin
 // on every side. The square view uses the shorter canvas dimension, so
 // this framing works unchanged for a wide desktop or a narrow phone.
 const zoom=point.id===IMPACT_SITE.id?CONTEXT_WIDTH_KM/(IMPACT_SITE.diameterKm*1.5):Math.max(camera.zoom,8);
 return clampCamera({...p,zoom});
}
export function contextViewport(camera,width,height){
 const c=clampCamera(camera);
 if(![width,height].every(x=>Number.isFinite(x)&&x>0))return null;
 const fit=Math.min(width,height),span=1/c.zoom;
 return {...c,span,fit,width,height,offsetX:(width-fit)/2,offsetY:(height-fit)/2,
  left:c.x-span/2,right:c.x+span/2,top:c.y-span/2,bottom:c.y+span/2,
  kmPerCssPixel:CONTEXT_WIDTH_KM/(fit*c.zoom),viewportKm:CONTEXT_WIDTH_KM/c.zoom};
}
export function contextScreenPoint(point,view){
 const p=contextPosition(point);
 if(!p||!view)return {x:0,y:0,visible:false};
 const x=view.offsetX+(p.x-view.left)/view.span*view.fit,y=view.offsetY+(p.y-view.top)/view.span*view.fit;
 return {x,y,visible:p.x>=view.left-EPS&&p.x<=view.right+EPS&&p.y>=view.top-EPS&&p.y<=view.bottom+EPS};
}
export function contextMapPoint(view,x,y){
 if(!view||!Number.isFinite(x)||!Number.isFinite(y))return null;
 return {x:view.left+(x-view.offsetX)/view.fit*view.span,y:view.top+(y-view.offsetY)/view.fit*view.span};
}
// Project the original fixed footprint through exactly the same camera as the
// real CTX mosaic, including partial views and high zoom. Never stretch art to
// the viewport or use it as an alternative source of observational resolution.
export function scenarioOverlayRect(view,art=CONTEXT_SCENARIO_ART){
 if(!view||!intersection(view,art.left,art.top,art.right,art.bottom))return null;
 const scale=view.fit/view.span;
 return {x:view.offsetX+(art.left-view.left)*scale,y:view.offsetY+(art.top-view.top)*scale,
  width:(art.right-art.left)*scale,height:(art.bottom-art.top)*scale};
}
/** Anchor the same map point through a wheel/pinch zoom and moving midpoint.
 * Clamping only changes the anchor where the actual crop boundary stops panning. */
export function contextTransform(camera,width,height,zoom,oldPoint,newPoint=oldPoint){
 const view=contextViewport(camera,width,height);
 if(!view)return clampCamera(camera);
 const from=contextMapPoint(view,oldPoint?.x,oldPoint?.y);
 if(!from||!Number.isFinite(newPoint?.x)||!Number.isFinite(newPoint?.y))return clampCamera(camera);
 const z=clamp(zoom,1,CONTEXT_MAX_ZOOM),span=1/z;
 return clampCamera({zoom:z,x:from.x-(newPoint.x-view.offsetX)/view.fit*span+span/2,
   y:from.y-(newPoint.y-view.offsetY)/view.fit*span+span/2});
}
export function contextRequestedMetres(zoom,renderWidth){
 // Use actual backing pixels. Base overview is already a native 1024² map;
 // never download finer tiles merely because the dialog was first opened.
 if(zoom<=1.05||!Number.isFinite(renderWidth)||renderWidth<=0)return 48;
 const required=zoom*renderWidth;
 for(const level of CONTEXT_LEVELS)if(level.grid*CONTEXT_TILE_SIZE>=required)return level.metres;
 return 6;
}
function intersection(view,left,top,right,bottom){
 const x0=Math.max(view.left,left),x1=Math.min(view.right,right),y0=Math.max(view.top,top),y1=Math.min(view.bottom,bottom);
 return x1-x0>EPS&&y1-y0>EPS?{left:x0,right:x1,top:y0,bottom:y1,area:(x1-x0)*(y1-y0)}:null;
}
function visibleTiles(view,level){
 const g=level.grid,tiles=[];
 const x0=clamp(Math.floor(view.left*g+EPS),0,g-1),x1=clamp(Math.ceil(view.right*g-EPS)-1,0,g-1),
  y0=clamp(Math.floor(view.top*g+EPS),0,g-1),y1=clamp(Math.ceil(view.bottom*g-EPS)-1,0,g-1);
 for(let row=y0;row<=y1;row++)for(let col=x0;col<=x1;col++){
  const area=intersection(view,col/g,row/g,(col+1)/g,(row+1)/g);
  if(area)tiles.push({metres:level.metres,row,col,key:tileKey(level.metres,row,col),url:contextTileURL(level.metres,row,col),area:area.area});
 }
 return tiles;
}
function cellTile(level,row,col){
 const n=8/level.grid,r=Math.floor(row/n),c=Math.floor(col/n);
 return {metres:level.metres,row:r,col:c,key:tileKey(level.metres,r,c),url:contextTileURL(level.metres,r,c)};
}
// All levels share one global 8×8 lattice inside the old 49.152 km crop.
// Partition the visible rectangle on that lattice to compute exact area
// coverage across partial native windows; higher layers never double-count.
function cells(view){
 const out=[];
 for(const t of visibleTiles(view,CONTEXT_LEVELS.at(-1))){
  out.push({row:t.row,col:t.col,area:t.area});
 }
 return out;
}
const allowed=target=>CONTEXT_LEVELS.filter(l=>l.metres>=target).slice().reverse();
/** Target first; request lower tiles only where no fine data exists or a tile
 * has failed. Existing lower cached imagery may always be drawn while waiting. */
export function contextTilePlan(view,target,status=()=> 'new'){
 if(!view||!levelOf(target))return [];
 const levels=allowed(target),requests=new Map();
 for(const cell of cells(view)){
  for(const l of levels){
   if(l.metres===48)break;
   const t=cellTile(l,cell.row,cell.col);
   if(!t.url||status(t.key)==='error')continue;
   const prior=requests.get(t.key);
   if(prior)prior.area+=cell.area;else requests.set(t.key,{...t,area:cell.area});
   break;
  }
 }
 return [...requests.values()].sort((a,b)=>a.metres-b.metres||b.area-a.area||a.key.localeCompare(b.key));
}
export function contextCoverage(view,target,ready=()=>false){
 if(!view||!levelOf(target))return {coverage:0,availableCoverage:0,tier:'48m',sourcePixelMetres:48,finestPixelMetres:48};
 const levels=allowed(target),areas=new Map();let total=0,targetArea=0,available=0;
 for(const cell of cells(view)){
  total+=cell.area;const want=cellTile(levelOf(target),cell.row,cell.col);
  if(target===48||want.url)available+=cell.area;
  for(const l of levels){
   const t=cellTile(l,cell.row,cell.col);
   if(l.metres!==48&&(!t.url||!ready(t.key)))continue;
   areas.set(l.metres,(areas.get(l.metres)||0)+cell.area);
   if(l.metres===target)targetArea+=cell.area;
   break;
  }
 }
 const used=[...areas.keys()],source=Math.max(...used,0)||48,finest=Math.min(...used,48);
 return {coverage:total?clamp(targetArea/total,0,1):0,availableCoverage:total?clamp(available/total,0,1):0,
  tier:used.length>1?'mixed':source+'m',sourcePixelMetres:source,finestPixelMetres:finest};
}
function bitmapClose(bitmap){try{bitmap?.close?.();}catch{}}
function abortError(){const e=Error('Операция отменена');e.name='AbortError';return e;}
/** One switchable artwork bitmap, independently of the bounded real-tile store.
 * Off never requests the image; canceling during decode cannot publish a stale
 * layer. Keep a completed bitmap only until this modal closes. */
export function createContextScenarioLayer({load,onChange=()=>{}}){
 if(typeof load!=='function')throw Error('Нужен загрузчик сценарного слоя');
 let enabled=false,status='off',bitmap=null,pending=null;
 function cancel(){const p=pending;pending=null;p?.abort();}
 function setEnabled(on){
  const next=Boolean(on);if(next===enabled)return false;enabled=next;
  if(!enabled){cancel();status='off';onChange();return true;}
  if(bitmap){status='ready';onChange();return true;}
  status='loading';const controller=new AbortController();pending=controller;onChange();
  Promise.resolve().then(()=>{if(controller.signal.aborted)throw abortError();return load(controller.signal);}).then(image=>{
   if(pending!==controller||!enabled||controller.signal.aborted){bitmapClose(image);return;}
   bitmap=image;status='ready';pending=null;onChange();
  }).catch(()=>{
   if(pending!==controller)return;
   pending=null;status=enabled?'error':'off';onChange();
  });return true;
 }
 return {setEnabled,get(){return {enabled,status,bitmap:enabled&&status==='ready'?bitmap:null};},close(){enabled=false;cancel();bitmapClose(bitmap);bitmap=null;status='off';onChange();}};
}
async function loadScenarioBitmap(signal){
 const response=await fetch(CONTEXT_SCENARIO_ART.src,{signal});if(!response.ok)throw Error('Сценарный слой: '+response.status);
 const blob=await response.blob();if(signal.aborted)throw abortError();
 let bitmap;
 if(typeof createImageBitmap==='function'){
  try{bitmap=await createImageBitmap(blob);}catch{if(signal.aborted)throw abortError();}
 }
 if(!bitmap){const url=URL.createObjectURL(blob);try{const img=new Image();img.src=url;await img.decode();bitmap=img;}finally{URL.revokeObjectURL(url);}}
 if(signal.aborted){bitmapClose(bitmap);throw abortError();}
 const w=bitmap.width||bitmap.naturalWidth,h=bitmap.height||bitmap.naturalHeight;
 if(w!==h||w<512||w>2048){bitmapClose(bitmap);throw Error('Размер художественной карты');}
 return bitmap;
}
/** Local bounded tile store; only visible requests. No dependency on DOM,
 * and no stale asynchronous completion can replace a new view or leak a bitmap. */
export function createContextTileStore({load,onChange=()=>{},limit=CONTEXT_CACHE_LIMIT,concurrency=CONTEXT_INFLIGHT_LIMIT}){
 if(typeof load!=='function'||!Number.isInteger(limit)||limit<1||!Number.isInteger(concurrency)||concurrency<1)throw Error('Кэш CTX');
 const records=new Map();let desired=new Set(),queue=[],active=0,turn=0;
 function countReady(){let n=0;for(const r of records.values())if(r.status==='ready')n++;return n;}
 function prune(){
  while(countReady()>limit){
   let choice=null;
   for(const [key,r] of records)if(r.status==='ready'&&!desired.has(key)&&(!choice||r.last<choice[1].last))choice=[key,r];
   if(!choice)break;
   bitmapClose(choice[1].bitmap);records.delete(choice[0]);
  }
 }
 function pump(){
  while(active<concurrency&&queue.length){
   const tile=queue.shift(),key=tile.key;if(!desired.has(key)||records.has(key))continue;
   const controller=new AbortController(),r={status:'loading',controller,last:++turn,bitmap:null};
   records.set(key,r);active++;
   Promise.resolve().then(()=>load(tile,controller.signal)).then(bitmap=>{
    if(records.get(key)!==r||controller.signal.aborted){bitmapClose(bitmap);return;}
    r.bitmap=bitmap;r.status='ready';r.last=++turn;prune();
   }).catch(()=>{
    if(records.get(key)!==r)return;
    if(controller.signal.aborted){records.delete(key);return;}
    r.status='error';
   }).finally(()=>{
    // Notify after the actual slot is released, even when an abandoned tile
    // is canceled or finishes late. A reset may otherwise display an old
    // in-flight count forever, with no further tile or frame event to wake it.
    active--;pump();onChange();
   });
  }
 }
 return {
  update(plan){
   const unique=[];const seen=new Set();
   for(const t of plan)if(!seen.has(t.key)){unique.push(t);seen.add(t.key);}
   const selected=unique.slice(0,limit);desired=new Set(selected.map(t=>t.key));const stamp=++turn;
   for(const [key,r] of records){
    if(r.status==='loading'&&!desired.has(key)){records.delete(key);r.controller.abort();}
    else if(r.status==='ready'&&desired.has(key))r.last=stamp;
   }
   prune();queue=selected.filter(t=>!records.has(t.key));pump();
  },
  status(key){return records.get(key)?.status??'new';},
  bitmap(key){const r=records.get(key);return r?.status==='ready'?r.bitmap:null;},
  summary(plan=[]){
   const keys=new Set(plan.map(t=>t.key));let ready=0,loading=0,failed=0,limited=0;
   for(const k of keys){const r=records.get(k);
    if(r?.status==='ready')ready++;else if(r?.status==='error')failed++;
    else if(desired.has(k))loading++;else limited++;
   }
   const cached=countReady();
   return {ready,needed:keys.size,loading,failed,limited,cached,inflight:active,
    bytes:cached*(CONTEXT_TILE_SIZE+2*CONTEXT_GUTTER)**2*4};
  },
  close(){
   desired.clear();queue=[];for(const r of records.values()){
    if(r.status==='loading')r.controller.abort();else bitmapClose(r.bitmap);
   }records.clear();
  }
 };
}
async function loadBitmap(tile,signal){
 if(!tile.url)throw Error('Плитка за пределами карты');
 const response=await fetch(tile.url,{signal});if(!response.ok)throw Error('CTX '+response.status);
 const blob=await response.blob();if(signal.aborted)throw abortError();
 let bitmap;
 if(typeof createImageBitmap==='function'){
  try{bitmap=await createImageBitmap(blob);}catch{if(signal.aborted)throw abortError();}
 }
 if(!bitmap){
  // Compatible fallback without retaining the temporary Blob URL.
  const url=URL.createObjectURL(blob);
  try{const img=new Image();img.src=url;await img.decode();bitmap=img;}
  finally{URL.revokeObjectURL(url);}
 }
 if(signal.aborted){bitmapClose(bitmap);throw abortError();}
 const size=CONTEXT_TILE_SIZE+2*CONTEXT_GUTTER;
 if((bitmap.width||bitmap.naturalWidth)!==size||(bitmap.height||bitmap.naturalHeight)!==size){
  bitmapClose(bitmap);throw Error('Размер плитки CTX');
 }
 return bitmap;
}
function drawTile(ctx,bitmap,tile,view){
 const level=levelOf(tile.metres),grid=level.grid,left=tile.col/grid,top=tile.row/grid,
  scale=view.fit*view.zoom/grid/CONTEXT_TILE_SIZE,
  x=view.offsetX+(left-view.left)*view.fit*view.zoom,y=view.offsetY+(top-view.top)*view.fit*view.zoom,
  w=CONTEXT_TILE_SIZE*scale,g=CONTEXT_GUTTER*scale;
 // Render the preserved source gutter, then clip to the exact geographic core.
 // Adjacent tiles share real source samples rather than transparent filter lines.
 ctx.save();ctx.beginPath();ctx.rect(x,y,w,w);ctx.clip();
 ctx.drawImage(bitmap,x-g,y-g,w+2*g,w+2*g);ctx.restore();
}
export function makeContextViewer({canvas,baseImage,scenarioOnOpen=false,onView=()=>{}}){
 const base=baseImage||new Image(),ctx=canvas?.getContext('2d',{alpha:true});
 let camera=clampCamera({zoom:1,x:.5,y:.5}),opened=false,baseReady=false,baseError=false,basePromise=null,raf=0,scenarioPending=false;
 const pointers=new Map(),store=createContextTileStore({load:loadBitmap,onChange:()=>request()}),scenario=createContextScenarioLayer({load:loadScenarioBitmap,onChange:()=>request()});
 function viewport(){const box=canvas.getBoundingClientRect();return contextViewport(camera,box.width,box.height);}
 function request(){if(opened&&!raf)raf=requestAnimationFrame(draw);}
 function loadBase(){
  if(baseReady||basePromise)return;
  baseError=false;
  if(!base.getAttribute('src')||base.complete&&!base.naturalWidth)base.src=ELYSIUM_CTX.src;
  basePromise=base.decode().then(()=>{
   if(base.naturalWidth!==ELYSIUM_CTX.width||base.naturalHeight!==ELYSIUM_CTX.height)throw Error('Размер карты CTX');
   baseReady=true;
  }).catch(()=>{baseError=true;}).finally(()=>{basePromise=null;request();});
 }
 function diagnostics(view,{target=48,cov=contextCoverage(view,48),plan=[],status='loading',rendered=false,reason='base',scenarioRendered=false}={}){
  const summary=store.summary(plan),art=scenario.get(),meta={zoom:camera.zoom,maxZoom:CONTEXT_MAX_ZOOM,camera:{...camera},interactive:!!ctx&&baseReady,rendered,status,
   ...cov,requestedPixelMetres:target,reason,viewportKm:view.viewportKm,kmPerCssPixel:view.kmPerCssPixel,
   impact:contextScreenPoint(IMPACT_SITE,view),fracture:contextScreenPoint(FRACTURE_SITE,view),
   observedFissure:contextScreenPoint(OBSERVED_FISSURE_SITE,view),observedTrace:OBSERVED_FISSURE_TRACE.map(p=>contextScreenPoint(p,view)),
   loadedTiles:summary.ready,neededTiles:summary.needed,cacheTiles:summary.cached,cacheBytes:summary.bytes,inflight:summary.inflight,
   scenarioEnabled:scenarioPending||art.enabled,scenarioStatus:scenarioPending?'loading':art.status,scenarioRendered};
  canvas.dataset.ctxZoom=String(meta.zoom);canvas.dataset.ctxTier=meta.tier;canvas.dataset.ctxStatus=meta.status;
  canvas.dataset.ctxRendered=String(rendered);canvas.dataset.ctxRequestedMetres=String(target);
  canvas.dataset.ctxSourceMetres=String(meta.sourcePixelMetres);canvas.dataset.ctxFinestMetres=String(meta.finestPixelMetres);
  canvas.dataset.ctxCoverage=String(meta.coverage);canvas.dataset.ctxAvailableCoverage=String(meta.availableCoverage);
  canvas.dataset.ctxLoadedTiles=String(meta.loadedTiles);canvas.dataset.ctxNeededTiles=String(meta.neededTiles);
  canvas.dataset.ctxCacheTiles=String(meta.cacheTiles);canvas.dataset.ctxCacheBytes=String(meta.cacheBytes);
  canvas.dataset.ctxInflight=String(meta.inflight);canvas.dataset.ctxKmPerCssPixel=String(meta.kmPerCssPixel);
  canvas.dataset.ctxViewportKm=String(meta.viewportKm);canvas.dataset.ctxReason=reason;
  canvas.dataset.ctxCameraX=String(camera.x);canvas.dataset.ctxCameraY=String(camera.y);
  canvas.dataset.ctxScenarioEnabled=String(meta.scenarioEnabled);canvas.dataset.ctxScenarioStatus=meta.scenarioStatus;canvas.dataset.ctxScenarioRendered=String(meta.scenarioRendered);
  onView(meta);
 }
 function draw(){
  raf=0;if(!opened)return;const view=viewport();if(!view)return;
  if(!baseReady){if(baseError)scenarioPending=false;diagnostics(view,{status:baseError?'error':'loading',reason:baseError?'base-error':'base-loading'});return;}
  if(!ctx){diagnostics(view,{status:'partial',reason:'canvas-unavailable'});return;}
  // Only request the artwork after the open modal has a usable real map.
  if(scenarioPending){scenarioPending=false;scenario.setEnabled(true);}
  const res=Math.min(globalThis.devicePixelRatio||1,1600/Math.max(view.width,view.height)),
   w=Math.max(1,Math.round(view.width*res)),h=Math.max(1,Math.round(view.height*res));
  if(canvas.width!==w||canvas.height!==h){canvas.width=w;canvas.height=h;}
  const target=contextRequestedMetres(camera.zoom,view.fit*res),
   plan=contextTilePlan(view,target,key=>store.status(key));store.update(plan);
  ctx.setTransform(w/view.width,0,0,h/view.height,0,0);ctx.clearRect(0,0,view.width,view.height);
  ctx.imageSmoothingEnabled=true;if('imageSmoothingQuality' in ctx)ctx.imageSmoothingQuality='high';
  ctx.save();ctx.beginPath();ctx.rect(view.offsetX,view.offsetY,view.fit,view.fit);ctx.clip();
  // Existing real 48 m image is both the first view and unconditional
  // fallback. Tile availability never introduces blank geometric holes.
  ctx.drawImage(base,view.offsetX-view.left*view.fit*view.zoom,view.offsetY-view.top*view.fit*view.zoom,
   view.fit*view.zoom,view.fit*view.zoom);
  for(const l of CONTEXT_LEVELS){
   if(l.metres===48||l.metres<target)continue;
   for(const t of visibleTiles(view,l)){
    const bitmap=store.bitmap(t.key);if(bitmap)drawTile(ctx,bitmap,t,view);
   }
  }
  const art=scenario.get(),rect=art.bitmap?scenarioOverlayRect(view):null;
  if(rect)ctx.drawImage(art.bitmap,rect.x,rect.y,rect.width,rect.height);
  ctx.restore();
  const cov=contextCoverage(view,target,key=>!!store.bitmap(key)),summary=store.summary(plan);
  const status=cov.coverage>=1-EPS?'ready':summary.loading>0?'loading':'partial',
   reason=status==='ready'?'ready':cov.availableCoverage<1-EPS?'coverage-limit':summary.failed>0?'tile-error':status==='loading'?'tiles-loading':'fallback';
  diagnostics(view,{target,cov,plan,status,rendered:true,reason,scenarioRendered:Boolean(rect)});
 }
 function change(next){
  const c=clampCamera(next);
  if(c.zoom===camera.zoom&&Math.abs(c.x-camera.x)<EPS&&Math.abs(c.y-camera.y)<EPS)return false;
  camera=c;request();return true;
 }
 function zoom(factor,anchor){
  const v=viewport();if(!opened||!ctx||!v||!Number.isFinite(factor)||factor<=0)return false;
  const point=anchor??{x:v.width/2,y:v.height/2};
  return change(contextTransform(camera,v.width,v.height,camera.zoom*factor,point));
 }
 function pan(dx,dy){
  const v=viewport();if(!opened||!ctx||!v)return false;
  return change({...camera,x:camera.x-dx/(v.fit*camera.zoom),y:camera.y-dy/(v.fit*camera.zoom)});
 }
 function localPoint(e){const r=canvas.getBoundingClientRect();return {x:e.clientX-r.left,y:e.clientY-r.top};}
 function releasePointers(){
  const ids=[...pointers.keys()];pointers.clear();
  for(const id of ids){try{if(canvas.hasPointerCapture(id))canvas.releasePointerCapture(id);}catch{}}
 }
 canvas.addEventListener('wheel',e=>{
  if(!opened||!ctx)return;e.preventDefault();e.stopPropagation();
  zoom(Math.exp(-clamp(e.deltaY*(e.deltaMode===1?16:e.deltaMode===2?450:1),-520,520)*.0022),localPoint(e));
 },{passive:false});
 canvas.addEventListener('pointerdown',e=>{
  if(!opened||!ctx||(e.pointerType==='mouse'&&e.button!==0))return;
  pointers.set(e.pointerId,localPoint(e));try{canvas.setPointerCapture(e.pointerId);}catch{}
 });
 canvas.addEventListener('pointermove',e=>{
  const before=pointers.get(e.pointerId);if(!before||!opened)return;
  const old=[...pointers.values()],next=localPoint(e);pointers.set(e.pointerId,next);
  if(pointers.size===2){
   const [a,b]=old,[c,d]=pointers.values(),oldDistance=Math.hypot(a.x-b.x,a.y-b.y),newDistance=Math.hypot(c.x-d.x,c.y-d.y),v=viewport();
   if(oldDistance>1&&newDistance>1&&v)change(contextTransform(camera,v.width,v.height,camera.zoom*newDistance/oldDistance,
     {x:(a.x+b.x)/2,y:(a.y+b.y)/2},{x:(c.x+d.x)/2,y:(c.y+d.y)/2}));
  }else if(pointers.size===1)pan(next.x-before.x,next.y-before.y);
 });
 function end(e){pointers.delete(e.pointerId);}
 for(const key of ['pointerup','pointercancel','lostpointercapture'])canvas.addEventListener(key,end);
 canvas.addEventListener('pointerleave',e=>{if(!canvas.hasPointerCapture(e.pointerId))end(e);});
 canvas.addEventListener('keydown',e=>{
  if(!opened||!ctx||!['ArrowLeft','ArrowRight','ArrowUp','ArrowDown','+','=','-','Home'].includes(e.key))return;
  e.preventDefault();e.stopPropagation();
  if(e.key==='Home')change({zoom:1,x:.5,y:.5});
  else if(['+','=','-'].includes(e.key))zoom(e.key==='-'?1/1.35:1.35);
  else pan(e.key==='ArrowLeft'?40:e.key==='ArrowRight'?-40:0,e.key==='ArrowUp'?40:e.key==='ArrowDown'?-40:0);
 });
 window.addEventListener('blur',releasePointers);
 document.addEventListener('visibilitychange',()=>{if(document.hidden)releasePointers();else request();});
 if(typeof ResizeObserver==='function')new ResizeObserver(()=>request()).observe(canvas);
 return {
  open(){if(opened){request();return;}opened=true;scenarioPending=!!ctx&&scenarioOnOpen;loadBase();request();},
  close(){opened=false;scenarioPending=false;if(raf){cancelAnimationFrame(raf);raf=0;}releasePointers();store.close();scenario.close();if(ctx){ctx.setTransform(1,0,0,1,0,0);ctx.clearRect(0,0,canvas.width,canvas.height);}canvas.dataset.ctxScenarioEnabled='false';canvas.dataset.ctxScenarioStatus='off';canvas.dataset.ctxScenarioRendered='false';},
  resize(){request();},
  setScenario(on){return opened&&!!ctx&&baseReady?scenario.setEnabled(on):false;},
  zoom(step){return zoom(Math.pow(1.35,step));},
  reset(){return change({zoom:1,x:.5,y:.5});},
  focus(point){const next=contextFocusCamera(camera,point);return !!next&&change(next);}
 };
}
