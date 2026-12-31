import {createPreviewController} from './preview-controller.js';
import {registerResource,verifiedRootAsset,decodeImage} from './resource-cache.mjs';
// Dependency-free orthographic sphere renderer. UV origin is north, 180° west.
import {clamp,SITES} from './static-constants.js';
import {solarAt,unproject,localSolarTime,surfaceAmplitude,surfaceLatitudePart,surfaceTemperature} from './solar.js';
import {fetchHeight,heightAt,heightColor,HEIGHT_ZERO,HEIGHT_STEP} from './elevation.js';
import {THERMAL_LUT,thermalIndex,isothermInk,isothermLabels} from './thermal-map.js';
import {IMPACT_SITE,FRACTURE_SITE,IMPACT_RIM_SIN,IMPACT_SUPPORT_ANGLE,impactFrame,impactPatch,sampleImpact,impactIncidence,impactAt,rimPoint} from './impact.js';
import {MAP_RADIUS_KM,DETAIL_LEVEL,FINE_LEVEL,fineBlend,sampleDetailLevel,blendRelief,sourcePixelKm,createDetailCache,createFineLoader} from './detail-lod.js';
const R=Math.PI/180,T=Math.PI*2,wrap=v=>((v+Math.PI)%T+T)%T-Math.PI;
export const MIN_ZOOM=.78, MAX_ZOOM=12.8, ZOOM_STEP=1.13;
// Camera motion and the settled atlas use separate display-pixel budgets.
// Neither budget changes geographic scale, sources or the simulation. Keep
// normal globe spin crisp at 100%; large interactive views need fewer pixels.
export const MOTION_SETTLE_MS=180, MOTION_FRAME_MS=32;
export const SETTLED_EDGE=Object.freeze({overview:1000,detail:1600});
export const MOVING_EDGE=Object.freeze({wide:600,small:520});
export function renderExtent(width,height,dpr,zoom,preview=false){
 const cap=zoom>1.5?SETTLED_EDGE.detail:SETTLED_EDGE.overview,
  edge=preview?Math.min(cap,width>700?MOVING_EDGE.wide:MOVING_EDGE.small):cap,
  res=Math.min(dpr||1,edge/Math.max(width,height));
 return {w:Math.max(1,Math.round(width*res)),h:Math.max(1,Math.round(height*res))};
}
export function cameraPreview({spin=false,goal=false,pointers=0,now,motionUntil,zoom}){
 return !!goal||pointers>0||now<motionUntil||(spin&&zoom>1.5);
}
export const DETAIL_TILE=1536, DETAIL_W=DETAIL_TILE*4, DETAIL_H=DETAIL_TILE*2;
// The high-frequency layer shares the same geographic origin as the original mosaic.
export function detailLocation(u,v){const x=(((u%1+1)%1)*DETAIL_W)|0,y=clamp(Math.floor(v*DETAIL_H),0,DETAIL_H-1);return {tile:(y>=DETAIL_TILE?4:0)+Math.floor(x/DETAIL_TILE),index:(y%DETAIL_TILE)*DETAIL_TILE+x%DETAIL_TILE};}
// Smooth sampling of the actual relief, including across tile edges and the
// 180-degree seam. Missing tiles contribute neutral residual until decoded.
export function sampleRelief(tiles,needed,u,v,tileSize=DETAIL_TILE){
 const W=tileSize*4,H=tileSize*2,fx0=((u%1+1)%1)*W,fy0=clamp(v*H,0,H-1);
 const x0=Math.floor(fx0),x1=(x0+1)%W,y0=Math.floor(fy0),y1=Math.min(H-1,y0+1),fx=fx0-x0,fy=fy0-y0;
 const col0=Math.floor(x0/tileSize),col1=Math.floor(x1/tileSize),row0=Math.floor(y0/tileSize),row1=Math.floor(y1/tileSize);
 const tile0=row0*4+col0;needed[tile0]=1;
 if(col0===col1&&row0===row1){
  const d=tiles[tile0];if(!d)return 128;
  const k=(y0%tileSize)*tileSize+x0%tileSize,kNext=k+(y1-y0)*tileSize;
  return (d[k]+(d[k+1]-d[k])*fx)*(1-fy)+(d[kNext]+(d[kNext+1]-d[kNext])*fx)*fy;
 }
 const get=(x,y,row,col)=>{const i=row*4+col;needed[i]=1;const d=tiles[i];return d?d[(y%tileSize)*tileSize+x%tileSize]:128;};
 const a=get(x0,y0,row0,col0),b=get(x1,y0,row0,col1),c=get(x0,y1,row1,col0),d=get(x1,y1,row1,col1);
 return (a+(b-a)*fx)*(1-fy)+(c+(d-c)*fx)*fy;
}
// Only internal normalized longitude from the raster is accepted; public samplers remain unchanged.
export function fastRelief(tiles,needed,u,v,fine){
 const W=fine?12288:6144,H=fine?6144:3072,S=1536,C=fine?8:4;
 // u in [0,1), preserve the identical old IEEE rounding from +1 then %1.
 const xx=((u+1)-1)*W,yy=clamp(v*H,0,H-1),x=xx|0,y=yy|0,fx=xx-x,fy=yy-y;
 const col=Math.floor(x/S),row=Math.floor(y/S),tx=x-col*S,ty=y-row*S,id=row*C+col;
 // Geographically interior. Treat last polar row and tile/seam boundaries through the original exact routine.
 if(tx===S-1||ty===S-1||x>=W||y>=H-1){return fine?sampleDetailLevel(tiles,needed,u,v):sampleRelief(tiles,needed,u,v);}
 if(fine)needed[id]++;else needed[id]=1;
 const d=tiles[id];if(!d)return fine?null:128;
 const k=ty*S+tx,j=k+S;
 return (d[k]+(d[k+1]-d[k])*fx)*(1-fy)+(d[j]+(d[j+1]-d[j])*fx)*fy;
}
// Q240: internal exact pair coordinate reuse. Public Q216 fastRelief is
// unchanged as an independent oracle. The missing fine sentinel is numeric NaN
// only inside this raster; existing public null contract remains untouched.
export function pairFine(tiles,needed,xx,yy,u,v){
 const x=xx|0,y=yy|0,fx=xx-x,fy=yy-y,col=(x/1536)|0,row=(y/1536)|0,tx=x-col*1536,ty=y-row*1536,id=row*8+col;
 if(tx===1535||ty===1535||x>=12288||y>=6143){const q=sampleDetailLevel(tiles,needed,u,v);return q===null?NaN:q;}
 needed[id]++;const d=tiles[id];if(!d)return NaN;
 const k=ty*1536+tx,j=k+1536;return (d[k]+(d[k+1]-d[k])*fx)*(1-fy)+(d[j]+(d[j+1]-d[j])*fx)*fy;
}
export function pairCoarse(tiles,needed,xx,yy,u,v){
 const x=xx|0,y=yy|0,fx=xx-x,fy=yy-y,col=(x/1536)|0,row=(y/1536)|0,tx=x-col*1536,ty=y-row*1536,id=row*4+col;
 if(tx===1535||ty===1535||x>=6144||y>=3071)return sampleRelief(tiles,needed,u,v);
 needed[id]=1;const d=tiles[id];if(!d)return 128;
 const k=ty*1536+tx,j=k+1536;return (d[k]+(d[k+1]-d[k])*fx)*(1-fy)+(d[j]+(d[j+1]-d[j])*fx)*fy;
}
export function project(lat,lon,b,a){
 const la=lat*R,dl=lon*R-a,c=Math.cos(la),s=Math.sin(la);
 return [c*Math.sin(dl),s*Math.cos(b)-c*Math.cos(dl)*Math.sin(b),s*Math.sin(b)+c*Math.cos(dl)*Math.cos(b)];
}
export async function makeGlobe({canvas,marker,coord,name,initialSites,initialClimate,drawRegionalPatches=true,epoch,instant,onRotation,onZoom,onDetail=()=>{},onPoints=()=>{},onSun=()=>{},onHeight=()=>{},onProbe=()=>{},onImpact=()=>{},onViewScale=()=>{}}){
 const img=await decodeImage(await verifiedRootAsset('../../../../../../assets/mars-viking.jpg'));
 const ctx=canvas.getContext('2d',{alpha:true}),off=document.createElement('canvas'),mw=img.naturalWidth,mh=img.naturalHeight;
 if(!ctx)throw Error('Canvas 2D недоступен');
 off.width=mw;off.height=mh;const tc=off.getContext('2d',{willReadFrequently:true});tc.drawImage(img,0,0);
 let map=tc.getImageData(0,0,mw,mh).data;off.width=off.height=1;img.removeAttribute('src');
 const base=new Uint8ClampedArray(map.length);let tex=base;
 for(let i=0;i<map.length;i+=4){const lum=.31*map[i]+.56*map[i+1]+.13*map[i+2];base[i]=((.75*map[i]+.25*lum-74)*1.1+74)*1.18;base[i+1]=((.75*map[i+1]+.25*lum-74)*1.1+74)*.98;base[i+2]=((.75*map[i+2]+.25*lum-74)*1.1+74)*.92;}
 map=null;
 // Reference tint sampled from the unchanged map around the scenario point.
 // The local reconstruction changes display pixels only, never any NASA grid.
 const impactTint=[0,0,0],scarX=Math.floor((IMPACT_SITE.lon+180)/360*mw),scarY=Math.floor((90-IMPACT_SITE.lat)/180*mh);
 for(let y=-2;y<=2;y++)for(let x=-2;x<=2;x++){
  const k=((scarY+y)*mw+(scarX+x+mw)%mw)*4;
  for(let c=0;c<3;c++)impactTint[c]+=base[k+c]/25;
 }
 const scarScratch=new Float64Array(5),scarSupport=Math.sin(IMPACT_SUPPORT_ANGLE)*1.01;
 function paintRegions(sites){if(tex===base)tex=new Uint8ClampedArray(base.length);tex.set(base);sites.forEach((s,i)=>{
   if(s.water<.001&&!s.settled)return;
   const g=SITES[i],cx=Math.round((g.lon+180)/360*mw),cy=Math.round((90-g.lat)/180*mh),xs=Math.max(.35,Math.cos(g.lat*R));
   const span=mw*.065;
   for(let y=Math.max(0,Math.floor(cy-span));y<Math.min(mh,cy+span);y++)for(let x=Math.floor(cx-span/xs);x<=cx+span/xs;x++){
     const v=Math.hypot((x-cx)*xs,(y-cy)*1.65)/(mw/T)*(.85+.13*Math.sin(x*.15)*Math.cos(y*.14)),k=(y*mw+((x%mw)+mw)%mw)*4;
     const w=clamp(1-v/(.015+.34*Math.sqrt(s.water)),0,1)*clamp(s.water/.12,0,1)*.86;
     const l=clamp(1-v/(.012+.26*Math.sqrt(s.life)),0,1)*clamp(s.life/.09,0,1)*.9;
     for(let c=0;c<3;c++){tex[k+c]=(base[k+c]*(1-w)+[30,91,105][c]*w)*(1-l)+[49,109,75][c]*l;if(s.settled&&v<.012)tex[k+c]=[218,168,105][c];}
   }
 });}
 let geoKey='',geom,buffer,lastOverlay='';const pointer=new Map(),rm=matchMedia('(prefers-reduced-motion: reduce)');
 let solarInstant=instant,sun=solarAt(epoch,instant),mode='world',yaw=wrap((sun.lon+38)*R),tilt=9*R,zoom=1,spin=!rm.matches,selected=null,goal=null,dirty=true,raf=0,visible=true,prev=0,painted=0,pinch=null;
 let motionUntil=0,settleTimer=0,lastQuality='',renderSerial=0,lastInstantInput=-Infinity;
 // Preview only: per-frame deadline controller never changes settled extent or geographic scale.
 // Reduce high-zoom moving edge to at least 280px, then permit slow recovery only after 24 cheap frames.
 let adaptiveEdge=null,cheapFrames=0,lastAdaptiveKey='';
 const motionBadge=document.createElement('span');motionBadge.textContent='Быстрый просмотр · чёткая карта после остановки';
 motionBadge.setAttribute('role','status');motionBadge.hidden=true;Object.assign(motionBadge.style,{position:'absolute',bottom:'38px',left:'8px',padding:'4px 7px',background:'#1a1b15cc',color:'#f1e2ce',font:'600 10px sans-serif',zIndex:'6',pointerEvents:'none',maxWidth:'65%'});canvas.parentElement.append(motionBadge);
 function measuredExtent(width,height,dpr,zoom,preview){
  const expected=renderExtent(width,height,dpr,zoom,preview), maxEdge=Math.max(expected.w,expected.h);
  const key=[width,height,zoom>1.5].join(':');
  if(key!==lastAdaptiveKey){adaptiveEdge=null;cheapFrames=0;lastAdaptiveKey=key;}
  if(!preview||zoom<=1.5||adaptiveEdge===null)return expected;
  const edge=Math.min(maxEdge,adaptiveEdge),factor=edge/maxEdge;
  return {w:Math.max(1,Math.round(expected.w*factor)),h:Math.max(1,Math.round(expected.h*factor))};
 }
 function adapt(ms,width,height,w,h,preview){
  const expected=renderExtent(width,height,devicePixelRatio||1,zoom,preview),maxEdge=Math.max(expected.w,expected.h),edge=Math.max(w,h);
  if(!preview||zoom<=1.5){motionBadge.hidden=true;return;}
  motionBadge.hidden=edge>=maxEdge;
  canvas.dataset.previewLimit=String(edge);canvas.dataset.previewOriginalLimit=String(maxEdge);
  if(ms>34&&edge>280){adaptiveEdge=Math.max(280,Math.min(maxEdge,Math.floor(edge*Math.min(.88,Math.sqrt(26/ms))/8)*8));cheapFrames=0;}
  else if(ms<16&&edge<maxEdge){if(++cheapFrames>=24){adaptiveEdge=Math.min(maxEdge,edge+24);cheapFrames=0;}}
  else cheapFrames=0;
 }
 function previewAt(now){return cameraPreview({spin,goal:!!goal,pointers:pointer.size,now,motionUntil,zoom});}
 function continuousPreview(){return !!goal||pointer.size>0||(spin&&zoom>1.5);}
 function scheduleSettled(){
  if(settleTimer)clearTimeout(settleTimer);
  settleTimer=setTimeout(()=>{
   settleTimer=0;const now=performance.now();
   if(now<motionUntil){scheduleSettled();return;}
   // Timeout and quality decisions must consult the SAME execution clock.
   // An rAF timestamp describes an animation frame and can be older than
   // this timeout even when its callback actually runs after the deadline.
   if(!previewAt(now)&&(lastQuality==='interactive'||raf)){
    dirty=true;request();
   }
  },Math.max(0,motionUntil-performance.now())+2);
 }
 function holdMotion(now=performance.now(),duration=MOTION_SETTLE_MS){
  cancelPromotion('new motion');settleIntent=false;promotionFailed=false;
  motionUntil=Math.max(motionUntil,now+duration);scheduleSettled();
 }
 function ensureQualityReturn(){
  // A preview paint may itself finish AFTER its hold deadline, or a pending
  // timeout may have already fired before the paint. Whichever order occurs,
  // there must either be an outstanding wake or a requested full-quality draw.
  if(lastQuality!=='interactive'||continuousPreview())return;
  if(performance.now()>=motionUntil){dirty=true;request();}
  else if(!settleTimer)scheduleSettled();
 }
 let heightGrid=null,heightTex=null,heightStatus='new',hover=null,probe=null;
 let meanTemp=null,pressure=null,thermalAmplitude=0;
 // Null means "not observed": never manufacture a default snapshot for the map.
 function setClimate(temp,mbar){
  const valid=Number.isFinite(temp)&&Number.isFinite(mbar)&&mbar>=0;
  const t=valid?temp:null,p=valid?mbar:null;if(t===meanTemp&&p===pressure)return;
  meanTemp=t;pressure=p;thermalAmplitude=valid?surfaceAmplitude(p):0;
  if(mode==='thermal'){dirty=true;request();}
 }
 function setInstant(ms){
  if(!Number.isFinite(ms)||ms===solarInstant)return;
  // Playback or scrubbing may supply many clock frames in succession; ordinary
  // once-per-second live updates stay at their settled visual quality.
  const now=performance.now();if(now-lastInstantInput<135)holdMotion(now);lastInstantInput=now;
  solarInstant=ms;sun=solarAt(epoch,ms);dirty=true;request();
 }
 function buildHeightTexture(){if(!heightGrid||heightTex)return;heightTex=new Uint8ClampedArray(base.length);
   const palette=Array.from({length:1021},(_,i)=>heightColor(HEIGHT_ZERO+i*HEIGHT_STEP/4));
   for(let y=0;y<mh;y++){const lat=90-(y+.5)*180/mh;for(let x=0;x<mw;x++){
    const lon=(x+.5)*360/mw-180,h=heightAt(heightGrid,lat,lon),c=palette[clamp(Math.round((h-HEIGHT_ZERO)/(HEIGHT_STEP/4)),0,palette.length-1)],k=(y*mw+x)*4;
    heightTex[k]=c[0];heightTex[k+1]=c[1];heightTex[k+2]=c[2];
   }}
 }
 let heightTimer=0;
 function scheduleHeightRelease(){if(heightTimer)clearTimeout(heightTimer);heightTimer=setTimeout(()=>{heightTimer=0;if(mode!=='elevation')heightTex=null;},1200);}
 function ensureHeight(){
  if(heightStatus==='ready'){if(mode==='elevation')buildHeightTexture();return;}
  if(heightStatus!=='new')return;heightStatus='loading';onHeight(heightStatus);
  fetchHeight().then(grid=>{heightGrid=grid;if(mode==='elevation')buildHeightTexture();heightStatus='ready';onHeight(heightStatus);dirty=true;request();notifyProbe();
  }).catch(()=>{heightStatus='error';onHeight(heightStatus);dirty=true;request();notifyProbe();});
 }
 function pointAt(clientX,clientY){
  const rect=canvas.getBoundingClientRect(),r=Math.min(rect.width*.447,rect.height*.45)*zoom;if(r<=0)return null;
  const x=clientX-rect.left,y=clientY-rect.top;if(x<0||x>rect.width||y<0||y>rect.height)return null;
  const p=unproject((x-rect.width/2)/r,(rect.height/2-y)/r,tilt,yaw);
  return p?{...p,x,y,visible:true}:null;
 }
 function notifyProbe(){
  let p=probe;
  if(probe){const rect=canvas.getBoundingClientRect(),r=Math.min(rect.width*.447,rect.height*.45)*zoom,[x,y,z]=project(probe.lat,probe.lon,tilt,yaw),px=rect.width/2+x*r,py=rect.height/2-y*r;
   p={...probe,x:px,y:py,visible:z>0&&px>=0&&px<=rect.width&&py>=0&&py<=rect.height};
  }else if(hover)p=pointAt(hover.x,hover.y);
  if(!p){onProbe(null);return;}
  ensureHeight();onProbe({...p,pinned:!!probe,height:heightAt(heightGrid,p.lat,p.lon),heightStatus,sun,instant:solarInstant,impact:impactAt(p.lat,p.lon)});
 }
 function clearProbe(){probe=null;hover=null;notifyProbe();}
 function hoverAt(clientX,clientY){probe=null;hover={x:clientX,y:clientY};notifyProbe();}
 function pinAt(clientX,clientY){const p=pointAt(clientX,clientY);probe=p?{lat:p.lat,lon:p.lon}:null;hover=null;notifyProbe();}
 function pinCenter(){if(probe){clearProbe();return;}const r=canvas.getBoundingClientRect();setSpin(false);pinAt(r.left+r.width/2,r.top+r.height/2);}

 // Load local relief tiles only when close enough to benefit. One byte per pixel
 // in the retained cache; decode canvases are released immediately.
 let detailStatus='',lastScale='';
 // The next true source level is created from the same georeferenced original,
 // not from enlarging relief[]. Its worker starts only for the first needed
 // fine tile; no initial network request or whole-atlas decode.
 const fineLoader=createFineLoader(),fineCache=createDetailCache({load:fineLoader.load,onChange:()=>{dirty=true;request();}}),
  coarseCache=createDetailCache({level:DETAIL_LEVEL,limit:8,load:(i,wanted)=>fineLoader.coarse('../../../../../../assets/detail/'+Math.floor(i/4)+'-'+(i%4)+'.webp',wanted),onChange:()=>{dirty=true;request();}});
 let lastCoarseNeeded=new Uint8Array(8),lastFineNeeded=new Uint32Array(32),trimTimer=0,parkTimer=0,parked=false;
 function trimLater(){if(trimTimer||spin||continuousPreview())return;trimTimer=setTimeout(()=>{trimTimer=0;if(!spin&&!previewAt(performance.now())){allocation.trimCalls++;coarseCache.trimUnused(2);fineCache.trimUnused(2);}},3000)}
 function wakeCaches(){coarseCache.allowWarm();fineCache.allowWarm();if(trimTimer){clearTimeout(trimTimer);trimTimer=0;}}

 const previewController=createPreviewController({
  url:()=>new URL(window.q217WorkerUrl?new URL('preview-raster.js',window.q217WorkerUrl):new URL('./preview-raster.js',import.meta.url)),
  base,mw,mh,onTrace:()=>!!window.q240Tracing,
  onFailure:()=>{promotion=null;readyPromotion=null;settleIntent=false;promotionFailed=true;dirty=true;request();},
  onFrame:(result,input,latency)=>{
   const now=performance.now(),rect=canvas.parentElement.getBoundingClientRect();
   if(input.final){
    if(!promotionValid(input)||latency>500){promotion=null;readyPromotion=null;settleIntent=false;promotionFailed=true;dirty=true;request();return false;}
    readyPromotion={result,input,latency};promotionPeakHeld=Math.max(promotionPeakHeld,result.pixels.byteLength);dirty=true;request();return 'final-ready';
   }
   // Only one completed world-motion frame can paint; hard critical guard
   // (time/layer/zoom/viewport/selection/settled) plus bounded camera age.
   if(!canDraw()||!previewAt(now)||!worldWorkerEligible()||input.solarInstant!==solarInstant||input.zoom!==zoom||input.width!==rect.width||input.height!==rect.height||input.dpr!==(devicePixelRatio||1)||latency>180||Math.hypot(wrap(yaw-input.yaw),tilt-input.tilt)*input.screenR>input.width*.25){
    if(canDraw()){dirty=true;request();}return false;
   }
   const changed=dirty||yaw!==input.yaw||tilt!==input.tilt;
   paintWorker(result,input,latency);
   dirty=changed;ensureQualityReturn();trimLater();if(spin||goal||dirty||settleIntent)request();
   return true;
  }
 });
 function worldWorkerEligible(){return mode==='world'&&tex===base&&zoom>1.5&&!selected&&!goal&&!probe&&!hover&&coarseCache.tiles.filter(Boolean).length+fineCache.tiles.filter(Boolean).length<=8;}
 function paintWorker(result,input,latency){
 const commitStart=performance.now(),now=commitStart,preview=!input.final,quality=preview?'interactive':'settled',mode='world',thermal=false,heights=false;
 const {w,h,width,height,screenR,yaw,tilt,zoom,sun,solarInstant}=input,{needed,fineNeeded,finePixels,fineRequestedPixels,detailWeight,fineWeight,sz,sinTilt,iz,pxImpact,pyImpact,diameterPx,impactVisible,centerImpactIncidence,scarPixels}=result,scarMode=true;
 // Result owns a transferred RGBA array; only completed image resizes the
 // persistent Canvas, no partial blank frame while a worker job is pending.
 if(!(result.pixels instanceof ArrayBuffer)||result.pixels.byteLength!==w*h*4)throw Error('preview output bounds');
 const buffer=new ImageData(new Uint8ClampedArray(result.pixels),w,h);
 if(canvas.width!==w||canvas.height!==h){allocation.canvasResizes++;canvas.width=w;canvas.height=h;}
  const rasterTime=performance.now(),geometryTime=rasterTime-result.rasterMs,began=geometryTime-result.geometryMs;
 lastCoarseNeeded=needed;lastFineNeeded=fineNeeded;
 const coarseStats=coarseCache.update(needed),pending=coarseStats.loading>0,missing=coarseStats.failed>0,ready=coarseStats.ready;
 const fineStats=fineCache.update(fineNeeded),fineCoverage=fineRequestedPixels?finePixels/fineRequestedPixels:0,
   requestedTier=fineWeight>0?'mdim-12k':detailWeight>0?'mdim-6k':'overview',
   tier=finePixels>0?(finePixels===fineRequestedPixels?'mdim-12k':'mixed'):(ready>0?'mdim-6k':'overview'),
   status=detailWeight<=0?'global':pending||fineStats.loading>0?'loading':
     missing||fineStats.failed>0||fineStats.limited>0||(fineWeight>0&&fineCoverage<1)?'partial':'ready',
   sourceName=tier==='mdim-12k'?'MDIM 2.1 / 12K':tier==='mixed'?'MDIM 2.1 / 6K + 12K':tier==='mdim-6k'?'MDIM 2.1 / 6K':'Viking';
 announceDetail(status,{requestedTier,tier,source:sourceName,sourcePixelKm:sourcePixelKm(tier),
   fineCoverage,fineWeight,fineTiles:fineStats.ready,fineNeeded:fineStats.requested,fineCache:fineStats.cached,
   fineCacheBytes:fineStats.bytes,fineInflight:fineStats.inflight,worker:fineLoader.mode});
 announceScale(width,height,screenR);
 canvas.dataset.detailTiles=String(ready+fineStats.ready);canvas.dataset.layer=mode;
 canvas.dataset.detailLevel=tier;canvas.dataset.detailRequested=requestedTier;canvas.dataset.detailStatus=status;
 canvas.dataset.detailFineTiles=String(fineStats.ready);canvas.dataset.detailFineNeeded=String(fineStats.requested);
 canvas.dataset.detailFineCoverage=String(fineCoverage);canvas.dataset.detailFineWeight=String(fineWeight);
 canvas.dataset.detailFineCache=String(fineStats.cached);canvas.dataset.detailFineBytes=String(fineStats.bytes);
 canvas.dataset.detailFineInflight=String(fineStats.inflight);canvas.dataset.detailWorker=fineLoader.mode;
 canvas.dataset.kmPerCssPixel=String(MAP_RADIUS_KM/screenR);canvas.dataset.sourcePixelKm=String(sourcePixelKm(tier));
 canvas.dataset.sunLon=String(sun.lon);canvas.dataset.sunLat=String(sun.lat);canvas.dataset.solarInstant=String(solarInstant);
 canvas.dataset.centerIncidence=String(sz);onSun(sun,localSolarTime(yaw/R,sun));
 canvas.dataset.impactOverlay=scarMode?'relief':'outline';canvas.dataset.impactVisible=String(impactVisible);
 canvas.dataset.impactDiameterPx=String(diameterPx);canvas.dataset.impactX=String(pxImpact);canvas.dataset.impactY=String(pyImpact);
 canvas.dataset.impactIncidence=String(centerImpactIncidence);canvas.dataset.impactPixels=String(scarPixels);
 const [fx,fy,fz]=project(FRACTURE_SITE.lat,FRACTURE_SITE.lon,tilt,yaw),fxp=width/2+fx*screenR,fyp=height/2-fy*screenR;
 onImpact({impact:{x:pxImpact,y:pyImpact,visible:impactVisible,diameterPx},
   fracture:{x:fxp,y:fyp,visible:fz>.14&&fxp>=7&&fxp<=width-7&&fyp>=7&&fyp<=height-7}});
 if(thermal){
  canvas.dataset.thermalKernel=meanTemp===null?'no-data':'surface-v1';
  canvas.dataset.thermalUnits='C';
  canvas.dataset.centerThermalC=meanTemp===null?'':String(surfaceTemperature(meanTemp,surfaceLatitudePart(sinTilt),thermalAmplitude,sz));
 }else if(canvas.hasAttribute('data-thermal-kernel')){
  delete canvas.dataset.thermalKernel;delete canvas.dataset.thermalUnits;delete canvas.dataset.centerThermalC;
 }
 const uiTime=performance.now();ctx.putImageData(buffer,0,0);const blitTime=performance.now();
 // At smaller scales the separate locator is all that stays legible. Where the
 // physical rim can be resolved, a dashed cartographic outline indicates the
 // scenario overlay without painting a fictitious elevation/temperature value.
 if(!scarMode&&iz>0&&diameterPx>=1.8&&pxImpact+diameterPx>=0&&pxImpact-diameterPx<=width&&pyImpact+diameterPx>=0&&pyImpact-diameterPx<=height){
  ctx.save();ctx.setTransform(w/width,0,0,h/height,0,0);ctx.beginPath();let drawing=false;
  for(let j=0;j<=60;j++){
   const p=rimPoint(j*T/60),[x,y,z]=project(p.lat,p.lon,tilt,yaw);
   if(z<=0){drawing=false;continue;}
   const px=width/2+x*screenR,py=height/2-y*screenR;
   if(drawing)ctx.lineTo(px,py);else ctx.moveTo(px,py);drawing=true;
  }
  ctx.strokeStyle='rgba(25,27,30,.8)';ctx.lineWidth=2;ctx.stroke();
  ctx.strokeStyle='#e8ca98';ctx.lineWidth=1;ctx.setLineDash([2,2]);ctx.stroke();ctx.restore();
 }
 if(thermal&&meanTemp!==null&&!pointer.size&&!goal&&now>=motionUntil){
  const labels=isothermLabels({mean:meanTemp,amplitude:thermalAmplitude,sun,tilt,yaw,width,height,radius:screenR,project});
  ctx.save();ctx.setTransform(w/width,0,0,h/height,0,0);ctx.textAlign='center';ctx.textBaseline='middle';
  ctx.font='600 11px ui-monospace, monospace';ctx.lineJoin='round';ctx.lineWidth=3.5;
  for(const label of labels){
   const text=String(label.value).replace('-','−')+'°',j=thermalIndex(label.value);
   ctx.strokeStyle='rgb('+THERMAL_LUT[j]+','+THERMAL_LUT[j+1]+','+THERMAL_LUT[j+2]+')';
   ctx.fillStyle=label.value<-70?'#f0eef2':'#182930';
   ctx.strokeText(text,label.x,label.y);ctx.fillText(text,label.x,label.y);
  }ctx.restore();
 }
 coord.textContent=Math.abs(tilt/R).toFixed(1)+'° '+(tilt>=0?'С':'Ю')+'  /  '+Math.abs(yaw/R).toFixed(1)+'° '+(yaw>=0?'В':'З');
 if(selected){const [x,y,z]=project(selected.lat,selected.lon,tilt,yaw);const px=width/2+x*screenR,py=height/2-y*screenR;marker.hidden=selected.id===IMPACT_SITE.id||selected.id===FRACTURE_SITE.id||(mode==='environment'&&SITES.includes(selected))||z<.15||px<5||px>width-5||py<5||py>height-5;marker.style.left=px+'px';marker.style.top=py+'px';name.textContent=selected.name;}else marker.hidden=true;
 if(mode==='environment')onPoints(SITES.map(site=>{const [x,y,z]=project(site.lat,site.lon,tilt,yaw),px=width/2+x*screenR,py=height/2-y*screenR;return {x:px,y:py,visible:z>.14&&px>=16&&px<=width-16&&py>=26&&py<=height-22};}));
 notifyProbe();painted=input.submittedAt;dirty=false;lastQuality=quality;
 canvas.dataset.renderMode=quality;canvas.dataset.renderWidth=String(w);canvas.dataset.renderHeight=String(h);
 canvas.dataset.geometryMs=(geometryTime-began).toFixed(3);canvas.dataset.rasterMs=(rasterTime-geometryTime).toFixed(3);canvas.dataset.uiMs=(uiTime-rasterTime).toFixed(3);canvas.dataset.blitMs=(blitTime-uiTime).toFixed(3);
 canvas.dataset.renderReason=!preview?'settled':pointer.size?'pointer':goal?'focus':now<motionUntil?'hold':'spin';
 canvas.dataset.renderHoldMs=String(Math.max(0,Math.ceil(motionUntil-performance.now())));
 canvas.dataset.renderPointers=String(pointer.size);canvas.dataset.renderSpin=String(spin);
 canvas.dataset.renderSerial=String(++renderSerial);const duration=performance.now()-began;canvas.dataset.renderMs=duration.toFixed(2);adapt(duration,width,height,w,h,preview);canvas.dataset.previewRenderer=input.final?'worker-final':'worker';canvas.dataset.previewWorkerId=String(result.id);canvas.dataset.previewWorkerLatency=String(latency.toFixed(2));
 if(window.q240Tracing)performance.measure(input.final?'q252:final-commit':'q246:worker-commit',{start:commitStart,end:performance.now()});
 }
 function dispatchPreview(input){
 input.submittedAt=performance.now();const state=previewController.submit(input,coarseCache.tiles,fineCache.tiles);
 if(state==='submitted'){dirty=false;geom=null;buffer=null;geoKey='';shapeKey='';return true;}
 if(state==='busy')return true;return false;
 }
 let promotion=null,readyPromotion=null,settleIntent=false,promotionFailed=false,promotionCapRejects=0,promotionCanceled=0,promotionPeakHeld=0;
 function finalEligible(){return mode==='world'&&tex===base&&zoom>1.5&&!selected&&!goal&&!probe&&!spin&&!pointer.size&&coarseCache.tiles.filter(Boolean).length+fineCache.tiles.filter(Boolean).length<=8;}
 function promotionValid(input){
  const rect=canvas.parentElement.getBoundingClientRect();
  return canDraw()&&finalEligible()&&input.solarInstant===solarInstant&&input.yaw===yaw&&input.tilt===tilt&&input.zoom===zoom&&input.width===rect.width&&input.height===rect.height&&input.dpr===(devicePixelRatio||1)&&input.hold===motionUntil&&input.workerUrl===window.q217WorkerUrl&&previewController.matchesTiles(coarseCache.tiles,fineCache.tiles);
 }
 function cancelPromotion(reason){
  if(readyPromotion)previewController.recordFinalCancel();
  if(promotion||readyPromotion){promotionCanceled++;promotion=null;readyPromotion=null;if(previewController.finalActive)previewController.terminate(reason);}
 }
 function handlePromotion(now,preview){
  if(promotion){
   if(!promotionValid(promotion)){cancelPromotion('final state changed');dirty=true;settleIntent=false;}
   else if(readyPromotion){
    promotionPeakHeld=Math.max(promotionPeakHeld,readyPromotion.result.pixels.byteLength);
    if(now<motionUntil){ensureQualityReturn();return true;}
    const {result,input,latency}=readyPromotion;promotion=null;readyPromotion=null;settleIntent=false;
    try{paintWorker(result,input,latency);previewController.recordFinalCommit();trimLater();return true;}
    catch{
     // If Canvas/UI commit itself failed, fall through to original full main
     // draw in this SAME rAF callback. No partial image is presented.
     previewController.recordFinalCancel();previewController.terminate('final commit fault');promotionFailed=true;dirty=true;return false;
    }
   }else{ensureQualityReturn();return true;}
  }
  if(lastQuality!=='interactive'||promotionFailed||!finalEligible()||(!settleIntent&&preview))return false;
  if(previewController.active){if(settleIntent)return true;return false;}
  const rect=canvas.parentElement.getBoundingClientRect(),width=rect.width,height=rect.height,dpr=devicePixelRatio||1;
  const {w,h}=measuredExtent(width,height,dpr,zoom,false),screenR=Math.min(width*.447,height*.45)*zoom,r=screenR*(w/width);
  // Do not change the original settled extent to fit the budget.
  if(!width||!height||w*h>600000||Math.max(w,h)>1600){promotionCapRejects++;promotionFailed=true;settleIntent=false;return false;}
  const input={final:true,w,h,width,height,dpr,screenR,r,tilt,yaw,zoom,sun,solarInstant,impactTint,hold:motionUntil,workerUrl:window.q217WorkerUrl,trace:!!window.q240Tracing,submittedAt:now};
  const state=previewController.submit(input,coarseCache.tiles,fineCache.tiles);
  if(state==='submitted'){promotion=input;dirty=false;geom=null;buffer=null;geoKey=shapeKey='';ensureQualityReturn();return true;}
  if(state==='busy'){dirty=true;request();return true;}
  promotionFailed=true;settleIntent=false;return false;
 }
 function parkLater(){if(parkTimer)return;parkTimer=setTimeout(()=>{parkTimer=0;if(canDraw())return;parked=true;cancelPromotion('park');settleIntent=false;previewController.terminate('park');fineLoader.setMotion(false);allocation.parkCalls++;geom=null;buffer=null;geoKey='';shapeKey='';canvas.width=canvas.height=1;lastCoarseNeeded=new Uint8Array(8);lastFineNeeded=new Uint32Array(32);coarseCache.update(lastCoarseNeeded);fineCache.update(lastFineNeeded);coarseCache.trimUnused(2);fineCache.trimUnused(2);if(mode!=='elevation')heightTex=null;dirty=true;},1200)}
 registerResource('globe',()=>{const c=coarseCache.summary(lastCoarseNeeded),f=fineCache.summary(lastFineNeeded);return {parked,baseBytes:base.byteLength,overlayBytes:tex===base?0:tex.byteLength,heightGridBytes:heightGrid?.byteLength||0,heightTextureBytes:heightTex?.byteLength||0,geometryBytes:Object.values(geom||{}).reduce((n,v)=>n+(ArrayBuffer.isView(v)?v.byteLength:0),0),imageDataBytes:buffer?.data.byteLength||0,canvasBytes:canvas.width*canvas.height*4,coarse:c,fine:f,decode:fineLoader.stats(),allocation:{...allocation},previewWorker:{...previewController.stats(),promotionActive:!!promotion,readyPromotion:!!readyPromotion,promotionHeldBytes:readyPromotion?.result.pixels.byteLength||0,promotionPeakHeld,promotionCapRejects,promotionCanceled},canvas:[canvas.width,canvas.height]}});
 function announceDetail(status,meta){
  const key=[status,meta.requestedTier,meta.tier,meta.fineTiles,meta.fineNeeded,
   Math.round(meta.fineCoverage*100),meta.fineCache,meta.worker,Math.round(meta.fineWeight*100)].join(':');
  if(key===detailStatus)return;detailStatus=key;onDetail(status,meta);
 }
 function announceScale(width,height,screenR){
  const key=[width,height,zoom].join(':');if(key===lastScale)return;lastScale=key;
  onViewScale({kmPerCssPixel:MAP_RADIUS_KM/screenR,maxZoom:MAX_ZOOM,zoom});
 }
 function setSpin(next){
  if(spin===next)return;spin=next;onRotation(spin);
  if(!spin&&lastQuality==='interactive')holdMotion(performance.now(),110);
  dirty=true;request();
 }
 function setZoom(v,moving=false){
  const next=clamp(v,MIN_ZOOM,MAX_ZOOM);if(next===zoom)return false;
  zoom=next;if(moving)holdMotion();dirty=true;onZoom(zoom);request();return true;
 }
 function siteState(sites,{drawRegionalPatches:patches=true}={}){
 // In v4 a site's stock belongs to a 1 m² test column: it is not evidence
 // for a lake, ice sheet or living landscape surrounding that location.
 const k=patches?sites.map(s=>[Math.round(s.water*240),Math.round(s.life*240),+s.settled].join(',')).join('/'):'columns-only';
 if(k!==lastOverlay){if(patches)paintRegions(sites);else tex=base;lastOverlay=k;dirty=true;request();}
 }
 let shapeKey='';const allocation={geometryAllocations:0,geometryBytesAllocated:0,imageAllocations:0,imageBytesAllocated:0,canvasResizes:0,shapeReuses:0,geometryCalls:0,geometryHits:0,trimCalls:0,parkCalls:0};
 function geometry(w,h,r,b,preview){allocation.geometryCalls++;
 const key=[w,h,r,b].join(',');if(key===geoKey){allocation.geometryHits++;return;}geoKey=key;
 const n=w*h,shape=[w,h,r].join(','),sameShape=!!geom&&!!buffer&&shape===shapeKey&&geom.capacity>=n&&(preview||n>=geom.capacity/3.5);shapeKey=shape;if(sameShape)allocation.shapeReuses++;
 // Dragging or zooming changes the camera geometry on every moving frame.
 // Retain the typed-array storage across camera changes instead of repeatedly
 // allocating up to eight large arrays and an RGBA buffer. Shrink only when
 // a genuinely smaller stationary viewport (e.g. fullscreen exit) settles.
 if(!geom||geom.capacity<n||(!preview&&n<geom.capacity/3.5)){
  allocation.geometryAllocations++;allocation.geometryBytesAllocated+=n*32;geom={capacity:n,idx:new Int32Array(n),rows:new Int32Array(n),us:new Float32Array(n),vs:new Float32Array(n),
    nx:new Float32Array(n),ny:new Float32Array(n),nz:new Float32Array(n),rim:new Float32Array(n),count:0};
 }
 if(!buffer||buffer.width!==w||buffer.height!==h){allocation.imageAllocations++;allocation.imageBytesAllocated+=w*h*4;buffer=ctx.createImageData(w,h);}
 else if(!sameShape)buffer.data.fill(0); // every pixel outside the newly projected disk stays transparent
 const {idx,rows,us,vs,nx,ny,nz,rim}=geom;
 const ct=Math.cos(b),st=Math.sin(b);let count=0;
 for(let yy=Math.max(0,Math.floor(h/2-r));yy<Math.min(h,Math.ceil(h/2+r));yy++){
 const y=(h/2-yy-.5)/r;if(Math.abs(y)>=1)continue;const half=r*Math.sqrt(1-y*y);
 let first=Math.max(0,Math.floor(w/2-half)),last=Math.min(w,Math.ceil(w/2+half))-1;
 // Strip at most the raster boundary pixels, preserving the original strict rr<1 rule.
 while(first<=last){const x=(first+.5-w/2)/r;if(x*x+y*y<1)break;first++;}
 while(last>=first){const x=(last+.5-w/2)/r;if(x*x+y*y<1)break;last--;}
 if(first>last)continue;
 const start=count,length=last-first+1,symmetric=first+last===w-1;
 const leftEnd=symmetric?Math.floor((w-1)/2):last;
 for(let xx=first;xx<=leftEnd;xx++){
   const x=(xx+.5-w/2)/r,rr=x*x+y*y,z=Math.sqrt(1-rr),lat=Math.asin(clamp(y*ct+z*st,-1,1)),a=Math.atan2(x,z*ct-y*st)/T,
    i=start+xx-first,j=start+(w-1-xx)-first;
   vs[i]=.5-lat/Math.PI;rows[i]=clamp(Math.floor(vs[i]*mh),0,mh-1)*mw;us[i]=(.5+a)*mw;
   if(!sameShape){const rimv=Math.pow(1-z,3.8),alpha=clamp((1-Math.sqrt(rr))*r*255,0,255);idx[i]=(yy*w+xx)*4;nx[i]=x;ny[i]=y;nz[i]=z;rim[i]=rimv;buffer.data[idx[i]+3]=alpha;}
   // x and -x have identical z, latitude, alpha and rim. Preserve row-major
   // array indexing so render order, cache counts, texture and outline stay exact.
   if(symmetric&&j!==i){vs[j]=vs[i];rows[j]=rows[i];us[j]=(.5-a)*mw;
    if(!sameShape){idx[j]=(yy*w+w-1-xx)*4;nx[j]=-x;ny[j]=y;nz[j]=z;rim[j]=rim[i];buffer.data[idx[j]+3]=buffer.data[idx[i]+3];}}
 }
 count+=length;
 }geom.count=count;}
 function canDraw(){
 if(document.hidden)return false;
 if(document.fullscreenElement?.contains(canvas)||canvas.closest('.is-expanded'))return true;
 const r=canvas.getBoundingClientRect();return r.width>0&&r.height>0&&r.bottom>0&&r.top<innerHeight&&r.right>0&&r.left<innerWidth;
 }
 function draw(frameTime){raf=0;if(!canDraw()){prev=0;parkLater();return;}if(parked){parked=false;dirty=true;wakeCaches();}
 // rAF time is used only to integrate animation. Timers, input holds, quality
 // and pacing are based on performance.now() at actual callback execution.
 const dt=prev?Math.max(0,Math.min(.075,(frameTime-prev)/1000)):0;prev=frameTime;
 if(goal){const f=rm.matches?1:1-Math.exp(-dt*10);yaw=wrap(yaw+wrap(goal.yaw-yaw)*f);tilt+=(goal.tilt-tilt)*f;dirty=true;if(Math.abs(wrap(goal.yaw-yaw))+Math.abs(goal.tilt-tilt)<.001){yaw=goal.yaw;tilt=goal.tilt;goal=null;holdMotion();}}
 else if(spin&&!pointer.size){yaw=wrap(yaw+dt*.038);dirty=true;}
 const now=performance.now(),preview=previewAt(now),moving=preview||spin,quality=preview?'interactive':'settled';
 if(quality!==lastQuality)dirty=true;
 if(handlePromotion(now,preview))return;if(moving)wakeCaches();fineLoader.setMotion(moving);
 if(dirty&&(!painted||!moving||now-painted>=(preview?MOTION_FRAME_MS:45))){
 const rect=canvas.parentElement.getBoundingClientRect(),width=rect.width,height=rect.height;
 if(width&&height){
 const began=performance.now(),{w,h}=measuredExtent(width,height,devicePixelRatio||1,zoom,preview);
 const screenR=Math.min(width*.447,height*.45)*zoom,r=screenR*(w/width);
 if(preview&&worldWorkerEligible()&&dispatchPreview({w,h,width,height,screenR,r,tilt,yaw,zoom,sun,solarInstant,impactTint,dpr:devicePixelRatio||1,trace:!!window.q240Tracing})){
  ensureQualityReturn();trimLater();if(spin||goal||dirty)request();return;
 }
 if(previewController.active)previewController.terminate('main full or incompatible');
 if(canvas.width!==w||canvas.height!==h){allocation.canvasResizes++;canvas.width=w;canvas.height=h;}
 geometry(w,h,r,tilt,preview);const geometryTime=performance.now();const {idx,rows,us,vs,nx,ny,nz,rim,count}=geom,dest=buffer.data,offset=yaw/T*mw+mw;
 const heights=mode==='elevation'&&!!heightTex,thermal=mode==='thermal',detailWeight=clamp((zoom-1.42)/.55,0,1),
   fineWeight=detailWeight>0?fineBlend(r):0,needed=new Uint8Array(8),fineNeeded=new Uint32Array(FINE_LEVEL.columns*FINE_LEVEL.rows),
   detailData=coarseCache.tiles,fineData=fineCache.tiles,source=heights?heightTex:thermal?base:tex;
 let finePixels=0,fineRequestedPixels=0;
 const [sx,sy,sz]=project(sun.lat,sun.lon,tilt,yaw);
 const cosTilt=Math.cos(tilt),sinTilt=Math.sin(tilt);
 // Geographically locked scenario scar. Only the photographic world/environment
 // modes paint the artistic relief. Scientific colour scales keep their original
 // meaning; those modes receive a separate schematic contour after rasterization.
 const frame=impactFrame(project,tilt,yaw),[ix,iy,iz]=frame.center,[iex,iey,iez]=frame.east,[inx,iny,inz]=frame.north;
 const pxImpact=width/2+ix*screenR,pyImpact=height/2-iy*screenR,diameterPx=2*screenR*IMPACT_RIM_SIN,
   envelope=scarSupport*screenR,impactVisible=iz>.14&&pxImpact>=7&&pxImpact<=width-7&&pyImpact>=7&&pyImpact<=height-7,
   scarMode=mode==='world'||mode==='environment',
   scarLayer=scarMode&&iz>-scarSupport&&pxImpact+envelope>=0&&pxImpact-envelope<=width&&pyImpact+envelope>=0&&pyImpact-envelope<=height,
   scar=scarLayer?impactPatch():null,
   sunEast=sx*iex+sy*iey+sz*iez,sunNorth=sx*inx+sy*iny+sz*inz,centerImpactIncidence=sx*ix+sy*iy+sz*iz;
 let scarPixels=0;
 for(let i=0;i<count;i++){
  let u=us[i]+offset;if(u>=mw)u-=mw;if(u>=mw)u-=mw;
  const x=u|0,f=u-x,k=(rows[i]+x)*4,k2=x===mw-1?k-(mw-1)*4:k+4,
    v=clamp(vs[i]*mh,0,mh-1),fy=v-(v|0),rowOffset=rows[i]<(mh-1)*mw?mw*4:0,
    k3=k+rowOffset,k4=k2+rowOffset,p=idx[i];
  const incidence=nx[i]*sx+ny[i]*sy+nz[i]*sz,positiveIncidence=Math.max(0,incidence),illum=Math.sqrt(positiveIncidence),
    twilight=clamp((incidence+.10)/.10,0,1),
    haze=rim[i]*(heights?.015:.06+.42*positiveIncidence);
  let l=heights?.67+.35*illum:.14+.08*twilight+.84*illum;
  const r1=source[k]+(source[k2]-source[k])*f,g1=source[k+1]+(source[k2+1]-source[k+1])*f,b1=source[k+2]+(source[k2+2]-source[k+2])*f;
  let red=r1+(source[k3]+(source[k4]-source[k3])*f-r1)*fy,
    green=g1+(source[k3+1]+(source[k4+1]-source[k3+1])*f-g1)*fy,
    blue=b1+(source[k3+2]+(source[k4+2]-source[k3+2])*f-b1)*fy;
  let bump=0;
  if(detailWeight>0){
   const lu=u/mw,lv=vs[i];let residual;
   if(fineWeight>0){
    fineRequestedPixels++;
    // Fine dimensions are exactly 2× coarse. IEEE multiplication by 0.5
    // preserves the original product rounding for normal finite coordinates.
    // The lower polar clamp is intentionally applied again at 3071.
    const xx=((lu+1)-1)*12288,yy=clamp(lv*6144,0,6143),fine=pairFine(fineData,fineNeeded,xx,yy,lu,lv);
    if(fine===fine){
     finePixels++;
     residual=fineWeight>=1?fine:blendRelief(pairCoarse(detailData,needed,xx*.5,Math.min(3071,yy*.5),lu,lv),fine,fineWeight);
    }else residual=pairCoarse(detailData,needed,xx*.5,Math.min(3071,yy*.5),lu,lv);
   }else residual=pairCoarse(detailData,needed,((lu+1)-1)*6144,clamp(lv*3072,0,3071),lu,lv);
   bump=(residual-128)*detailWeight*(heights?.55:1.25);
  }
  if(scar&&Math.abs(nx[i]-ix)<=scarSupport&&Math.abs(ny[i]-iy)<=scarSupport&&Math.abs(nz[i]-iz)<=scarSupport){
   const ex=(nx[i]*iex+ny[i]*iey+nz[i]*iez)/IMPACT_RIM_SIN,north=(nx[i]*inx+ny[i]*iny+nz[i]*inz)/IMPACT_RIM_SIN;
   sampleImpact(scar,ex,north,scarScratch);
   const a=scarScratch[0],tone=scarScratch[1],replace=scarScratch[4];
   if(a>0){
    // Retain original regional hue and blend roughness back outside the rim.
    red+=( (red+(impactTint[0]-red)*replace)*tone-red)*a;
    green+=((green+(impactTint[1]-green)*replace)*tone-green)*a;
    blue+=((blue+(impactTint[2]-blue)*replace)*tone-blue)*a;
    bump*=1-a*replace*.9;
    const sunRelief=impactIncidence(incidence,scarScratch[2],scarScratch[3],sunEast,sunNorth),
     shaded=.14+.08*clamp((sunRelief+.10)/.10,0,1)+.84*Math.sqrt(Math.max(0,sunRelief));
    l+=(shaded-l)*a;scarPixels++;
   }
  }
  if(thermal){
   if(meanTemp===null){dest[p]=dest[p+1]=dest[p+2]=72+(red+green+blue)/12;continue;}
   const sinLat=clamp(ny[i]*cosTilt+nz[i]*sinTilt,-1,1);
   const t=surfaceTemperature(meanTemp,surfaceLatitudePart(sinLat),thermalAmplitude,clamp(incidence,-1,1));
   const j=thermalIndex(t);
   // The colour is the temperature, not irradiance. No second solar shading
   // is applied. A low-contrast local image contribution preserves landmarks.
   const terrain=clamp((.31*red+.56*green+.13*blue-87)*.15+bump*.34,-18,18);
   const ink=isothermInk(t,thermalAmplitude,sinLat,nx[i],ny[i],nz[i],sx,sy,sz,cosTilt,sinTilt,screenR);
   const stroke=t<-70?213:28; // contrasting cartographic ink; does not encode a second quantity
   dest[p]=(THERMAL_LUT[j]+terrain)*(1-ink)+stroke*ink;
   dest[p+1]=(THERMAL_LUT[j+1]+terrain)*(1-ink)+stroke*ink;
   dest[p+2]=(THERMAL_LUT[j+2]+terrain)*(1-ink)+stroke*ink;
  }else{
   dest[p]=(red+bump)*l+183*haze;dest[p+1]=(green+bump)*l+82*haze;dest[p+2]=(blue+bump)*l+38*haze;
  }
 }
 const rasterTime=performance.now();
 lastCoarseNeeded=needed;lastFineNeeded=fineNeeded;
 const coarseStats=coarseCache.update(needed),pending=coarseStats.loading>0,missing=coarseStats.failed>0,ready=coarseStats.ready;
 const fineStats=fineCache.update(fineNeeded),fineCoverage=fineRequestedPixels?finePixels/fineRequestedPixels:0,
   requestedTier=fineWeight>0?'mdim-12k':detailWeight>0?'mdim-6k':'overview',
   tier=finePixels>0?(finePixels===fineRequestedPixels?'mdim-12k':'mixed'):(ready>0?'mdim-6k':'overview'),
   status=detailWeight<=0?'global':pending||fineStats.loading>0?'loading':
     missing||fineStats.failed>0||fineStats.limited>0||(fineWeight>0&&fineCoverage<1)?'partial':'ready',
   sourceName=tier==='mdim-12k'?'MDIM 2.1 / 12K':tier==='mixed'?'MDIM 2.1 / 6K + 12K':tier==='mdim-6k'?'MDIM 2.1 / 6K':'Viking';
 announceDetail(status,{requestedTier,tier,source:sourceName,sourcePixelKm:sourcePixelKm(tier),
   fineCoverage,fineWeight,fineTiles:fineStats.ready,fineNeeded:fineStats.requested,fineCache:fineStats.cached,
   fineCacheBytes:fineStats.bytes,fineInflight:fineStats.inflight,worker:fineLoader.mode});
 announceScale(width,height,screenR);
 canvas.dataset.detailTiles=String(ready+fineStats.ready);canvas.dataset.layer=mode;
 canvas.dataset.detailLevel=tier;canvas.dataset.detailRequested=requestedTier;canvas.dataset.detailStatus=status;
 canvas.dataset.detailFineTiles=String(fineStats.ready);canvas.dataset.detailFineNeeded=String(fineStats.requested);
 canvas.dataset.detailFineCoverage=String(fineCoverage);canvas.dataset.detailFineWeight=String(fineWeight);
 canvas.dataset.detailFineCache=String(fineStats.cached);canvas.dataset.detailFineBytes=String(fineStats.bytes);
 canvas.dataset.detailFineInflight=String(fineStats.inflight);canvas.dataset.detailWorker=fineLoader.mode;
 canvas.dataset.kmPerCssPixel=String(MAP_RADIUS_KM/screenR);canvas.dataset.sourcePixelKm=String(sourcePixelKm(tier));
 canvas.dataset.sunLon=String(sun.lon);canvas.dataset.sunLat=String(sun.lat);canvas.dataset.solarInstant=String(solarInstant);
 canvas.dataset.centerIncidence=String(sz);onSun(sun,localSolarTime(yaw/R,sun));
 canvas.dataset.impactOverlay=scarMode?'relief':'outline';canvas.dataset.impactVisible=String(impactVisible);
 canvas.dataset.impactDiameterPx=String(diameterPx);canvas.dataset.impactX=String(pxImpact);canvas.dataset.impactY=String(pyImpact);
 canvas.dataset.impactIncidence=String(centerImpactIncidence);canvas.dataset.impactPixels=String(scarPixels);
 const [fx,fy,fz]=project(FRACTURE_SITE.lat,FRACTURE_SITE.lon,tilt,yaw),fxp=width/2+fx*screenR,fyp=height/2-fy*screenR;
 onImpact({impact:{x:pxImpact,y:pyImpact,visible:impactVisible,diameterPx},
   fracture:{x:fxp,y:fyp,visible:fz>.14&&fxp>=7&&fxp<=width-7&&fyp>=7&&fyp<=height-7}});
 if(thermal){
  canvas.dataset.thermalKernel=meanTemp===null?'no-data':'surface-v1';
  canvas.dataset.thermalUnits='C';
  canvas.dataset.centerThermalC=meanTemp===null?'':String(surfaceTemperature(meanTemp,surfaceLatitudePart(sinTilt),thermalAmplitude,sz));
 }else if(canvas.hasAttribute('data-thermal-kernel')){
  delete canvas.dataset.thermalKernel;delete canvas.dataset.thermalUnits;delete canvas.dataset.centerThermalC;
 }
 const uiTime=performance.now();ctx.putImageData(buffer,0,0);const blitTime=performance.now();
 // At smaller scales the separate locator is all that stays legible. Where the
 // physical rim can be resolved, a dashed cartographic outline indicates the
 // scenario overlay without painting a fictitious elevation/temperature value.
 if(!scarMode&&iz>0&&diameterPx>=1.8&&pxImpact+diameterPx>=0&&pxImpact-diameterPx<=width&&pyImpact+diameterPx>=0&&pyImpact-diameterPx<=height){
  ctx.save();ctx.setTransform(w/width,0,0,h/height,0,0);ctx.beginPath();let drawing=false;
  for(let j=0;j<=60;j++){
   const p=rimPoint(j*T/60),[x,y,z]=project(p.lat,p.lon,tilt,yaw);
   if(z<=0){drawing=false;continue;}
   const px=width/2+x*screenR,py=height/2-y*screenR;
   if(drawing)ctx.lineTo(px,py);else ctx.moveTo(px,py);drawing=true;
  }
  ctx.strokeStyle='rgba(25,27,30,.8)';ctx.lineWidth=2;ctx.stroke();
  ctx.strokeStyle='#e8ca98';ctx.lineWidth=1;ctx.setLineDash([2,2]);ctx.stroke();ctx.restore();
 }
 if(thermal&&meanTemp!==null&&!pointer.size&&!goal&&now>=motionUntil){
  const labels=isothermLabels({mean:meanTemp,amplitude:thermalAmplitude,sun,tilt,yaw,width,height,radius:screenR,project});
  ctx.save();ctx.setTransform(w/width,0,0,h/height,0,0);ctx.textAlign='center';ctx.textBaseline='middle';
  ctx.font='600 11px ui-monospace, monospace';ctx.lineJoin='round';ctx.lineWidth=3.5;
  for(const label of labels){
   const text=String(label.value).replace('-','−')+'°',j=thermalIndex(label.value);
   ctx.strokeStyle='rgb('+THERMAL_LUT[j]+','+THERMAL_LUT[j+1]+','+THERMAL_LUT[j+2]+')';
   ctx.fillStyle=label.value<-70?'#f0eef2':'#182930';
   ctx.strokeText(text,label.x,label.y);ctx.fillText(text,label.x,label.y);
  }ctx.restore();
 }
 coord.textContent=Math.abs(tilt/R).toFixed(1)+'° '+(tilt>=0?'С':'Ю')+'  /  '+Math.abs(yaw/R).toFixed(1)+'° '+(yaw>=0?'В':'З');
 if(selected){const [x,y,z]=project(selected.lat,selected.lon,tilt,yaw);const px=width/2+x*screenR,py=height/2-y*screenR;marker.hidden=selected.id===IMPACT_SITE.id||selected.id===FRACTURE_SITE.id||(mode==='environment'&&SITES.includes(selected))||z<.15||px<5||px>width-5||py<5||py>height-5;marker.style.left=px+'px';marker.style.top=py+'px';name.textContent=selected.name;}else marker.hidden=true;
 if(mode==='environment')onPoints(SITES.map(site=>{const [x,y,z]=project(site.lat,site.lon,tilt,yaw),px=width/2+x*screenR,py=height/2-y*screenR;return {x:px,y:py,visible:z>.14&&px>=16&&px<=width-16&&py>=26&&py<=height-22};}));
 notifyProbe();painted=now;dirty=false;lastQuality=quality;
 canvas.dataset.renderMode=quality;canvas.dataset.renderWidth=String(w);canvas.dataset.renderHeight=String(h);
 canvas.dataset.geometryMs=(geometryTime-began).toFixed(3);canvas.dataset.rasterMs=(rasterTime-geometryTime).toFixed(3);canvas.dataset.uiMs=(uiTime-rasterTime).toFixed(3);canvas.dataset.blitMs=(blitTime-uiTime).toFixed(3);
 canvas.dataset.renderReason=!preview?'settled':pointer.size?'pointer':goal?'focus':now<motionUntil?'hold':'spin';
 canvas.dataset.renderHoldMs=String(Math.max(0,Math.ceil(motionUntil-performance.now())));
 canvas.dataset.renderPointers=String(pointer.size);canvas.dataset.renderSpin=String(spin);
 canvas.dataset.renderSerial=String(++renderSerial);const duration=performance.now()-began;canvas.dataset.renderMs=duration.toFixed(2);adapt(duration,width,height,w,h,preview);canvas.dataset.previewRenderer='main';if(!preview){if(worldWorkerEligible())previewController.warm(coarseCache.tiles,fineCache.tiles);else if(previewController.available)previewController.terminate('ineligible stationary');}}}
 ensureQualityReturn();trimLater();
 if(spin||goal||dirty)request();}
 function request(){if(!raf&&canDraw())raf=requestAnimationFrame(draw);}
 function radius(){return Math.max(70,Math.min(canvas.clientWidth*.447,canvas.clientHeight*.45)*zoom);}
 function rotateBy(dx,dy){clear();setSpin(false);holdMotion();yaw=wrap(yaw-dx/radius());tilt=clamp(tilt+dy/radius(),-1.56,1.56);request();}
 function zoomBy(step){setSpin(false);setZoom(zoom*Math.pow(ZOOM_STEP,step),true);}
 canvas.addEventListener('wheel',e=>{e.preventDefault();e.stopPropagation();setSpin(false);setZoom(zoom*Math.exp(-clamp(e.deltaY*(e.deltaMode===1?16:e.deltaMode===2?450:1),-520,520)*.00165),true);},{passive:false});
 function focusAt(targetPoint,zoomTo){
 selected=targetPoint;if(Number.isFinite(zoomTo))setZoom(zoomTo);const target={yaw:selected.lon*R,tilt:selected.lat*R};setSpin(false);
 if(rm.matches){yaw=target.yaw;tilt=target.tilt;goal=null;}else goal=target;
 dirty=true;request();
 // The atlas link scrolls the viewport after focus(). Retry on the next paint
 // even if the cached IntersectionObserver state was from the old viewport.
 requestAnimationFrame(()=>request());
 }
 function focus(i){if(SITES[i])focusAt(SITES[i]);}
 function setLayer(next){if(!['world','elevation','environment','thermal'].includes(next)||mode===next)return;mode=next;if(mode==='elevation'){if(heightTimer)clearTimeout(heightTimer);heightTimer=0;ensureHeight();}else scheduleHeightRelease();dirty=true;request();}
 function reset(){selected=null;clearProbe();goal={yaw:wrap((sun.lon+38)*R),tilt:9*R};setZoom(1);setSpin(!rm.matches);dirty=true;request();}
 function clear(){selected=null;goal=null;dirty=true;canvas.dispatchEvent(new CustomEvent('atlas-drag'));}
 canvas.addEventListener('pointerdown',e=>{
 if(e.pointerType==='mouse'&&e.button!==0)return;
 // Beginning a gesture dismisses the previous observation. A mouse click
 // never pins; only a deliberate touch tap or Enter can do that.
 cancelPromotion('new pointer');settleIntent=false;promotionFailed=false;clearProbe();
 pointer.set(e.pointerId,{x:e.clientX,y:e.clientY,sx:e.clientX,sy:e.clientY,moved:false,multi:false});
 if(pointer.size>1)for(const p of pointer.values())p.multi=true;
 canvas.setPointerCapture(e.pointerId);pinch=null;setSpin(false);
 });
 canvas.addEventListener('pointermove',e=>{const p=pointer.get(e.pointerId);
 if(!p){if(!pointer.size&&(e.pointerType==='mouse'||e.pointerType==='pen'))hoverAt(e.clientX,e.clientY);return;}
 const next={...p,x:e.clientX,y:e.clientY,moved:p.moved||Math.hypot(e.clientX-p.sx,e.clientY-p.sy)>4};
 pointer.set(e.pointerId,next);
 if(pointer.size===2){const [a,b]=pointer.values(),dist=Math.hypot(a.x-b.x,a.y-b.y);if(pinch&&dist)setZoom(zoom*dist/pinch,true);pinch=dist;return;}
 const dx=e.clientX-p.x,dy=e.clientY-p.y;if(!dx&&!dy)return;rotateBy(dx,dy);});
 const end=e=>{const p=pointer.get(e.pointerId);if(!p)return;
 pointer.delete(e.pointerId);pinch=null;
 if(!pointer.size&&(p.moved||p.multi||lastQuality==='interactive')){holdMotion();settleIntent=true;}
 if(e.type==='pointerup'&&!pointer.size){
  if(e.pointerType==='touch'){if(!p.moved&&!p.multi)pinAt(e.clientX,e.clientY);}
  else if(document.elementFromPoint(e.clientX,e.clientY)===canvas)hoverAt(e.clientX,e.clientY);
 }
 dirty=true;request();};
 canvas.addEventListener('pointerleave',()=>{hover=null;notifyProbe();});
 ['pointerup','pointercancel','lostpointercapture'].forEach(k=>canvas.addEventListener(k,end));
 // Escape also works if hovering without keyboard focus. The fullscreen
 // controller separately handles exiting fullscreen without a second press.
 document.addEventListener('keydown',e=>{if(e.key==='Escape')clearProbe();});
 canvas.addEventListener('keydown',e=>{if(!['ArrowLeft','ArrowRight','ArrowUp','ArrowDown','+','=','-','Home',' ','Enter'].includes(e.key))return;e.preventDefault();
 if(e.key==='Enter'){pinCenter();}else if(e.key==='Home'){clear();reset();}else if(e.key===' ')setSpin(!spin);else if(['+','=','-'].includes(e.key))zoomBy(e.key==='-'?-1:1);
 else{rotateBy(e.key==='ArrowRight'?-40:e.key==='ArrowLeft'?40:0,e.key==='ArrowUp'?40:e.key==='ArrowDown'?-40:0);}});
 const resize=()=>{dirty=true;request();};new ResizeObserver(resize).observe(canvas.parentElement);
 new IntersectionObserver(es=>{visible=!!es[0]?.isIntersecting;prev=0;if(visible){if(parkTimer)clearTimeout(parkTimer);parkTimer=0;resize();}else parkLater();}).observe(canvas);
 function releaseAbandonedPointers(){
  // A fullscreen transition or window/tab switch can abandon a capture
  // without a useful pointerup. Never let a dead gesture keep preview quality.
  if(!pointer.size)return;
  const ids=[...pointer.keys()];pointer.clear();pinch=null;
  for(const id of ids){try{if(canvas.hasPointerCapture(id))canvas.releasePointerCapture(id);}catch{}}
  holdMotion();dirty=true;request();
 }
 window.addEventListener('blur',releaseAbandonedPointers);
 document.addEventListener('visibilitychange',()=>{
  prev=0;if(document.hidden){releaseAbandonedPointers();parkLater();}else{if(parkTimer)clearTimeout(parkTimer);parkTimer=0;resize();}
 });
 rm.addEventListener('change',()=>{if(rm.matches)setSpin(false);});
 document.addEventListener('fullscreenchange',()=>{releaseAbandonedPointers();resize();});
 window.addEventListener('scroll',()=>{if(dirty||spin||goal)request();},{passive:true});
 onRotation(spin);onZoom(zoom);setClimate(initialClimate?.temp,initialClimate?.pressure);
 siteState(initialSites,{drawRegionalPatches});request();
 return {captureCamera(){return {yaw,tilt,zoom,spin,probe:probe?{...probe}:null,selected:selected?{...selected}:null,busy:pointer.size>0||!!goal||(!spin&&(performance.now()<motionUntil||previewController.active||!!promotion))};},
  restoreCamera(c){
   if(![c.yaw,c.tilt,c.zoom].every(Number.isFinite)||c.zoom<MIN_ZOOM||c.zoom>MAX_ZOOM||typeof c.spin!=='boolean')throw Error('Invalid camera');
   yaw=c.yaw;tilt=c.tilt;goal=null;selected=c.selected;hover=null;probe=c.probe;setSpin(c.spin);setZoom(c.zoom);notifyProbe();dirty=true;request();
  },focus,focusAt,setLayer,setClimate,setInstant,clearProbe,pinCenter,reset,spin:()=>setSpin(!spin),zoom:zoomBy,update:siteState,refresh:resize,
   requestHeights:ensureHeight,terrainAt:(lat,lon)=>heightAt(heightGrid,lat,lon)};
}
