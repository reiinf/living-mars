// Static presentation only; no fetch/solver. Exact extracted Q240 raster path.
import {clamp} from './static-constants.js';
import {surfaceLatitudePart,surfaceTemperature} from './solar.js';
import {THERMAL_LUT,thermalIndex,isothermInk} from './thermal-map.js';
import {IMPACT_SITE,FRACTURE_SITE,IMPACT_RIM_SIN,IMPACT_SUPPORT_ANGLE,impactFrame,impactPatch,sampleImpact,impactIncidence} from './impact.js';
import {FINE_LEVEL,fineBlend,sampleDetailLevel,blendRelief} from './detail-lod.js';
const R=Math.PI/180,T=Math.PI*2,DETAIL_TILE=1536;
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

export function createPreviewRaster(){
 let base=null,mw=0,mh=0,geom=null,buffer=null,geoKey='',scarBytes=0;
 const coarse=Array(8).fill(null),fine=Array(32).fill(null),ctx={createImageData(w,h){return {width:w,height:h,data:new Uint8ClampedArray(w*h*4)}}};
 const scarScratch=new Float64Array(5),scarSupport=Math.sin(IMPACT_SUPPORT_ANGLE)*1.01;
 function memory(){return {sourceBytes:base?.byteLength||0,tileBytes:[...coarse,...fine].reduce((n,x)=>n+(x?.byteLength||0),0),geometryBytes:Object.values(geom||{}).reduce((n,v)=>n+(ArrayBuffer.isView(v)?v.byteLength:0),0),imageBytes:buffer?.data.byteLength||0,scarBytes};}
 function sync(msg){if(msg.base){if(!(msg.base instanceof Uint8ClampedArray)||!Number.isInteger(msg.mw)||!Number.isInteger(msg.mh)||msg.base.byteLength!==msg.mw*msg.mh*4||msg.base.byteLength>16*1024*1024)throw Error('preview source bounds');base=msg.base;mw=msg.mw;mh=msg.mh;}
  for(const x of msg.changes||[]){const a=x.level===0?coarse:x.level===1?fine:null;if(!a||!Number.isInteger(x.id)||x.id<0||x.id>=a.length||x.data&&(!(x.data instanceof Uint8Array)||x.data.byteLength!==1536**2))throw Error('preview tile bounds');a[x.id]=x.data;}
  if(!base||coarse.filter(Boolean).length+fine.filter(Boolean).length>8)throw Error('preview mirror cap');return memory();}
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

 function render(input){
 const {w,h,width,height,screenR,r,tilt,yaw,zoom,sun,impactTint,trace}=input,preview=!input.final,mode='world',meanTemp=null,thermalAmplitude=0,heightTex=null,tex=base;
 if(!base||![w,h,width,height,screenR,r,tilt,yaw,zoom,sun?.lat,sun?.lon].every(Number.isFinite)||!Number.isInteger(w)||!Number.isInteger(h)||w<1||h<1||(input.final?(w*h>600000||Math.max(w,h)>1600):Math.max(w,h)>600)||zoom<=1.5||zoom>12.8)throw Error('preview geometry bounds');
 if(input.final){geom=null;buffer=null;geoKey=shapeKey='';}
 const began=performance.now();
 geometry(w,h,r,tilt,preview);const geometryTime=performance.now();const {idx,rows,us,vs,nx,ny,nz,rim,count}=geom,dest=buffer.data,offset=yaw/T*mw+mw;
 const heights=mode==='elevation'&&!!heightTex,thermal=mode==='thermal',detailWeight=clamp((zoom-1.42)/.55,0,1),
   fineWeight=detailWeight>0?fineBlend(r):0,needed=new Uint8Array(8),fineNeeded=new Uint32Array(FINE_LEVEL.columns*FINE_LEVEL.rows),
   detailData=coarse,fineData=fine,source=base;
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

 const rasterTime=performance.now();if(scar)scarBytes=scar.data.byteLength;
 if(trace){performance.measure('q246:worker-geometry',{start:began,end:geometryTime});performance.measure('q246:worker-raster',{start:geometryTime,end:rasterTime});}
 const renderPeak=memory(),pixels=input.final?buffer.data.buffer:buffer.data.slice().buffer;
 if(input.final){geom=null;buffer=null;geoKey=shapeKey='';}
 return {pixels,final:!!input.final,renderPeak,needed,fineNeeded,finePixels,fineRequestedPixels,detailWeight,fineWeight,sz,sinTilt,iz,pxImpact,pyImpact,diameterPx,impactVisible,centerImpactIncidence,scarPixels,geometryMs:geometryTime-began,rasterMs:rasterTime-geometryTime,memory:memory()};
 }
 return {sync,render,memory};
}
if(typeof WorkerGlobalScope!=='undefined'&&self instanceof WorkerGlobalScope){const raster=createPreviewRaster();self.onmessage=e=>{const x=e.data||{};try{const memory=raster.sync(x);if(x.type==='sync'){self.postMessage({type:'synced',memory});return;}if(x.type!=='frame')throw Error('preview protocol');const f=raster.render(x.input);self.postMessage({type:'frame',id:x.id,...f},[f.pixels]);}catch{self.postMessage({type:'error',id:x.id});}};}
