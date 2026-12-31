#!/usr/bin/env python3
"""Only modifies supplied disposable stage; no live writes."""
from pathlib import Path
import sys

def one(s,a,b):
 assert s.count(a)==1,(a,s.count(a))
 return s.replace(a,b)

def patch(stage,mode):
 assert mode in ('baseline','exact','adaptive')
 p=stage/'src/globe.js';s=p.read_text()
 # coarse and fine sampling fast interior: exact expressions retained, no modulo/division per coordinate where precomputed.
 if mode!='baseline':
  s=one(s,'export function project(lat,lon,b,a){', '''// Only internal normalized longitude from the raster is accepted; public samplers remain unchanged.
function fastRelief(tiles,needed,u,v,fine){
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
export function project(lat,lon,b,a){''')
  # identical unsigned range offset, modulo eliminated where safe
  s=one(s,'const u=(us[i]+offset)%mw,x=u|0,f=u-x,k=(rows[i]+x)*4,k2=x===mw-1?k-(mw-1)*4:k+4,','let u=us[i]+offset;if(u>=mw)u-=mw;if(u>=mw)u-=mw;\n  const x=u|0,f=u-x,k=(rows[i]+x)*4,k2=x===mw-1?k-(mw-1)*4:k+4,')
  s=one(s,'const fine=sampleDetailLevel(fineData,fineNeeded,lu,lv);','const fine=fastRelief(fineData,fineNeeded,lu,lv,true);')
  s=s.replace('sampleRelief(detailData,needed,lu,lv)','fastRelief(detailData,needed,lu,lv,false)')
 if mode=='adaptive':
  s=one(s,'let motionUntil=0,settleTimer=0,lastQuality=\'\',renderSerial=0,lastInstantInput=-Infinity;', '''let motionUntil=0,settleTimer=0,lastQuality='',renderSerial=0,lastInstantInput=-Infinity;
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
 }''')
  s=one(s,'{w,h}=renderExtent(width,height,devicePixelRatio||1,zoom,preview)','{w,h}=measuredExtent(width,height,devicePixelRatio||1,zoom,preview)')
  s=one(s,'canvas.dataset.renderSerial=String(++renderSerial);canvas.dataset.renderMs=(performance.now()-began).toFixed(2);','canvas.dataset.renderSerial=String(++renderSerial);const duration=performance.now()-began;canvas.dataset.renderMs=duration.toFixed(2);adapt(duration,width,height,w,h,preview);')
 # same phase timings on all stages
 s=one(s,'geometry(w,h,r,tilt,preview);const','geometry(w,h,r,tilt,preview);const geometryTime=performance.now();const')
 s=one(s,'let pending=false,missing=false,ready=0;','const rasterTime=performance.now();let pending=false,missing=false,ready=0;')
 s=one(s,'ctx.putImageData(buffer,0,0);','const uiTime=performance.now();ctx.putImageData(buffer,0,0);const blitTime=performance.now();')
 s=one(s,'canvas.dataset.renderReason=!preview?','canvas.dataset.geometryMs=(geometryTime-began).toFixed(3);canvas.dataset.rasterMs=(rasterTime-geometryTime).toFixed(3);canvas.dataset.uiMs=(uiTime-rasterTime).toFixed(3);canvas.dataset.blitMs=(blitTime-uiTime).toFixed(3);\n canvas.dataset.renderReason=!preview?')
 # export candidate sampler only for independent unit verification
 if mode!='baseline':
  from geometry import old,new
  s=one(s,old,new).replace('function fastRelief(','export function fastRelief(')
 p.write_text(s)

if __name__=='__main__':patch(Path(sys.argv[1]),sys.argv[2])
