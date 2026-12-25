// Dependency-free orthographic sphere renderer. UV origin is north, 180° west.
import {clamp,SITES} from './world.js';
const R=Math.PI/180,T=Math.PI*2,wrap=v=>((v+Math.PI)%T+T)%T-Math.PI;
export function project(lat,lon,b,a){
 const la=lat*R,dl=lon*R-a,c=Math.cos(la),s=Math.sin(la);
 return [c*Math.sin(dl),s*Math.cos(b)-c*Math.cos(dl)*Math.sin(b),s*Math.sin(b)+c*Math.cos(dl)*Math.cos(b)];
}
export async function makeGlobe({canvas,marker,coord,name,initialSites,onRotation,onZoom}){
 const img=new Image();img.src='./assets/mars-viking.jpg';await img.decode();
 const ctx=canvas.getContext('2d',{alpha:true}),off=document.createElement('canvas'),mw=img.naturalWidth,mh=img.naturalHeight;
 if(!ctx)throw Error('Canvas 2D недоступен');
 off.width=mw;off.height=mh;const tc=off.getContext('2d',{willReadFrequently:true});tc.drawImage(img,0,0);
 const map=tc.getImageData(0,0,mw,mh).data,base=new Uint8ClampedArray(map.length),tex=new Uint8ClampedArray(map.length);
 for(let i=0;i<map.length;i+=4){const lum=.31*map[i]+.56*map[i+1]+.13*map[i+2];base[i]=((.75*map[i]+.25*lum-74)*1.1+74)*1.18;base[i+1]=((.75*map[i+1]+.25*lum-74)*1.1+74)*.98;base[i+2]=((.75*map[i+2]+.25*lum-74)*1.1+74)*.92;}
 function paintRegions(sites){tex.set(base);sites.forEach((s,i)=>{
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
 let yaw=-78*R,tilt=9*R,zoom=1,spin=!rm.matches,selected=null,goal=null,dirty=true,raf=0,visible=true,prev=0,painted=0,pinch=null;
 function setSpin(next){spin=next;onRotation(spin);request();}
 function setZoom(v){zoom=clamp(v,.78,1.58);dirty=true;onZoom(zoom);request();}
 function siteState(sites){const k=sites.map(s=>[Math.round(s.water*240),Math.round(s.life*240),+s.settled].join(',')).join('/');
 if(k!==lastOverlay){paintRegions(sites);lastOverlay=k;dirty=true;request();}}
 function geometry(w,h,r,b){const key=[w,h,r,b].join(',');if(key===geoKey)return;geoKey=key;buffer=ctx.createImageData(w,h);
 const n=w*h,idx=new Int32Array(n),rows=new Int32Array(n),us=new Float32Array(n),light=new Float32Array(n),rim=new Float32Array(n);
 const ct=Math.cos(b),st=Math.sin(b);let count=0;
 for(let yy=Math.max(0,Math.floor(h/2-r));yy<Math.min(h,Math.ceil(h/2+r));yy++){
 const y=(h/2-yy-.5)/r;if(Math.abs(y)>=1)continue;const half=r*Math.sqrt(1-y*y);
 for(let xx=Math.max(0,Math.floor(w/2-half));xx<Math.min(w,Math.ceil(w/2+half));xx++){
   const x=(xx+.5-w/2)/r,rr=x*x+y*y;if(rr>=1)continue;const z=Math.sqrt(1-rr),lat=Math.asin(clamp(y*ct+z*st,-1,1));
   const illum=Math.max(0,(-.69*x+.40*y+.48*z)/.9319);
   idx[count]=(yy*w+xx)*4;rows[count]=clamp(Math.floor((.5-lat/Math.PI)*mh),0,mh-1)*mw;us[count]=(.5+Math.atan2(x,z*ct-y*st)/T)*mw;
   light[count]=.10+.97*Math.sqrt(illum);rim[count]=Math.pow(1-z,3.8)*(.10+.58*illum);
   buffer.data[idx[count]+3]=clamp((1-Math.sqrt(rr))*r*255,0,255);count++;
 }}geom={idx,rows,us,light,rim,count};}
 function draw(now){raf=0;if(!visible||document.hidden){prev=0;return;}
 const dt=prev?Math.min(.075,(now-prev)/1000):0;prev=now;
 if(goal){const f=rm.matches?1:1-Math.exp(-dt*10);yaw=wrap(yaw+wrap(goal.yaw-yaw)*f);tilt+=(goal.tilt-tilt)*f;dirty=true;if(Math.abs(wrap(goal.yaw-yaw))+Math.abs(goal.tilt-tilt)<.001){yaw=goal.yaw;tilt=goal.tilt;goal=null;}}
 else if(spin&&!pointer.size){yaw=wrap(yaw+dt*.038);dirty=true;}
 if(dirty&&(!painted||now-painted>=45||(!spin&&!goal))){const rect=canvas.parentElement.getBoundingClientRect(),width=rect.width,height=rect.height;
 if(width&&height){const cap=pointer.size||goal?410:680,res=Math.min(devicePixelRatio||1.0,cap/Math.max(width,height)),w=Math.max(1,Math.round(width*res)),h=Math.max(1,Math.round(height*res));
 if(canvas.width!==w||canvas.height!==h){canvas.width=w;canvas.height=h;}
 const screenR=Math.min(width*.447,height*.45)*zoom,r=screenR*(w/width);
 geometry(w,h,r,tilt);const {idx,rows,us,light,rim,count}=geom,dest=buffer.data,offset=yaw/T*mw+mw;
 for(let i=0;i<count;i++){const u=(us[i]+offset)%mw,x=u|0,f=u-x,k=(rows[i]+x)*4,k2=x===mw-1?k-(mw-1)*4:k+4,p=idx[i],l=light[i],haze=rim[i];
 dest[p]=(tex[k]+(tex[k2]-tex[k])*f)*l+183*haze;dest[p+1]=(tex[k+1]+(tex[k2+1]-tex[k+1])*f)*l+82*haze;dest[p+2]=(tex[k+2]+(tex[k2+2]-tex[k+2])*f)*l+38*haze;}
 ctx.putImageData(buffer,0,0);coord.textContent=Math.abs(tilt/R).toFixed(1)+'° '+(tilt>=0?'С':'Ю')+'  /  '+Math.abs(yaw/R).toFixed(1)+'° '+(yaw>=0?'В':'З');
 if(selected){const [x,y,z]=project(selected.lat,selected.lon,tilt,yaw);marker.hidden=z<.15;marker.style.left=width/2+x*screenR+'px';marker.style.top=height/2-y*screenR+'px';name.textContent=selected.name;}else marker.hidden=true;
 painted=now;dirty=false;}}
 if(spin||goal||dirty)request();}
 function request(){if(!raf&&visible&&!document.hidden)raf=requestAnimationFrame(draw);}
 function focus(i){selected=SITES[i];goal={yaw:selected.lon*R,tilt:selected.lat*R};setSpin(false);dirty=true;request();}
 function reset(){selected=null;goal={yaw:-78*R,tilt:9*R};setZoom(1);setSpin(!rm.matches);dirty=true;request();}
 function clear(){selected=null;goal=null;dirty=true;canvas.dispatchEvent(new CustomEvent('atlas-drag'));}
 canvas.addEventListener('pointerdown',e=>{if(e.pointerType==='mouse'&&e.button!==0)return;pointer.set(e.pointerId,{x:e.clientX,y:e.clientY});canvas.setPointerCapture(e.pointerId);pinch=null;setSpin(false);});
 canvas.addEventListener('pointermove',e=>{const p=pointer.get(e.pointerId);if(!p)return;pointer.set(e.pointerId,{x:e.clientX,y:e.clientY});
 if(pointer.size===2){const [a,b]=pointer.values(),dist=Math.hypot(a.x-b.x,a.y-b.y);if(pinch&&dist)setZoom(zoom*dist/pinch);pinch=dist;return;}
 const dx=e.clientX-p.x,dy=e.clientY-p.y;if(!dx&&!dy)return;clear();const scale=Math.max(95,canvas.clientWidth*.40*zoom);
 yaw=wrap(yaw-dx/scale);tilt=clamp(tilt+dy/scale,-1.42,1.42);request();});
 const end=e=>{pointer.delete(e.pointerId);pinch=null;dirty=true;request();};
 ['pointerup','pointercancel','lostpointercapture'].forEach(k=>canvas.addEventListener(k,end));
 canvas.addEventListener('keydown',e=>{if(!['ArrowLeft','ArrowRight','ArrowUp','ArrowDown','+','=','-','Home',' '].includes(e.key))return;e.preventDefault();
 if(e.key==='Home')reset();else if(e.key===' ')setSpin(!spin);else if(['+','=','-'].includes(e.key))setZoom(zoom+(e.key==='-'?-.13:.13));
 else{clear();setSpin(false);yaw=wrap(yaw+(e.key==='ArrowRight'?.12:e.key==='ArrowLeft'?-.12:0));tilt=clamp(tilt+(e.key==='ArrowUp'?.12:e.key==='ArrowDown'?-.12:0),-1.42,1.42);request();}});
 const resize=()=>{dirty=true;request();};new ResizeObserver(resize).observe(canvas.parentElement);
 new IntersectionObserver(es=>{visible=!!es[0]?.isIntersecting;prev=0;if(visible)resize();}).observe(canvas);
 document.addEventListener('visibilitychange',()=>{prev=0;if(!document.hidden)resize();});
 rm.addEventListener('change',()=>{if(rm.matches)setSpin(false);});
 onRotation(spin);onZoom(zoom);siteState(initialSites);request();
 return {focus,reset,spin:()=>setSpin(!spin),zoom:step=>setZoom(zoom+step),update:siteState};
}
