import {verifiedRootAsset,atlasBlobs,createAtlasCache,decodeBitmap,releaseImage,dimensions,registerResource} from './resource-cache.mjs';
// Regional geographic viewer: does not sample/advance the world or change the shared timeline.
import {SITES} from './static-constants.js';
import {coordinateText} from './solar.js';
import {readSurface} from './surface-observer.js';
const clamp=(v,a,b)=>Math.max(a,Math.min(b,v)),num=x=>Number.isFinite(x);
const fmt=(x,n=1)=>x.toLocaleString('ru-RU',{maximumFractionDigits:n}).replace('-','−');
const atlasCoordinate=(lat,lon)=>Math.abs(lat).toFixed(2).replace('.',',')+'° '+(lat>=0?'С':'Ю')+' · '+Math.abs(lon).toFixed(2).replace('.',',')+'° '+(lon>=0?'В':'З');
export const KM_PER_DEG=Math.PI*3396/180;
export function atlasPoint(b,lat,lon){return {x:(lon-b.west)/(b.east-b.west),y:(b.north-lat)/(b.north-b.south)};}
export function atlasCoords(b,p){return {lat:b.north-p.y*(b.north-b.south),lon:b.west+p.x*(b.east-b.west)};}
export function atlasCamera(camera={}){
 const zoom=num(camera.zoom)?clamp(camera.zoom,1,4):1,half=.5/zoom;
 return {zoom,x:clamp(num(camera.x)?camera.x:.5,half,1-half),y:clamp(num(camera.y)?camera.y:.5,half,1-half)};
}
export function atlasView(camera){const c=atlasCamera(camera),span=1/c.zoom;return {...c,span,left:c.x-span/2,top:c.y-span/2};}
export function atlasZoom(camera,zoom,anchor={x:.5,y:.5}){
 const old=atlasView(camera),z=clamp(zoom,1,4);
 return atlasCamera({zoom:z,x:old.left+anchor.x*old.span+(.5-anchor.x)/z,y:old.top+anchor.y*old.span+(.5-anchor.y)/z});
}
export function atlasWidthKm(b,camera){
 const v=atlasView(camera),lat=atlasCoords(b,v).lat;
 return KM_PER_DEG*(b.east-b.west)*Math.cos(lat*Math.PI/180)*v.span;
}
export function atlasScale(width){
 if(!num(width)||width<=0)return null;const t=width*.27,e=10**Math.floor(Math.log10(t));
 const km=[1,2,5,10].map(n=>n*e).filter(x=>x<=t+1e-8).at(-1);return {km,fraction:km/width};
}
const inside=p=>p&&[p.x,p.y].every(x=>num(x)&&x>=0&&x<=1);
export function demValue(grid,n,p){
 if(!grid||!Number.isInteger(n)||n<2||grid.length!==n*n||!inside(p))return null;
 const x=clamp(p.x*n-.5,0,n-1),y=clamp(p.y*n-.5,0,n-1),i=Math.floor(x),j=Math.floor(y),k=Math.min(i+1,n-1),l=Math.min(j+1,n-1),fx=x-i,fy=y-j;
 return (grid[j*n+i]*(1-fx)+grid[j*n+k]*fx)*(1-fy)+(grid[l*n+i]*(1-fx)+grid[l*n+k]*fx)*fy;
}
export function terrainProfile(grid,n,view,y,samples=121){
 if(!Number.isInteger(samples)||samples<2||!num(y)||y<view.top||y>view.top+view.span)return [];
 return Array.from({length:samples},(_,i)=>demValue(grid,n,{x:clamp(view.left+view.span*i/(samples-1),0,1),y:clamp(y,0,1)}));
}
const bounds=b=>b&&[b.west,b.east,b.north,b.south].every(num)&&b.west>=-180&&b.east<=180&&b.south>=-90&&b.north<=90&&b.west<b.east&&b.south<b.north;
export function validateAtlas(m){
 return m?.schema===1&&m.sites?.length===3&&SITES.every((s,i)=>{const a=m.sites[i];
 return a.id===s.id&&a.lat===s.lat&&a.lon===s.lon&&[a.bounds,a.overviewBounds].every(b=>bounds(b)&&inside(atlasPoint(b,s.lat,s.lon)))&&a.gridSize===512&&a.imageSize===1024&&a.overviewSize===1200&&a.sampleSpacingKm>0&&a.overviewSpacingKm>0&&a.rangeM?.length===2&&a.rangeM.every(num)&&a.rangeM[0]<a.rangeM[1];});
}

export function installRegionalAtlas({selectRegion},doc=document){
 const root=doc.getElementById('regional-atlas');if(!root)return null;
 const q=id=>doc.getElementById('atlas-'+id),cn=q('map'),ctx=cn.getContext('2d'),
 regionButtons=root.querySelectorAll('[data-atlas-region]'),modeButtons=root.querySelectorAll('[data-atlas-mode]');
 let manifestPromise,manifest,index=1,mode='relief',camera=atlasCamera(),probe,entry,rev=0,loaded=false,state='idle',drag,data;
 let parked=false,parkTimer=0;const text=(id,t)=>{const a=q(id);if(a.textContent!==t)a.textContent=t;};
 const relief=()=>mode==='relief',mapBounds=()=>entry&&(relief()?entry.bounds:entry.overviewBounds);
 const message=(next,t)=>{state=next;root.dataset.state=next;text('status',t);q('retry').hidden=next!=='error';cn.setAttribute('aria-busy',String(next==='loading'));};
 function getManifest(){
  return manifestPromise??=verifiedRootAsset('../../../../../../assets/regional-atlas/manifest.json').then(async r=>JSON.parse(await r.text())).then(m=>{if(!validateAtlas(m))throw Error('format');return manifest=m;}).catch(e=>{manifestPromise=null;throw e;});
 }
 const assets=createAtlasCache({load:async(key,{a,kind})=>{
  const local=kind==='relief',base='../../../../../../assets/regional-atlas/'+a.id;
  let grid=null;if(local){const raw=await atlasBlobs.get(base+'-mola.bin'),b=await raw.arrayBuffer();if(b.byteLength!==a.gridSize**2*2)throw Error('size');const view=new DataView(b);grid=Int16Array.from({length:a.gridSize**2},(_,i)=>view.getInt16(i*2,true));}
  const pic=await decodeBitmap(await atlasBlobs.get(base+(local?'-mola.webp':'-viking.webp'))),n=local?a.imageSize:a.overviewSize,[w,h]=dimensions(pic);
  if(w!==n||h!==n){releaseImage(pic);throw Error('image size')}return {pic,grid};
 },dispose:p=>releaseImage(p.pic)});
 function payload(a,kind){return assets.get(a.id+':'+kind,{a,kind});}
 registerResource('atlas',()=>({...assets.stats(),parked,canvasBytes:cn.width*cn.height*4,canvas:[cn.width,cn.height],state}));
 function controls(){
  root.dataset.site=SITES[index].id;root.dataset.mode=mode;root.dataset.zoom=String(camera.zoom);
  modeButtons.forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.atlasMode===mode)));
  regionButtons.forEach(b=>b.setAttribute('aria-pressed',String(Number(b.dataset.atlasRegion)===index)));
  text('zoom',Math.round(camera.zoom*100)+'%');q('minus').disabled=state!=='ready'||camera.zoom<=1;q('plus').disabled=state!=='ready'||camera.zoom>=4;
  text('resolution',relief()?'MOLA · растр ~463 м · высоты сетки ~926 м':'Viking MDIM 2.1 · обзор ~1,83 км/пиксель');q('legend').dataset.layer=mode;
 }
 function resetProfile(note){
  for(const id of ['height','coord','profile-range','top-height','bottom-height'])text(id,'—');
  q('line').setAttribute('d','');q('profile-cursor').setAttribute('visibility','hidden');text('profile-note',note);
 }
 function profile(b,v){
  if(!relief()||!data?.grid||!probe){resetProfile('В режиме «Рельеф» можно исследовать высоты и горизонтальный профиль.');return;}
  const loc=atlasCoords(b,probe),height=demValue(data.grid,entry.gridSize,probe),points=terrainProfile(data.grid,entry.gridSize,v,probe.y);
  text('coord',atlasCoordinate(loc.lat,loc.lon));text('height',num(height)?fmt(Math.round(height/10)*10,0)+' м':'—');
  if(!points.length){q('line').setAttribute('d','');q('profile-cursor').setAttribute('visibility','hidden');text('profile-range','—');text('profile-note','Курсор вне видимой строки. Нажмите точку для нового профиля.');return;}
  const min=Math.floor(entry.rangeM[0]/1000)*1000,max=Math.ceil(entry.rangeM[1]/1000)*1000,y=h=>99-83*(h-min)/(max-min),x=i=>14+308*i/(points.length-1);
  q('line').setAttribute('d',points.map((h,i)=>(i?'L':'M')+x(i).toFixed(2)+' '+y(h).toFixed(2)).join(' '));
  text('top-height',fmt(max/1000,0)+' км');text('bottom-height',fmt(min/1000,0)+' км');
  const cx=14+308*(probe.x-v.left)/v.span;q('profile-cursor').setAttribute('visibility',cx>=14&&cx<=322?'visible':'hidden');q('profile-cursor').setAttribute('cx',String(cx));q('profile-cursor').setAttribute('cy',String(y(height)));
  text('profile-range',fmt(Math.min(...points)/1000,2)+' … '+fmt(Math.max(...points)/1000,2)+' км');
  text('profile-note','Запад → восток по белой линии; фиксированная шкала высот для этого района.');
 }
 function paint(){
  controls();const b=mapBounds(),v=atlasView(camera);if(!ctx||parked)return;
  const w=Math.round(cn.getBoundingClientRect().width*Math.min(2,window.devicePixelRatio||1));if(!w)return;
  if(cn.width!==w||cn.height!==w){cn.width=w;cn.height=w;}ctx.clearRect(0,0,w,w);ctx.fillStyle='#353b32';ctx.fillRect(0,0,w,w);
  if(state!=='ready'||!data||!b)return;
  const pic=data.pic,[pw,ph]=dimensions(pic);ctx.drawImage(pic,v.left*pw,v.top*ph,v.span*pw,v.span*ph,0,0,w,w);
  const px=p=>[(p.x-v.left)/v.span*w,(p.y-v.top)/v.span*w],mark=atlasPoint(b,SITES[index].lat,SITES[index].lon),[mx,my]=px(mark);
  const lw=Math.max(2,w/340);ctx.lineWidth=lw;ctx.strokeStyle='#fff0c1';ctx.shadowColor='#252721';ctx.shadowBlur=3;
  if(!relief()){const [x0,y0]=px(atlasPoint(b,entry.bounds.north,entry.bounds.west)),[x1,y1]=px(atlasPoint(b,entry.bounds.south,entry.bounds.east));ctx.setLineDash([6*w/650,4*w/650]);ctx.strokeRect(x0,y0,x1-x0,y1-y0);ctx.setLineDash([]);}
  if(relief()&&probe){const [x,y]=px(probe);ctx.strokeStyle='#fff';ctx.lineWidth=Math.max(1,w/550);ctx.setLineDash([4*w/450,3*w/450]);ctx.beginPath();ctx.moveTo(0,y);ctx.lineTo(w,y);ctx.stroke();ctx.setLineDash([]);ctx.beginPath();ctx.arc(x,y,Math.max(4,w/110),0,Math.PI*2);ctx.stroke();}
  ctx.strokeStyle='#ffe2a2';ctx.lineWidth=lw;ctx.beginPath();ctx.arc(mx,my,Math.max(5,w/85),0,Math.PI*2);ctx.stroke();
  const arm=Math.max(8,w/50),gap=arm*.55;ctx.beginPath();ctx.moveTo(mx-arm,my);ctx.lineTo(mx-gap,my);ctx.moveTo(mx+gap,my);ctx.lineTo(mx+arm,my);ctx.moveTo(mx,my-arm);ctx.lineTo(mx,my-gap);ctx.moveTo(mx,my+gap);ctx.lineTo(mx,my+arm);ctx.stroke();ctx.shadowBlur=0;
  const width=atlasWidthKm(b,camera),scale=atlasScale(width);q('scale').style.width=(scale.fraction*100)+'%';text('bar-value',fmt(scale.km,0)+' км');text('width',fmt(width,0)+' км');text('scope',relief()?'Детальный рельеф':'Широкий контекст');profile(b,v);
 }
 async function load(){
  loaded=true;const token=++rev;data=null;entry=manifest?.sites[index]??null;
  if(!ctx){message('error','Графический холст недоступен. Архив мира работает.');return;}
  message('loading','Загружаем локальную карту…');resetProfile('Загрузка высот.');text('width','—');q('scale').style.width='0';text('bar-value','—');paint();
  try{const m=await getManifest();if(token!==rev)return;const a=m.sites[index],kind=mode,p=await payload(a,kind);if(token!==rev)return;
   entry=a;data=p;probe=atlasPoint(a.bounds,SITES[index].lat,SITES[index].lon);message('ready',relief()?'Рельеф PDS MOLA':'Архивная мозаика Viking');paint();
  }catch{if(token!==rev)return;message('error','Локальная карта недоступна. Архив мира работает.');paint();}
 }
 function changeMode(kind){if(kind===mode)return;mode=kind;camera=atlasCamera();if(loaded)load();else controls();}
 const cameraTo=c=>{camera=atlasCamera(c);paint();},zoomAt=(factor,anchor)=>cameraTo(atlasZoom(camera,camera.zoom*factor,anchor));
 const relative=e=>{const r=cn.getBoundingClientRect();return {x:clamp((e.clientX-r.left)/r.width,0,1),y:clamp((e.clientY-r.top)/r.height,0,1)};};
 function probeAt(u){
  const b=mapBounds(),v=atlasView(camera);if(!b||state!=='ready')return;const p={x:v.left+u.x*v.span,y:v.top+u.y*v.span};
  if(!relief()){const c=atlasCoords(b,p);if(inside(atlasPoint(entry.bounds,c.lat,c.lon)))changeMode('relief');return;}probe=p;paint();
 }
 cn.addEventListener('pointerdown',e=>{if(state!=='ready'||e.button>0)return;drag={id:e.pointerId,x:e.clientX,y:e.clientY,view:atlasView(camera),moved:false};cn.setPointerCapture?.(e.pointerId);});
 cn.addEventListener('pointermove',e=>{if(drag?.id!==e.pointerId)return;const dx=e.clientX-drag.x,dy=e.clientY-drag.y;if(Math.hypot(dx,dy)>5)drag.moved=true;if(drag.moved&&camera.zoom>1){const r=cn.getBoundingClientRect();cameraTo({zoom:drag.view.zoom,x:drag.view.x-dx/r.width*drag.view.span,y:drag.view.y-dy/r.height*drag.view.span});}});
 cn.addEventListener('pointerup',e=>{if(drag?.id!==e.pointerId)return;if(!drag.moved)probeAt(relative(e));drag=null;});cn.addEventListener('pointercancel',()=>{drag=null;});
 // Match the globe and crater viewer: ordinary vertical wheel/pinch on the map
 // zooms towards the cursor; the enclosing page remains scrollable outside it.
 cn.addEventListener('wheel',e=>{
  if(state!=='ready'||!Number.isFinite(e.deltaY)||e.deltaY===0)return;
  e.preventDefault();e.stopPropagation();
  const delta=clamp(e.deltaY*(e.deltaMode===1?16:e.deltaMode===2?450:1),-520,520);
  const target=clamp(camera.zoom*Math.exp(-delta*.0022),1,4);
  if(target!==camera.zoom)cameraTo(atlasZoom(camera,target,relative(e)));
 },{passive:false});
 const home=()=>{camera=atlasCamera();if(entry)probe=atlasPoint(entry.bounds,SITES[index].lat,SITES[index].lon);paint();};
 cn.addEventListener('keydown',e=>{if(state!=='ready')return;if(['+','=','-','Home'].includes(e.key)){e.preventDefault();if(e.key==='Home')home();else zoomAt(e.key==='-'?.5:2);return;}
  const step={ArrowLeft:[-1,0],ArrowRight:[1,0],ArrowUp:[0,-1],ArrowDown:[0,1]}[e.key];if(!step)return;e.preventDefault();const v=atlasView(camera),k=v.span/30;
  if(e.shiftKey||!relief())cameraTo({zoom:v.zoom,x:v.x+step[0]*k,y:v.y+step[1]*k});else{const p=probe??{x:v.x,y:v.y};probe={x:clamp(p.x+step[0]*k,v.left,v.left+v.span),y:clamp(p.y+step[1]*k,v.top,v.top+v.span)};paint();}
 });
 q('minus').onclick=()=>zoomAt(.5);q('plus').onclick=()=>zoomAt(2);q('home').onclick=home;q('retry').onclick=load;
 modeButtons.forEach(b=>b.onclick=()=>changeMode(b.dataset.atlasMode));regionButtons.forEach(b=>b.onclick=()=>selectRegion(Number(b.dataset.atlasRegion)));
 if('ResizeObserver'in window)new ResizeObserver(()=>paint()).observe(cn);else window.addEventListener('resize',()=>paint());
 if('IntersectionObserver'in window){new IntersectionObserver(es=>{if(es[0]?.isIntersecting){if(parkTimer)clearTimeout(parkTimer);parkTimer=0;if(parked){parked=false;paint();}}else if(!parkTimer){parkTimer=setTimeout(()=>{parkTimer=0;parked=true;cn.width=cn.height=1;},1200);}}, {rootMargin:'150px'}).observe(cn);}
 if('IntersectionObserver'in window){const o=new IntersectionObserver(x=>{if(x.some(e=>e.isIntersecting)){o.disconnect();if(!loaded)load();}},{rootMargin:'150px'});o.observe(root);}else load();
 return {sync(frame,site,i,view){
  const r=readSurface(frame.hydrology?.sites?.[i],site.id);
  text('site',site.name);text('time','День '+(view.day+1)+' · '+(view.mode==='live'?'сейчас':'архив'));text('model-coord',coordinateText(site.lat,site.lon));
  text('wet',r?r.coverage===0?'0 %':r.coverage<.00001?'< 0,001 %':fmt(r.coverage*100,3)+' %':'—');
  if(i!==index){index=i;camera=atlasCamera();if(loaded)load();else controls();}
 },capture(){return {index,mode,camera:{...camera},probe:probe?{...probe}:null,loaded,state,busy:!!drag};},
 async restore(s){
  if(index!==s.index||!['overview','relief'].includes(s.mode))throw Error('Invalid local atlas state');
  mode=s.mode;camera=atlasCamera(s.camera);
  if(s.loaded||loaded){await load();if(s.state==='ready'&&state!=='ready')throw Error('Карта не загружена');}
  probe=s.probe;paint();
 },open(){if(!loaded)load();root.scrollIntoView({block:'start',behavior:'instant'});q('heading').focus({preventScroll:true});}};
}

