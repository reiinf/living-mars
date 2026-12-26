// One ORIGINAL SCENARIO scar, not a feature in the NASA/USGS maps.
// Geometry/albedo below is an artistic procedural reconstruction, NOT a measured
// elevation, a calculated impact energy or another event in the world engine.
// Real/reference Viking, MOLA and relief tiles remain unchanged.
const R=Math.PI/180,T=Math.PI*2;
export const MARS_RADIUS_KM=3389.5;
export const IMPACT_SITE=Object.freeze({id:'origin-impact',name:'Кратер первичного удара',lat:8.30,lon:165.40,diameterKm:12,fictional:true});
export const FRACTURE_SITE=Object.freeze({id:'origin-fracture',name:'Условная зона раскрытия недр',lat:8.00,lon:165.80,fictional:true});
export const IMPACT_RADIUS_KM=IMPACT_SITE.diameterKm/2;
export const IMPACT_ANGULAR_RADIUS=IMPACT_RADIUS_KM/MARS_RADIUS_KM;
export const IMPACT_RIM_SIN=Math.sin(IMPACT_ANGULAR_RADIUS);
export const IMPACT_SUPPORT=2.7; // patch radius in nominal rim radii: illustrative proximal ejecta
export const IMPACT_SUPPORT_ANGLE=Math.asin(IMPACT_RIM_SIN*IMPACT_SUPPORT);
export const IMPACT_INSET_WIDTH_KM=40;
const clamp=(x,a,b)=>Math.max(a,Math.min(b,x)),mix=(a,b,f)=>a+(b-a)*f;
const smooth=(a,b,x)=>{const f=clamp((x-a)/(b-a),0,1);return f*f*(3-2*f);};
const gauss=(x,w)=>Math.exp(-((x/w)**2));
const vector=(lat,lon)=>[Math.cos(lat*R)*Math.sin(lon*R),Math.sin(lat*R),Math.cos(lat*R)*Math.cos(lon*R)];
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const center=vector(IMPACT_SITE.lat,IMPACT_SITE.lon),
      east=vector(0,IMPACT_SITE.lon+90),north=vector(IMPACT_SITE.lat+90,IMPACT_SITE.lon);
export function distanceKm(a,b){
 if(![a?.lat,a?.lon,b?.lat,b?.lon].every(Number.isFinite)||Math.abs(a.lat)>90||Math.abs(b.lat)>90)return null;
 const d=(b.lat-a.lat)*R,l=(b.lon-a.lon)*R;
 return 2*MARS_RADIUS_KM*Math.asin(Math.sqrt(clamp(Math.sin(d/2)**2+Math.cos(a.lat*R)*Math.cos(b.lat*R)*Math.sin(l/2)**2,0,1)));
}
export const ORIGIN_SEPARATION_KM=distanceKm(IMPACT_SITE,FRACTURE_SITE);
export function impactAt(lat,lon){
 const d=distanceKm(IMPACT_SITE,{lat,lon});
 if(d===null||d>IMPACT_SUPPORT_ANGLE*MARS_RADIUS_KM)return null;
 return {id:IMPACT_SITE.id,fictional:true,distanceKm:d,zone:d<=IMPACT_RADIUS_KM?'bowl':'ejecta',diameterKm:IMPACT_SITE.diameterKm};
}
// The coordinates are components in the scar-centred orthographic tangent plane.
// They are normalized to sin(real geographic rim angle), rather than screen px.
export function impactCoordinates(lat,lon){
 if(!Number.isFinite(lat)||!Number.isFinite(lon)||Math.abs(lat)>90)return null;
 const n=vector(lat,lon),z=dot(n,center);
 if(z<Math.cos(IMPACT_SUPPORT_ANGLE))return null;
 return {x:dot(n,east)/IMPACT_RIM_SIN,y:dot(n,north)/IMPACT_RIM_SIN};
}
export function impactFrame(project,tilt,yaw){
 // project() accepts +90° latitude offsets directly via vector trig. These are
 // orthogonal geographic basis vectors, not separate terrain locations.
 return {center:project(IMPACT_SITE.lat,IMPACT_SITE.lon,tilt,yaw),
   east:project(0,IMPACT_SITE.lon+90,tilt,yaw),north:project(IMPACT_SITE.lat+90,IMPACT_SITE.lon,tilt,yaw)};
}
export function rimPoint(angleRad){
 const a=IMPACT_ANGULAR_RADIUS,ca=Math.cos(a),sa=Math.sin(a),c=Math.cos(angleRad),s=Math.sin(angleRad);
 const n=center.map((v,i)=>v*ca+sa*(east[i]*c+north[i]*s));
 return {lat:Math.asin(clamp(n[1],-1,1))/R,lon:Math.atan2(n[0],n[2])/R};
}
// Fixed coordinate noise: deterministic across browser frames and timelines, no RNG.
function hash(x,y){
 let h=Math.imul(x|0,374761393)+Math.imul(y|0,668265263)+0x5297a39b|0;
 h=Math.imul(h^(h>>>13),1274126177);return ((h^(h>>>16))>>>0)/4294967295;
}
function noise(x,y){
 const i=Math.floor(x),j=Math.floor(y),u=x-i,v=y-j,fx=u*u*(3-2*u),fy=v*v*(3-2*v);
 return mix(mix(hash(i,j),hash(i+1,j),fx),mix(hash(i,j+1),hash(i+1,j+1),fx),fy);
}
function naturalGrain(x,y){
 return .43*noise(x*5.3,y*5.3)+.29*noise(x*16.1+30,y*16.1-20)+.20*noise(x*49.7-12,y*49.7+6)+.08*noise(x*95+17,y*95-29);
}
/** Artistic morphology of a 12 km complex crater: irregular raised rim, terraced
 *  walls, floor, low central uplift, a variable ejecta blanket and subdued rays.
 *  h is dimensionless shape, not reported in metres to the user. */
export function impactShape(x,y){
 const r=Math.hypot(x,y);
 if(r>=IMPACT_SUPPORT)return {h:0,alpha:0,tone:1,replace:0};
 const ang=Math.atan2(y,x),ux=Math.cos(ang),uy=Math.sin(ang),edge=1+.032*Math.sin(ang*3+.4)+.023*Math.sin(ang*7+1.5)+.011*Math.sin(ang*13-.9)+.036*(noise(ux*6+94,uy*6+11)-.5),
  q=r/edge,n=naturalGrain(x,y),low=noise(x*3+12,y*3-5),wall=gauss(q-.78,.20),
  interior=1-smooth(.94,1.12,q),rim=gauss(q-.98,.075),
  apron=smooth(.95,1.11,q)*(1-smooth(1.13,1.73+.16*Math.sin(ang*5+.9)+.12*Math.sin(ang*9-1.6),q)),
  rays=Math.pow(Math.max(0,.5+.28*Math.sin(ang*15+1.1)+.22*Math.sin(ang*23-.7)+.09*(low-.5)),3)
        *smooth(1.05,1.30,q)*(1-smooth(1.44,2.52,q))*(1-smooth(2.42,IMPACT_SUPPORT,r)),
  // Uneven angular channels meander downslope; avoid perfectly regular spokes.
  gully=noise(ux*11.4+q*2.7+27,uy*11.4+q*1.7-8),
  radialTexture=.62*(gully-.5)+.38*(noise(ux*22.2-q*4.4,uy*22.2+q*2.1)-.5),
  floor=1-smooth(.42,.91,q);
 // A broad flat-ish bed gives way to two shoulder terraces. The complex crater
 // is not a cylindrical hole; small broken uplifts are softened into its floor.
 const central=.113*gauss(Math.hypot(x+.065,y-.045),.145)+.057*gauss(Math.hypot(x-.098,y+.08),.105)
   +.035*gauss(Math.hypot(x+.13,y+.10),.095);
 const h=-.162*floor-.026*(1-smooth(.64,.77,q))+.044*gauss(q-.98,.12)
   +central*(1-smooth(.25,.55,q))
   +.015*radialTexture*wall*(.65+.35*n)
   +.010*gauss(q-(.73+.045*Math.sin(ang*5)+.055*(gully-.5)),.045)*(1-smooth(.52,.92,gully))
   +(n-.5)*(.007*interior+.011*rim+.009*apron)+.007*apron*(low-.33)+.006*rays;
 // No hard disk mask: the irregular dust apron blends back into the real map.
 const alpha=clamp(Math.max(interior,.97*rim,.74*apron,.68*rays),0,1);
 const tone=clamp(1-.14*floor-.09*wall+.18*rim+.17*apron+.16*rays+
   (n-.5)*(.18*interior+.18*apron)+.09*radialTexture*wall+.12*central, .70,1.29);
 return {h,alpha,tone,replace:clamp(interior*.85+rim*.3,0,.9)};
}
const CHANNELS=5;
let cachedPatch=null;
export function buildImpactPatch(size=513){
 if(!Number.isInteger(size)||size<3||size>1025)throw Error('Размер сценарной текстуры кратера');
 const half=IMPACT_SUPPORT,step=2*half/(size-1),len=size*size,heights=new Float32Array(len),data=new Float32Array(len*CHANNELS);
 for(let j=0;j<size;j++)for(let i=0;i<size;i++){
  const k=j*size+i,p=k*CHANNELS,s=impactShape(i*step-half,j*step-half);
  heights[k]=s.h;data[p]=s.alpha;data[p+1]=s.tone;data[p+4]=s.replace;
 }
 for(let j=0;j<size;j++)for(let i=0;i<size;i++){
  const k=j*size+i,p=k*CHANNELS;
  if(!data[p])continue;
  const left=j*size+Math.max(0,i-1),right=j*size+Math.min(size-1,i+1),
    bottom=Math.max(j-1,0)*size+i,top=Math.min(j+1,size-1)*size+i;
  // Derivatives of dimensionless relief vs normalized real horizontal distance.
  // Limit pathological texture noise, not the physical crater radius.
  data[p+2]=clamp((heights[right]-heights[left])/(step*(i>0&&i<size-1?2:1)),-.8,.8);
  data[p+3]=clamp((heights[top]-heights[bottom])/(step*(j>0&&j<size-1?2:1)),-.8,.8);
 }
 return {size,half,data};
}
export function impactPatch(){return cachedPatch??(cachedPatch=buildImpactPatch());}
/** sample into caller-held scratch array (no per-pixel allocation in globe). */
export function sampleImpact(patch,x,y,out){
 const {size,half,data}=patch;
 if(Math.abs(x)>=half||Math.abs(y)>=half){out[0]=0;out[1]=1;out[2]=out[3]=out[4]=0;return out;}
 const fx=(x/half+1)*(size-1)*.5,fy=(y/half+1)*(size-1)*.5,i=Math.min(size-2,Math.floor(fx)),j=Math.min(size-2,Math.floor(fy)),
   ax=fx-i,ay=fy-j,k=(j*size+i)*CHANNELS,next=k+size*CHANNELS;
 for(let c=0;c<CHANNELS;c++)out[c]=mix(mix(data[k+c],data[k+c+CHANNELS],ax),mix(data[next+c],data[next+c+CHANNELS],ax),ay);
 return out;
}
export function impactIncidence(flat,slopeX,slopeY,sunEast,sunNorth){
 return clamp((flat-slopeX*sunEast-slopeY*sunNorth)/Math.sqrt(1+slopeX*slopeX+slopeY*slopeY),-1,1);
}
export function impactSun(sun){
 if(!Number.isFinite(sun?.lat)||!Number.isFinite(sun?.lon))return null;
 const n=vector(sun.lat,sun.lon);return {up:dot(n,center),east:dot(n,east),north:dot(n,north)};
}
const lightLevel=v=>.14+.08*clamp((v+.10)/.10,0,1)+.84*Math.sqrt(Math.max(0,v));
const RELIEF_LIGHT=Object.freeze({east:-.66,north:.53,up:Math.sqrt(1-.66**2-.53**2)}); // oblique illumination for inspection
const insetCache=new WeakMap(),insetGeometry=new WeakMap();
function localGround(x,y){
 return .010*noise(x*2.4-14,y*2.4+8)+.004*noise(x*9.3,y*9.3)+.00085*noise(x*35.1+17,y*35.1-7);
}
function makeInsetGeometry(canvas,w,h){
 const saved=insetGeometry.get(canvas);if(saved?.w===w&&saved?.h===h)return saved.data;
 const result=new Float32Array(w*h*5),p=impactPatch(),s=new Float64Array(CHANNELS);
 const scale=IMPACT_INSET_WIDTH_KM/w/IMPACT_RADIUS_KM,dx=Math.max(.012,scale);
 for(let j=0;j<h;j++)for(let i=0;i<w;i++){
  const x=(i+.5-w/2)*scale,y=(h/2-j-.5)*scale,k=(j*w+i)*5,
    baseNoise=.37*noise(x*2.7-44,y*2.7+18)+.27*noise(x*9.1,y*9.1)+.22*noise(x*31.4+5,y*31.4-9)+.14*noise(x*73.9-35,y*73.9+21),
    strata=.5+.5*Math.sin(.28*x+1.9*y+noise(x*1.6,y*1.6)*4),grain=1+(baseNoise-.5)*.34+(strata-.5)*.045;
  sampleImpact(p,x,y,s);
  const a=s[0],texture=mix(grain,1+(baseNoise-.5)*.16,s[4]),color=mix(texture,texture*s[1],a);
  const floorTint=s[4]*Math.max(0,1-s[1]);
  // Background roughness is a procedural analog of rock/dust, not a reconstruction
  // of actual MOLA at this resolution. Scar slopes then smoothly replace it.
  const bgX=(localGround(x+dx,y)-localGround(x-dx,y))/(2*dx),
        bgY=(localGround(x,y+dx)-localGround(x,y-dx))/(2*dx);
  result[k]=174*color-5*floorTint;result[k+1]=113*color-3*floorTint;result[k+2]=75*color+5*floorTint;
  result[k+3]=bgX*(1-s[4])+s[2]*a;result[k+4]=bgY*(1-s[4])+s[3]*a;
 }
 insetGeometry.set(canvas,{w,h,data:result});return result;
}
/** North-up, fixed true scale local reconstruction, not satellite imagery.
 *  In default inspection mode a static oblique light shows the relief even at
 *  Martian night. 'solar' instead follows the selected archive instant. */
export function drawImpactInset(canvas,sun,{light='relief'}={}){
 if(!canvas||!['relief','solar'].includes(light))return false;
 const rect=canvas.getBoundingClientRect?.(),width=canvas.clientWidth||rect?.width,height=canvas.clientHeight||rect?.height;
 if(!(width>0&&height>0))return false;
 const illum=light==='relief'?RELIEF_LIGHT:impactSun(sun);if(!illum)return false;
 const res=Math.min(globalThis.devicePixelRatio||1,900/Math.max(width,height)),
   w=Math.max(2,Math.round(width*res)),h=Math.max(2,Math.round(height*res));
 // A change smaller than this direction precision is not visually meaningful;
 // repeated same-Sun callbacks from global spin do not continuously redraw.
 const key=[w,h,light,illum.east.toFixed(5),illum.north.toFixed(5),illum.up.toFixed(5)].join(':');
 if(insetCache.get(canvas)===key)return true;
 const ctx=canvas.getContext('2d',{alpha:false});if(!ctx)return false;
 canvas.width=w;canvas.height=h;
 const img=ctx.createImageData(w,h),data=img.data,geom=makeInsetGeometry(canvas,w,h);
 for(let i=0,k=0;i<data.length;i+=4,k+=5){
  const shaded=lightLevel(impactIncidence(illum.up,geom[k+3],geom[k+4],illum.east,illum.north));
  data[i]=geom[k]*shaded;data[i+1]=geom[k+1]*shaded;data[i+2]=geom[k+2]*shaded;data[i+3]=255;
 }
 ctx.putImageData(img,0,0);
 // Compact north arrow and metric scale in CSS-relative units, independent of DPR.
 ctx.save();ctx.setTransform(w/width,0,0,h/height,0,0);ctx.font='600 11px system-ui, sans-serif';ctx.lineWidth=1.5;
 ctx.fillStyle='rgba(20,19,17,.75)';ctx.fillRect(8,8,25,40);ctx.strokeStyle='#f0e2c9';ctx.fillStyle='#f0e2c9';
 ctx.textAlign='center';ctx.textBaseline='top';ctx.fillText('С',20.5,11);ctx.beginPath();ctx.moveTo(20.5,44);ctx.lineTo(20.5,27);ctx.lineTo(16.5,32);ctx.moveTo(20.5,27);ctx.lineTo(24.5,32);ctx.stroke();
 const bar=5/IMPACT_INSET_WIDTH_KM*width,bx=18,by=height-13;
 ctx.fillStyle='rgba(20,19,17,.75)';ctx.fillRect(8,by-22,bar+20,29);
 ctx.strokeStyle='#f0e2c9';ctx.fillStyle='#f0e2c9';ctx.lineWidth=2;ctx.textBaseline='bottom';ctx.fillText('5 км',bx+bar/2,by-5);
 ctx.beginPath();ctx.moveTo(bx,by-4);ctx.lineTo(bx,by);ctx.lineTo(bx+bar,by);ctx.lineTo(bx+bar,by-4);ctx.stroke();ctx.restore();
 canvas.dataset.scenario='fictional-crater';canvas.dataset.spanKm=String(IMPACT_INSET_WIDTH_KM);canvas.dataset.craterDiameterKm=String(IMPACT_SITE.diameterKm);
 canvas.dataset.light=light;canvas.dataset.incidence=String(illum.up);insetCache.set(canvas,key);return true;
}
