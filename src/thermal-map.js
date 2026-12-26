// Surface estimates only. No interpolation of the three soil/ice columns.
// Color stops in °C; identical scale across all dates, sites, and zoom levels.
import {clamp,SURFACE_LATITUDE_SCALE,surfaceLatitudePart} from './solar.js';

export const THERMAL_STOPS=Object.freeze([
 [-120,[41,39,70]],[-80,[65,102,147]],[-40,[97,175,169]],
 [0,[241,189,118]],[40,[200,91,73]]
].map(([value,rgb])=>Object.freeze([value,Object.freeze(rgb)])));
const minimum=THERMAL_STOPS[0][0],maximum=THERMAL_STOPS.at(-1)[0],steps=4; // quarter-degree sampling
export function thermalColor(temp){
 if(!Number.isFinite(temp))return null;
 const t=clamp(temp,minimum,maximum);
 const hi=Math.max(1,THERMAL_STOPS.findIndex(([end])=>t<=end)),[a,low]=THERMAL_STOPS[hi-1],[b,high]=THERMAL_STOPS[hi];
 return low.map((c,i)=>Math.round(c+(high[i]-c)*(t-a)/(b-a)));
}
export const THERMAL_LUT=new Uint8ClampedArray((1+(maximum-minimum)*steps)*3);
for(let i=0;i<THERMAL_LUT.length/3;i++)THERMAL_LUT.set(thermalColor(minimum+i/steps),i*3);
export const thermalIndex=temp=>Math.round((clamp(temp,minimum,maximum)-minimum)*steps)*3;

// Draw a thin cartographic line, rather than a fixed temperature band (which
// would turn into a large solid patch in locally uniform temperatures).
// dT/dx, dT/dy use the same latitude and sunlight terms as the probe;
// x,y,z form the orthographic surface normal. screenRadius is in CSS px.
export function isothermInk(temp,amplitude,sinLat,x,y,z,sx,sy,sz,cosTilt,sinTilt,screenRadius){
 const distance=Math.abs(temp-20*Math.round(temp/20));
 if(distance>2||z<.035||!(screenRadius>0))return 0;
 const dz=amplitude*sz-2*SURFACE_LATITUDE_SCALE*sinLat*sinTilt;
 const dx=amplitude*sx-dz*x/z,dy=amplitude*sy-2*SURFACE_LATITUDE_SCALE*sinLat*cosTilt-dz*y/z;
 const gradient=(Math.abs(dx)+Math.abs(dy))/screenRadius; // conservative per-pixel footprint
 if(gradient<1e-5)return 0;
 const width=Math.min(2,gradient*(Math.abs(temp)<10?1.05:.75));
 return Math.max(0,1-distance/width)*(Math.abs(temp)<10?.45:.31);
}

// Place labels on calculated isolines, not in fixed screen locations. Solving
// at a fixed latitude yields the two longitudes of that surface temperature.
export function isothermLabels({mean,amplitude,sun,tilt,yaw,width,height,radius,project}){
 if(!Number.isFinite(mean)||!(amplitude>0)||!(radius>0)||width<215||height<160)return [];
 const rad=Math.PI/180,sl=Math.sin(sun.lat*rad),cl=Math.cos(sun.lat*rad);
 const latitudes=[30,-34,6,56,-58,-13,68,-72],labels=[];
 const limit=width<360?2:width<560?3:4;
 for(const [k,value] of [0,-40,-80,-20,-60,-100,20,-120,40].entries()){
  let chosen=null;
  for(let n=0;n<latitudes.length&&!chosen;n++){
   const lat=latitudes[(n+k)%latitudes.length],s=Math.sin(lat*rad),c=Math.cos(lat*rad);
   const denom=amplitude*c*cl;if(Math.abs(denom)<1e-10)continue;
   const cosHour=(value-mean-surfaceLatitudePart(s)-amplitude*s*sl)/denom;
   if(Math.abs(cosHour)>=.995)continue;
   const hour=Math.acos(cosHour)/rad;
   for(const sign of [+1,-1]){
    const lon=sun.lon+sign*hour,[nx,ny,nz]=project(lat,lon,tilt,yaw);
    const x=width/2+nx*radius,y=height/2-ny*radius;
    if(nz<.42||x<32||width-x<32||y<46||height-y<38)continue;
    if(labels.some(l=>Math.abs(l.x-x)<74&&Math.abs(l.y-y)<40))continue;
    chosen={value,x,y,lat,lon};break;
   }
  }
  if(chosen)labels.push(chosen);if(labels.length===limit)break;
 }
 return labels;
}
