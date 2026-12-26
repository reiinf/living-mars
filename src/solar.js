// Observation-only geometry and a transparent, illustrative temperature estimate.
// This module cannot change the climate engine, historical frames or events.
export const SOL_MS=88_775_000; // NASA Mars solar day: 24h 39m 35s.
const R=Math.PI/180,T=Math.PI*2;
export const clamp=(n,min,max)=>Math.min(max,Math.max(min,n));
export const wrapLongitude=n=>((n+180)%360+360)%360-180;
const wrapHours=n=>((n%24)+24)%24;
export function solarAt(epoch,ms){
 const elapsed=Math.max(0,ms-epoch),age=elapsed/SOL_MS;
 // A deliberately chosen initial phase, not a reconstruction of Mars ephemerides.
 // The subsolar point moves west in the body-fixed east-positive coordinate frame.
 const lon=wrapLongitude(-118-360*(age-Math.floor(age)));
 const lat=25.2*Math.sin(T*elapsed/(687*86_400_000)+Math.asin(12/25.2));
 return {lon,lat,sol:Math.floor(age)+1,phase:age-Math.floor(age)};
}
export function localSolarTime(lon,sun){return wrapHours(12+wrapLongitude(lon-sun.lon)/15);}
export function sunlight(lat,lon,sun){
 const a=lat*R,b=sun.lat*R;
 return clamp(Math.sin(a)*Math.sin(b)+Math.cos(a)*Math.cos(b)*Math.cos((lon-sun.lon)*R),-1,1);
}
// Inverse of the orthographic projection used by the renderer.
export function unproject(x,y,tilt,yaw){
 const rr=x*x+y*y;if(!Number.isFinite(rr)||rr>1)return null;
 const z=Math.sqrt(Math.max(0,1-rr)),ct=Math.cos(tilt),st=Math.sin(tilt);
 return {lat:Math.asin(clamp(y*ct+z*st,-1,1))/R,lon:wrapLongitude((Math.atan2(x,z*ct-y*st)+yaw)/R)};
}
// Public display kernel shared by the pointer probe and the thermal atlas.
// The terrain image, landform height and camera never enter this estimate.
export const SURFACE_LATITUDE_SCALE=36;
export const surfaceLatitudePart=sinLat=>SURFACE_LATITUDE_SCALE*(1/3-sinLat*sinLat);
export const surfaceAmplitude=pressure=>5+45/(1+Math.max(0,pressure)/80);
export const surfaceTemperature=(mean,latitudePart,amplitude,incidence)=>mean+latitudePart+amplitude*incidence;
export function estimateTemperature(state,lat,lon,sun){
 const incident=sunlight(lat,lon,sun),latitudePart=surfaceLatitudePart(Math.sin(lat*R));
 // A qualitative smaller day-night contrast in a denser atmosphere. This is
 // not a radiative-transfer/boundary-layer model or a new simulation rule.
 const amplitude=surfaceAmplitude(state.pressure);
 const lightPart=amplitude*incident;
 return {temperature:surfaceTemperature(state.temp,latitudePart,amplitude,incident),base:state.temp,latitudePart,lightPart,
  localTime:localSolarTime(lon,sun),incident,amplitude,phase:incident>.035?'day':incident<-.035?'night':'twilight'};
}
export function coordinateText(lat,lon){
 const fmt=n=>Math.abs(n).toFixed(1).replace('.',',');
 return fmt(lat)+'° '+(lat>=0?'С':'Ю')+' · '+fmt(lon)+'° '+(lon>=0?'В':'З');
}
export function solarTimeText(hours){
 const min=Math.floor(wrapHours(hours)*60);
 return String(Math.floor(min/60)).padStart(2,'0')+':'+String(min%60).padStart(2,'0');
}
