import test from 'node:test';
import assert from 'node:assert/strict';
import {THERMAL_STOPS,THERMAL_LUT,thermalIndex,thermalColor,isothermInk,isothermLabels} from '../src/thermal-map.js';
import {surfaceAmplitude,surfaceLatitudePart,surfaceTemperature,estimateTemperature,solarAt,sunlight} from '../src/solar.js';

const R=Math.PI/180;
const rect=(lat,lon,tilt,yaw)=>{
 const a=lat*R,b=lon*R-yaw,c=Math.cos(a),s=Math.sin(a);
 return [c*Math.sin(b),s*Math.cos(tilt)-c*Math.cos(b)*Math.sin(tilt),s*Math.sin(tilt)+c*Math.cos(b)*Math.cos(tilt)];
};

test('fixed colour scale for every date: legend anchors, saturation, interpolation and no-data',()=>{
 for(const [t,col] of THERMAL_STOPS){
   assert.deepEqual(thermalColor(t),col);
   assert.deepEqual(Array.from(THERMAL_LUT.slice(thermalIndex(t),thermalIndex(t)+3)),col);
 }
 assert.deepEqual(thermalColor(-999),thermalColor(-120));
 assert.deepEqual(thermalColor(999),thermalColor(40));
 assert.deepEqual(thermalColor(-60),[81,139,158]);assert.equal(thermalColor(NaN),null);
});
test('render and probe agree for all camera orientations, including antimeridian and poles',()=>{
 const epoch=Date.parse('2026-12-25T17:18:24.945Z');
 for(const ms of [0,6e7,3e9])for(const [temp,pressure] of [[-63,6.36],[1.14,123],[-75,0]]){
  const sun=solarAt(epoch,epoch+ms),amp=surfaceAmplitude(pressure);
  for(const [lat,lon] of [[0,0],[90,135],[-89.999,0],[-13.9,-58.6],[-42.4,70.5],[18.4,-134],[23,179.999],[23,-180.001]]){
   const probe=estimateTemperature({temp,pressure},lat,lon,sun);
   // A saved pre-0.6 equation checks the legacy values independently.
   const former=temp+36*(1/3-Math.sin(lat*R)**2)+(5+45/(1+Math.max(0,pressure)/80))*sunlight(lat,lon,sun);
   assert.equal(probe.temperature,former);
   for(const [tilt,yaw] of [[0,0],[-.8,2.4],[.59,-1.7],[.001,Math.PI]]){
    const [x,y,z]=rect(lat,lon,tilt,yaw),[sx,sy,sz]=rect(sun.lat,sun.lon,tilt,yaw);
    const sine=y*Math.cos(tilt)+z*Math.sin(tilt),inc=x*sx+y*sy+z*sz;
    assert(Math.abs(surfaceTemperature(temp,surfaceLatitudePart(sine),amp,inc)-probe.temperature)<1e-10);
   }
  }
 }
});
test('isolines mark multiples of 20 °C, stay thin at zoom, and do not paint a flat extremum',()=>{
 const ink=(t,px=100,amp=40)=>isothermInk(t,amp,0,0,0,1,.6,0,.8,1,0,px);
 assert(ink(-60)>0);assert(ink(0)>ink(-60));
 assert.equal(ink(-50),0);assert(ink(-59.94,100)>0);assert.equal(ink(-59.94,1000),0);
 assert.equal(ink(-60,100,0),0);assert.equal(ink(-60,0),0);
 assert.equal(isothermInk(-60,40,0,1,0,.01,1,0,0,1,0,100),0);
});

test('cartographic labels sit on the same geographic isotherm, stay in view, and avoid collisions',()=>{
 const state={temp:-63,pressure:6.36},sun={lat:12,lon:-118};
 for(const [w,h,zoom] of [[700,550,1],[320,270,1],[1100,680,3]]){
  const p={mean:state.temp,amplitude:surfaceAmplitude(state.pressure),sun,tilt:.16,yaw:(sun.lon+38)*R,width:w,height:h,radius:Math.min(w,h)*.45*zoom,project:rect};
  const labels=isothermLabels(p);assert(labels.length>0&&labels.length<=(w<360?2:4));
  for(const l of labels){assert(Math.abs(estimateTemperature(state,l.lat,l.lon,sun).temperature-l.value)<1e-9);assert(l.x>15&&l.x<w-15&&l.y>10&&l.y<h-10);}
  assert.equal(new Set(labels.map(l=>l.value)).size,labels.length);
  assert.deepEqual(isothermLabels({...p,mean:null}),[]);assert.deepEqual(isothermLabels({...p,radius:0}),[]);
 }
});
