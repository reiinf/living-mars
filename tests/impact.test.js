import test from 'node:test';
import assert from 'node:assert/strict';
import {IMPACT_SITE,FRACTURE_SITE,MARS_RADIUS_KM,IMPACT_RADIUS_KM,IMPACT_ANGULAR_RADIUS,IMPACT_SUPPORT,
 IMPACT_INSET_WIDTH_KM,ORIGIN_SEPARATION_KM,distanceKm,impactAt,impactCoordinates,rimPoint,impactFrame,impactShape,
 buildImpactPatch,sampleImpact,impactIncidence,impactSun} from '../src/impact.js';
import {project} from '../src/globe.js';
const close=(a,b,tol=1e-10)=>assert.ok(Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=tol,`${a} vs ${b}`);
const dot=(a,b)=>a.reduce((s,n,i)=>s+n*b[i],0);
const rad=Math.PI/180;

test('one frozen, deliberately fictional geographic origin; fracture location is nearby but distinct',()=>{
 assert.deepEqual([IMPACT_SITE.lat,IMPACT_SITE.lon,IMPACT_SITE.diameterKm],[8.3,165.4,12]);
 assert.deepEqual([FRACTURE_SITE.lat,FRACTURE_SITE.lon],[8,165.8]);
 assert(Object.isFrozen(IMPACT_SITE)&&Object.isFrozen(FRACTURE_SITE));
 assert(IMPACT_SITE.fictional&&FRACTURE_SITE.fictional);
 assert(ORIGIN_SEPARATION_KM>29&&ORIGIN_SEPARATION_KM<30);
 assert.equal(impactAt(FRACTURE_SITE.lat,FRACTURE_SITE.lon),null);
 assert.equal(impactAt(-IMPACT_SITE.lat,IMPACT_SITE.lon-180),null);
 const center=impactAt(IMPACT_SITE.lat,IMPACT_SITE.lon);
 assert.equal(center.zone,'bowl');close(center.distanceKm,0);
 assert.equal(center.diameterKm,12);
 close(IMPACT_RADIUS_KM,IMPACT_ANGULAR_RADIUS*MARS_RADIUS_KM);
 close(IMPACT_SITE.diameterKm/IMPACT_INSET_WIDTH_KM,.3);
});

test('rim uses true surface distances and fixed geographic local coordinates, not screen exaggeration',()=>{
 for(let i=0;i<60;i++){
  const theta=i*Math.PI*2/60,p=rimPoint(theta),local=impactCoordinates(p.lat,p.lon);
  close(distanceKm(IMPACT_SITE,p),6,1e-8);
  close(local.x,Math.cos(theta),1e-9);close(local.y,Math.sin(theta),1e-9);
  const wrapped=impactCoordinates(p.lat,p.lon+360);close(wrapped.x,local.x,1e-9);close(wrapped.y,local.y,1e-9);
 }
 const n=impactCoordinates(IMPACT_SITE.lat,IMPACT_SITE.lon);
 close(n.x,0,1e-9);close(n.y,0,1e-9);
 assert.equal(impactCoordinates(-IMPACT_SITE.lat,IMPACT_SITE.lon-180),null);
 assert.equal(impactAt(95,0),null);
 // On a typical 500px visible globe with 640% focus the actual crater is
 // under 6px in diameter. The visible large inset is explicitly separate.
 const radiusPx=250*6.4,diameter=2*radiusPx*Math.sin(IMPACT_ANGULAR_RADIUS);
 assert(diameter<6&&diameter>5);
});

test('orbit/camera rotation preserves tangent coordinates, and front/back visibility has correct geometry',()=>{
 const azimuth=1.3,p=rimPoint(azimuth);
 for(const tilt of [-1.52,-.4,0,.4,1.52])for(const yaw of [-3.02,-1,0,2.4,3.13]){
  const frame=impactFrame(project,tilt,yaw),n=project(p.lat,p.lon,tilt,yaw);
  for(const a of [frame.center,frame.east,frame.north])close(dot(a,a),1);
  close(dot(frame.center,frame.east),0);close(dot(frame.east,frame.north),0);close(dot(frame.north,frame.center),0);
  close(dot(n,frame.east)/Math.sin(IMPACT_ANGULAR_RADIUS),Math.cos(azimuth),1e-9);
  close(dot(n,frame.north)/Math.sin(IMPACT_ANGULAR_RADIUS),Math.sin(azimuth),1e-9);
 }
 close(impactFrame(project,IMPACT_SITE.lat*rad,IMPACT_SITE.lon*rad).center[2],1);
 close(impactFrame(project,-IMPACT_SITE.lat*rad,(IMPACT_SITE.lon-180)*rad).center[2],-1);
});

test('compact fictional morphology: depressed interior, central uplift, irregular raised rim and finite apron',()=>{
 const c=impactShape(0,0),floor=impactShape(.32,.08),rim=impactShape(1,0),outside=impactShape(IMPACT_SUPPORT+.01,0);
 assert(c.h<0&&floor.h<c.h&&rim.h>0);assert(c.alpha>0&&rim.alpha>0);
 assert.deepEqual(outside,{h:0,alpha:0,tone:1,replace:0});
 let shapeCount=0,streakCount=0;
 for(let j=0;j<20;j++)for(let i=0;i<60;i++){
  const a=i/60*Math.PI*2,r=j/20*IMPACT_SUPPORT,s=impactShape(r*Math.cos(a),r*Math.sin(a));
  assert(Object.values(s).every(Number.isFinite));assert(s.alpha>=0&&s.alpha<=1);assert(s.tone>=.7&&s.tone<=1.29);
  if(s.alpha>0&&r>1.3)streakCount++;if(s.h>0&&r>.9&&r<1.1)shapeCount++;
 }
 assert(shapeCount>20&&streakCount>20);
});

test('procedural patch deterministic, continuously sampled and zero outside its support',()=>{
 const a=buildImpactPatch(97),b=buildImpactPatch(97);assert.deepEqual(a.data,b.data);
 assert(a.data.every(Number.isFinite));
 const out=new Float64Array(5);
 const o=sampleImpact(a,0,0,out);assert.equal(o,out);close(o[0],impactShape(0,0).alpha,1e-6);
 sampleImpact(a,IMPACT_SUPPORT*2,0,out);assert.deepEqual([...out],[0,1,0,0,0]);
 const p=Array.from(sampleImpact(a,.372,.452,out)),v=Array.from(sampleImpact(a,.37200001,.45200001,out));
 for(let k=0;k<5;k++)close(p[k],v[k],1e-5);
});

test('scenario normal illumination responds to geographic Sun; no glow in deep night',()=>{
 const noon=impactSun({lat:IMPACT_SITE.lat,lon:IMPACT_SITE.lon}),night=impactSun({lat:-IMPACT_SITE.lat,lon:IMPACT_SITE.lon-180});
 close(noon.up,1);close(night.up,-1);
 close(impactIncidence(noon.up,0,0,noon.east,noon.north),1);
 close(impactIncidence(night.up,0,0,night.east,night.north),-1);
 assert(impactIncidence(night.up,.4,-.3,night.east,night.north)<0);
 const sun=impactSun({lat:IMPACT_SITE.lat,lon:IMPACT_SITE.lon-40});
 const facing=impactIncidence(sun.up,.35,0,sun.east,sun.north),away=impactIncidence(sun.up,-.35,0,sun.east,sun.north);
 assert(facing>away);
});
