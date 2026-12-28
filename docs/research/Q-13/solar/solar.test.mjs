import test from 'node:test';
import assert from 'node:assert/strict';
import {dailySW,directionalSW,prepareDailySW,prepareGeometry,upwardHG} from './solar.mjs';
import {regolithRatio,diffuseRatio,angularAlbedo,directRatios} from './surface.mjs';
const eps=(a,b,tol=1e-10)=>assert(Math.abs(a-b)<=tol,`${a} vs ${b}, tolerance ${tol}`);
const closed=x=>{for(const n of [x.incoming,x.reflected,x.surfaceAbsorbed,x.directAtGround,x.diffuseAtGround,...x.layerAbsorbed])assert(n>=0&&Number.isFinite(n));
 eps(x.incoming,x.surfaceAbsorbed+x.reflected+x.layerAbsorbed.reduce((a,b)=>a+b,0),1e-8*Math.max(1,x.incoming))};
const layers=[{tauVis:.25,omega:.93,g:.65},{tauVis:.25,omega:.93,g:.65}];
test('clear-sky direct and diffuse flux, no extra reflection',()=>{
 const r=directionalSW({S:600,mu:.5,albedoDirect:.25,albedoDiffuse:.4,layers:[]});
 assert.deepEqual(r,{incoming:600,surfaceAbsorbed:450,layerAbsorbed:[],reflected:150,directAtGround:600,diffuseAtGround:0});closed(r);
});
test('Beer-Lambert pure absorption, including surface reflected diffuse return',()=>{
 const S=600,mu=.45,A=.3,muD=1/Math.sqrt(3),depth=[.2,.3],r=directionalSW({S,mu,albedo:A,layers:depth.map(tauVis=>({tauVis,omega:0}))});
 const B=S*Math.exp(-.5/mu);eps(r.directAtGround,B,1e-9);eps(r.diffuseAtGround,0);eps(r.reflected,A*B*Math.exp(-.5/muD),1e-9);eps(r.surfaceAbsorbed,(1-A)*B,1e-9);closed(r);
});
test('pure conservative scattering: no atmospheric absorption; perfect surface reflects all',()=>{
 for(const mu of [.015,.33,1])for(const g of [0,.65,.99])for(const tauVis of [.05,2,7]){
  const r=directionalSW({S:200,mu,albedo:1,layers:[{tauVis,omega:1,g},{tauVis,omega:1,g}],nSource:12});
  eps(r.reflected,200,1e-8);eps(r.layerAbsorbed[0],0,1e-8);eps(r.layerAbsorbed[1],0,1e-8);eps(r.surfaceAbsorbed,0);closed(r);
 }
});
test('natural dust absorbs/scatters separately; no use of incoming as TOA albedo',()=>{
 for(const mu of [.01,.1,.2,.5,1])for(const tau of [0,.02,.5,2,5])for(const A of [0,.2,.6,1]){
  const r=directionalSW({S:500,mu,albedo:A,layers:[{tauVis:tau/2},{tauVis:tau/2}]});closed(r);eps(r.directAtGround,500*Math.exp(-tau/mu),1e-10);
  if(tau>0&&A<1)assert(r.layerAbsorbed.every(x=>x>0));
 }
});
test('HG hemisphere probability limits and isotropic case',()=>{
 for(const m of [0,.1,.5,1])eps(upwardHG(m,0),.5);
 for(const g of [.15,.65,.9]){eps(upwardHG(0,g),.5);eps(upwardHG(1,g),(1-g*g)/(2*g)*(1/Math.sqrt(1+g*g)-1/(1+g)));
  assert(upwardHG(.2,g)>upwardHG(.8,g));}
});
test('same optical thickness split does not change integrated flux materially',()=>{
 for(const tau of [.05,.5,2,5])for(const mu of [.2,.5,.9]){
  const x={S:600,mu,albedo:.23},one=directionalSW({...x,layers:[{tauVis:tau}]}),two=directionalSW({...x,layers:[{tauVis:tau/2},{tauVis:tau/2}],nSource:24});
  eps(one.directAtGround,two.directAtGround,1e-10);eps(one.reflected,two.reflected,0.31);eps(one.surfaceAbsorbed,two.surfaceAbsorbed,.81);
 }
});
test('true day/night geometry; polar night has no SW',()=>{
 const q={band:{u:.98,v:1},declinationRad:-.43,Snormal:600,albedo:.23,layers};
 assert.equal(prepareGeometry(q.band,q.declinationRad).length,0);
 const dark=dailySW(q);assert.equal(dark.incoming,0);closed(dark);assert.throws(()=>dailySW({...q,normalizeTo:1}),/polar night/);
 const day=dailySW({...q,declinationRad:.43});assert(day.incoming>240);closed(day);
 assert.throws(()=>directionalSW({S:1,mu:0,albedo:.2}),/horizon/);
});
test('equatorial daily geometry and quadrature precision including polar terminator',()=>{
 const r=dailySW({band:{u:-1e-8,v:1e-8},declinationRad:0,Snormal:600,albedo:.23});eps(r.incoming,600/Math.PI,1e-7);
 for(const z of [[-.1,.1,0],[.8,1,.43],[.8,1,-.43]]){
  const q={band:{u:z[0],v:z[1]},declinationRad:z[2],Snormal:600,albedo:.23,layers};
  const a=dailySW(q),b=dailySW({...q,nLat:40,nHour:32,nSource:16});closed(a);closed(b);
  eps(a.incoming,b.incoming,.12);eps(a.reflected,b.reflected,.05);eps(a.surfaceAbsorbed,b.surfaceAbsorbed,.07);
 }
});
test('prepared optical coefficients exactly match ordinary daily integration, time-varying frost',()=>{
 const q={band:{u:.2,v:.3},declinationRad:.3,Snormal:600,normalizeTo:199.5,layers};
 const get=prepareDailySW(q);
 for(const A of [.2,.7,angularAlbedo({bareAlbedo:.23,frostAlbedo:.51,frostFraction:.4})]){
  const a=dailySW({...q,albedo:A}),b=get(A);assert.deepEqual(a,b);eps(b.incoming,199.5);closed(b);
 }
});
test('published regolith angular sensitivity anchored at 45 degrees and no frost extrapolation',()=>{
 for(const [deg,r] of directRatios)eps(regolithRatio(Math.cos(deg*Math.PI/180)),r);
 eps(regolithRatio(1),.907);eps(regolithRatio(0),1.138);eps(regolithRatio(Math.SQRT1_2),1);
 let R=0;for(let i=0;i<10000;i++){const u=(i+.5)/10000;R+=2*u*regolithRatio(u)/10000;}
 eps(diffuseRatio,R,1e-7);eps(diffuseRatio,1.001092765238,1e-8);
 for(const mu of [.1,.5,1]){const A=angularAlbedo({bareAlbedo:.2,frostAlbedo:.51,frostFraction:1})(mu);assert.deepEqual(A,{albedoDirect:.51,albedoDiffuse:.51});const B=angularAlbedo({bareAlbedo:.23,frostAlbedo:.51,frostFraction:.4,amplitude:0})(mu);eps(B.albedoDirect,.342);eps(B.albedoDiffuse,.342);}
});

