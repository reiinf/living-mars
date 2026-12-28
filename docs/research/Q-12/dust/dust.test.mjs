import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';import {createHash} from 'node:crypto';
import {slabSW,shortwave,dustIR,dustLW,dustMassM2,splitOpticalDepth} from './dust.mjs';
const near=(x,y,t=1e-12)=>assert(Math.abs(x-y)<=t*Math.max(1,Math.abs(y)),`${x} != ${y}`);
test('vacuum, pure absorption, forward-only or pure scattering limits',()=>{
 assert.deepEqual(slabSW({tauVis:0}),{r:0,t:1,a:0});
 const a=slabSW({tauVis:.7,mu:.5,omega:0});near(a.r,0);near(a.t,Math.exp(-1.4));near(a.a,1-a.t);
 assert.deepEqual(slabSW({tauVis:10,omega:1,g:1}),{r:0,t:1,a:0});const b=slabSW({tauVis:8.5,omega:1,g:.65});near(b.a,0);near(b.r+b.t,1);
});
test('absorption, reflection, surface and TOA energy bounded at night and every visible tau',()=>{
 for(const tauVis of [0,1e-13,.01,.2,.5,.7,1.1,8.5,50,1000])for(const albedo of [0,.23,.5,.98,1])for(const omega of [0,.90,.93,.97,1])for(const mu of [.1,.5,1]){
  const a=slabSW({tauVis,omega,mu});near(a.r+a.t+a.a,1);
  assert([a.r,a.t,a.a].every(v=>v>=0&&v<=1));const r=shortwave({tauVis,omega,mu,albedo,S:300});near(r.surfaceAbsorbed+r.airAbsorbed+r.reflected,300);assert(Object.values(r).every(v=>v>=0&&v<=300+1e-10));
 }
 assert.deepEqual(shortwave({S:0,tauVis:.5,albedo:.23}),{surfaceAbsorbed:0,airAbsorbed:0,reflected:0});
 assert.throws(()=>slabSW({tauVis:-1}));assert.throws(()=>slabSW({tauVis:1,mu:0}));assert.throws(()=>slabSW({tauVis:1,omega:1.1}));
});
test('adding two same-temperature purely optical SW slabs reproduces homogeneous optical column',()=>{
 for(const tau of [.2,.7,8.5]){const a=slabSW({tauVis:tau*.3}),b=slabSW({tauVis:tau*.7}),total=slabSW({tauVis:tau});const r=b.r+b.t*b.t*a.r/(1-b.r*a.r),t=a.t*b.t/(1-a.r*b.r);near(r,total.r);near(t,total.t);near(1-r-t,total.a);}
});
test('visible extinction and monochromatic IR absorption are distinct; LW transmission and splitting close',()=>{
 const p=dustIR({tauVis:.5});near(p.tau93,.5/2.6);near(p.transmission,Math.exp(-1.66*.5/2.6));
 near(dustLW({co2Emissivity:.1,tauVis:0}),.1);near(dustLW({co2Emissivity:.2,tauVis:.5,grayFactor:0}),.2);
 const a=splitOpticalDepth(p.tauGray,[.2,.8]);near(a.reduce((q,w)=>q+w,0),p.tauGray);near(a.reduce((q,w)=>q*Math.exp(-1.66*w),1),p.transmission);assert.throws(()=>splitOpticalDepth(.5,[.3,.3]));
});
test('finite provisional dust mass per m² splits without injection',()=>{
 const v=dustMassM2({tauVis:.5});near(v.massExtinctionM2Kg,400);near(v.massKgM2,.00125);
 const sum=splitOpticalDepth(.5,[.2,.8]).reduce((a,tauVis)=>a+dustMassM2({tauVis}).massKgM2,0);near(sum,v.massKgM2);
 assert.equal(dustMassM2({tauVis:0}).massKgM2,0);assert.throws(()=>dustMassM2({tauVis:1,Qext:0}));
});
test('observed MY26 input is exact; unknown areas and uncertainties stay separate',()=>{
 const raw=fs.readFileSync(new URL('./observed-dust.json',import.meta.url));assert.equal(createHash('sha256').update(raw).digest('hex'),'d45902d5f8391978fcd8b31c2951d3a258e92ef17ef987e2e6379883e72ad70e');
 const x=JSON.parse(raw);assert.equal(x.maps.length,30);assert.equal(x.latBandEdges.length,37);
 for(const m of x.maps){assert.equal(m.bands.length,36);for(const g of m.bands){assert(g.observedAreaFraction>=0&&g.observedAreaFraction<=1);if(g.observedAreaFraction<.5)assert.equal(g.usableMeanTauVisLocal,null);if(g.usableMeanTauVisLocal!==null)near(g.usableMeanTauVisLocal,2.6*g.tau93localMean,1e-6);}}
 const q=x.maps.find(m=>m.sol===382);assert.equal(q.ls,185.51);assert.equal(q.northernHeldOutLatBand65to75.usableMeanTauVisLocal,.477448);assert(q.northernHeldOutLatBand65to75.reportedTau93localUNCMean>q.northernHeldOutLatBand65to75.tau93localMean);
 const winter=x.maps.find(m=>m.sol===546);assert.equal(winter.northernHeldOutLatBand65to75.usableMeanTauVisLocal,null);
});
