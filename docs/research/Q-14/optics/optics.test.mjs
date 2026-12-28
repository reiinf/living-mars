import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';
import {geometry,hgPhase,sidePhase,trace,evaluate,forward} from './optics.mjs';
const near=(x,y,t)=>assert.ok(Number.isFinite(x)&&Math.abs(x-y)<=t,x+' != '+y),read=f=>JSON.parse(fs.readFileSync(new URL(f,import.meta.url)));
test('phase geometry uses outward sun/view angles and signed emission',()=>{
 const a=geometry({incidence:47,emission:0,relativeAzimuth:120});near(a.phase,47,1e-10);
 const b=geometry({incidence:47,emission:52,relativeAzimuth:120});assert(b.phase>80);
 const c=geometry({incidence:47,emission:-52,relativeAzimuth:120});assert(c.phase<50);
 assert(geometry({incidence:47,emission:89.5,relativeAzimuth:90}).mu>0);
});
test('vacuum: directional I/F=μ0 A for Lambert, same true A with reciprocal angular perturbation',()=>{
 const incidence=50,views=[0,50,-50].map(emission=>({emission,relativeAzimuth:90})),tau=0,A=.18,omega=.93;
 const x=forward({tau,incidence,views,A,omega,photons:5000,seed:42});near(x.reflect,A,1e-12);near(x.surfaceAbsorbed,1-A,1e-12);
 near(x.airAbsorbed,0,1e-12);x.if.forEach(y=>near(y,Math.cos(incidence*Math.PI/180)*A,1e-12));
 const y=forward({tau,incidence,views,A,omega,shape:[.6,.25],photons:5000,seed:42});near(y.reflect,A,1e-12);near(y.surfaceAbsorbed,1-A,1e-12);assert.notEqual(x.if[0],y.if[0]);
});
test('pure absorbing atmosphere ray test, no scattering source from dust at SSA=0',()=>{
 const tau=.5,incidence=44,views=[{emission:0,relativeAzimuth:95},{emission:52,relativeAzimuth:95}],A=.16,omega=0,x=forward({tau,incidence,views,A,omega,photons:200000,seed:29});
 const mu0=Math.cos(incidence*Math.PI/180);
 views.forEach((v,i)=>{const mu=Math.cos(v.emission*Math.PI/180),z=mu0*A*Math.exp(-tau*(1/mu0+1/mu));near(x.if[i],z,.0005);});
 near(x.residual,0,1e-10);assert(x.airAbsorbed>0);
});
test('physical phase PDFs normalized with positive forward lobe, alternative tails at same side angles',()=>{
 for(const ph of [hgPhase(.65),sidePhase({width:12}),sidePhase({width:24}),sidePhase({width:40}),sidePhase({width:24,upper:true}),sidePhase({width:24,ice:true})]){
 const N=4096,mean=Array.from({length:N},(_,i)=>ph.p(-1+(i+.5)*2/N)).reduce((a,b)=>a+b/N,0);near(mean,1,.0002);assert(ph.sample(.05)<ph.sample(.95));}
 const a=sidePhase({width:12}),b=sidePhase({width:40});near(a.p(0),b.p(0),1e-12);assert(Math.abs(a.p(.999)-b.p(.999))>1);
});
test('conservative event tallies across A and single scattering albedo, no hidden photon loss',()=>{
 const c=trace({tau:.7,incidence:47,views:[],phase:hgPhase(),photons:30000,seed:5});
 for(const A of [0,.16,.3,1])for(const w of [0,.9,.93,1]){
 const r=evaluate(c,A,w);near(r.residual,0,1e-10);assert(r.reflect>=0&&r.surfaceAbsorbed>=0&&r.airAbsorbed>=0);assert(r.truncated<.001);
 }
 assert.throws(()=>evaluate(c,1.1,.93));
});
test('angular integral matches actual escaping hemisphere, not a directional reflectance proxy',()=>{
 const r=read('./results.json'),h=r.hemisphere;assert(h.minimumMu<.01);near(h.angularIntegral,h.escape,.003);near(h.energyResidual,0,1e-10);
 const s=r.sphere.find(x=>x.phase==='HG65'&&x.tau===.5),rr=r.numerical[0];
 for(let i=0;i<2;i++){near(s.out[i].deltaReflectedWm2,rr.out[i].deltaReflectedWm2,.18);near(s.out[i].deltaAirWm2,rr.out[i].deltaAirWm2,.08);}
});
test('independent held-out angle data preserve geometry and near-nadir nonidentifiability',()=>{
 const r=read('./results.json'),o=read('./epf.json');assert.deepEqual(o.scenes.map(x=>x.id),['OCK4088','OCK4242']);assert(o.scenes[0].relativeAzimuth>115&&o.scenes[0].relativeAzimuth<125);
 assert(r.development.best.outerRMSE<.012);assert(r.holdout.best.outerRMSE<.012);assert(r.holdout.by.HG65.outerRMSE<.012);
 const b=r.development.nearNadirEquivalent.reflect,c=r.development.atSameA.reflect;assert(b[1]-b[0]>.09);assert(c[1]-c[0]>.03);
 assert(r.sphere.every(a=>a.out.every(x=>x.deltaAirWm2>0&&Math.abs(x.deltaReflectedWm2)<1.2)));
});

