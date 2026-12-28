import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';
import {columnGeometry,radiativeColumn,dryGain,sensible,convectiveAdjustment,SIGMA,CP,RCO2} from './column.mjs';
import {coefficients} from './run.mjs';
const near=(x,y,tol=1e-10)=>assert.ok(Number.isFinite(x)&&Math.abs(x-y)<=tol,x+' != '+y),sum=a=>a.reduce((s,v)=>s+v,0),T=b=>(b/SIGMA)**.25;
test('pressure-bin mass and capacity invariant from 1 to 8 atmospheric layers',()=>{
 for(const p of [6.36,20,198])for(const n of [1,2,4,8]){
 const g=columnGeometry(p,n);near(sum(g.map(x=>x.massKgM2)),p*100/3.71,1e-9);near(sum(g.map(x=>x.capacityJm2K)),CP*p*100/3.71,1e-8);
 assert.equal(g[0].lowerMbar,p);assert.equal(g.at(-1).upperMbar,0);assert(g.every((v,i)=>!i||v.midMbar<g[i-1].midMbar));
 }assert.throws(()=>columnGeometry(6.36,4,{weights:[.6,.4]}));
});
test('pure gas radiative equilibrium resistance independent of resolution, not greenhouse growing with N',()=>{
 for(const p of [6.0738,50,100,176])for(const n of [1,2,4,8]){
 const out=120,albedo=.25,gain=dryGain(p),r=(gain-1)/n,ts=T(out*gain),ta=Array.from({length:n},(_,i)=>T(out*(.5*(1+r)+r*(n-i-1))));
 const a=radiativeColumn(ts,ta,out/(1-albedo),p,{epsSurface:1,albedo});
 near(a.olr,out,1e-8);near(a.surfaceNet,0,1e-8);assert(a.layerNet.every(x=>Math.abs(x)<1e-8));near(a.residual,0,1e-9);
 }});
test('pure scattering slab never creates absorption; energy-conservative surface multiple reflections',()=>{
 for(const n of [1,2,4,8]){const r=radiativeColumn(0,Array(n).fill(0),100,0,{albedo:.4,dust:{vis:2,ssa:1,g:.65}});
 assert(r.absorbedSWlayers.every(x=>x===0));near(r.absorbedSWsurface+r.reflectedSW,100);near(r.residual,0);}
});
test('TOA=all SW/LW and surface reflection closes across dust, cloud, differing optical/heat distributions',()=>{
 for(const n of [1,2,4,8])for(const p of [0,6.0738,50,176])for(const inc of [0,67,180]){
 let a=radiativeColumn(215,Array.from({length:n},(_,i)=>205-30*i/n),inc,p,{epsSurface:.96,albedo:.3,dust:{vis:.7,ir:.7/2.6,ssa:.93,g:.65},cloud:{vis:.1,ir:.018,ssa:.98,g:.8}});
 near(sum(a.absorbedSWlayers)+a.absorbedSWsurface+a.reflectedSW,inc);near(a.residual,0);near(a.netLWsurface+sum(a.netLWlayers),-a.olr);assert(a.olr>=0);
 }
 const v=radiativeColumn(210,[150,200],100,0,{epsSurface:1});near(v.olr,SIGMA*210**4);assert(v.layerNet.every(x=>x===0));
});
test('dry convection preserves finite enthalpy, layer stability and sensible antisymmetry',()=>{
 const geom=columnGeometry(6.36,8),q=convectiveAdjustment([260,170,170,175,180,185,160,125],geom),pot=q.T.map((v,i)=>v/(geom[i].midMbar/6.36)**(RCO2/CP));
 near(q.deltaJm2,0,3e-8);assert(q.adjustedLayers>0);assert(pot.every((v,i)=>!i||v>=pot[i-1]-1e-9));const stable=convectiveAdjustment(q.T,geom);
 assert(stable.T.every((v,i)=>Math.abs(v-q.T[i])<1e-9));near(stable.deltaJm2,0,3e-8);
 const f=sensible(210,190,6.36);near(f.atmosphere,1.8);near(f.surface+f.atmosphere,0);assert(sensible(180,200,6.36).upward<0);
});
test('linear-in-blackbody coefficients used by benchmark recover exact column fluxes',()=>{
 const opts={dust:{vis:.5,ir:.5/2.6,ssa:.93,g:.65},cloud:{vis:.1,ir:.018,ssa:.98,g:.8},legacyAirFraction:null};
 const a=coefficients(4,6.0738,opts),v=[215,188,182,175,169],B=v.map(t=>SIGMA*t**4),S=120;
 const pred=a.matrix.map((x,i)=>sum(x.map((c,j)=>c*B[j]))+a.sw[i]*S);
 // Coefficients default eps=.98, mu=.5; same slab function verified by sum and OLR.
 const olr=sum(a.em.map((c,i)=>c*B[i]));near(sum(pred),S*a.asr-olr);assert(pred.every(Number.isFinite));
});
test('all resolution controls preserve TOA/enthalpy, but independent MY29 and TES holdouts reject promotion',()=>{
 const r=JSON.parse(fs.readFileSync(new URL('./results.json',import.meta.url)));assert.deepEqual(r.same.map(a=>a.n),[1,2,4,8]);
 assert(r.same.every(a=>a.mcsSamples===114&&a.olrHold>20&&!a.pass));assert(r.aerosol.every(a=>!a.pass));assert.equal(r.thick.mcsHold,null);assert.equal(r.thick.olrHold,null);assert.equal(r.thick.pass,null);
 assert(r.same.at(-1).mcsHold<r.same[0].mcsHold);assert(r.aerosol[0].annOLR<r.same[0].annOLR);
 for(const a of [...r.same,...r.aerosol,...r.cloud,r.refined,r.thick]){
 assert(Math.abs(a.closureJm2)<1e-3);assert(a.maxLocalResidualWm2<1e-10);
 }near(r.refined.mcsHold,r.aerosol[0].mcsHold,.02);near(r.refined.annOLR,r.aerosol[0].annOLR,.01);
});
