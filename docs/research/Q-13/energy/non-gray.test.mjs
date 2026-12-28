import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';
import {SIGMA,planckBands,prepareLW,prepareFrozenLW,spectralLW,dustAbsRatio,iceAbsRatio,spectralBands} from './non-gray.mjs';
const sum=a=>a.reduce((s,v)=>s+v,0),near=(a,b,tol=1e-8)=>assert.ok(Number.isFinite(a)&&Math.abs(a-b)<=tol,a+' != '+b);
const read=name=>JSON.parse(fs.readFileSync(new URL(name,import.meta.url)));
test('Planck bands partition total blackbody power without a missing tail',()=>{
 for(const T of [0,100,150,210,270,300,499.3]){const v=planckBands(T);assert.equal(v.length,spectralBands.length);assert(v.every(x=>x>=0));near(sum(v),SIGMA*T**4,1e-9);}
});
test('band aerosol absorption is primary optical ratio, old gray depth cannot be secretly added',()=>{
 near(dustAbsRatio(1050),.249064);near(dustAbsRatio(667),.125125);near(dustAbsRatio(300),.108708);
 near(iceAbsRatio(1050),.2710032);near(iceAbsRatio(650),.3273776);near(iceAbsRatio(300),.0837744);
 const a=spectralLW(250,[210,170],6.0738,{pressureMbar:6.36,dust:{vis:.3,ir:0}}),b=spectralLW(250,[210,170],6.0738,{pressureMbar:6.36,dust:{vis:.3,ir:10}});assert.deepEqual(a,b);
});
test('multispectral Kirchhoff LW exact energy conservation, no absorption in vacuum, no phantom thermal source',()=>{
 for(const p of [0,6.36,50,100,198])for(const n of [1,2,4]){const pc=.9*p,T=Array.from({length:n},(_,i)=>210-35*i/n);const a=spectralLW(250,T,pc,{pressureMbar:p,dust:{vis:.5},cloud:{vis:.1}});
 near(a.netLWsurface+sum(a.netLWlayers),-a.olr,2e-9);near(a.olr,sum(a.bands.map(b=>b.olr)));near(a.residual,0,2e-9);}
 const vacuum=spectralLW(240,[180,150],0,{pressureMbar:0,epsSurface:1});near(vacuum.olr,SIGMA*240**4);assert(vacuum.netLWlayers.every(x=>x===0));
 const cold=spectralLW(0,[0,0],6.07,{pressureMbar:6.36});near(cold.olr,0);assert(cold.netLWlayers.every(x=>x===0));
});
test('analytic non-gray Jacobian includes temperature-dependent gas opacity and Planck derivative',()=>{
 const opts={pressureMbar:6.36,weights:[.5,.5],dust:{vis:.4},cloud:{vis:.1}},solver=prepareLW(6.07,opts),t=[248.4,206.3,172.6],a=solver.evaluateWithJacobian(t[0],t.slice(1)),h=.001;
 const net=t=>{const x=solver.evaluate(t[0],t.slice(1));return [x.netLWsurface,...x.netLWlayers];};
 for(let j=0;j<t.length;j++){let lo=t.slice(),hi=t.slice();lo[j]-=h;hi[j]+=h;let f=net(lo),g=net(hi);for(let i=0;i<t.length;i++)near((g[i]-f[i])/(2*h),a.jacobian[i][j],2e-6);}
});
test('opening fixed opacity matrix exact at opening profile; nearby step errors reported, not concealed',()=>{
 const opts={pressureMbar:6.36,weights:[.5,.5],dust:{vis:.5}},open=[211.4,173.3],a=prepareLW(6.07,opts),b=prepareFrozenLW(6.07,{...opts,opacityTemperatures:open});
 near(a.evaluate(249.8,open).olr,b.evaluate(249.8,open).olr,1e-9);
 const t=[250.0,212.4,172.3],x=a.evaluate(t[0],t.slice(1)),y=b.evaluateWithJacobian(t[0],t.slice(1));near(y.residual,0,1e-9);assert(y.domain.opticalLag);assert(Math.abs(x.olr-y.olr)>1e-5&&Math.abs(x.olr-y.olr)<.4);
 const h=.001,lo=b.evaluate(t[0], [t[1]-h,t[2]]),hi=b.evaluate(t[0],[t[1]+h,t[2]]);near((hi.netLWsurface-lo.netLWsurface)/(2*h),y.jacobian[0][1],1e-6);
});
test('independent held-out Voigt sampling and pressure scope: no automatic high-pressure extension',()=>{
 const o=read('./opacity.json');assert.equal(o.meta.lineCount,110171);assert.equal(o.meta.sha256,'84f99a274b7c4fb8f5153b1a86fee15495e34c29a975fd9c5229de90152cebf8');assert(o.holdout.every(x=>x.kMaxAbs<.08&&x.gridMaxAbs<.003));
 const a=spectralLW(250,[210,110],6.07,{pressureMbar:6.36});assert(a.domain.temperatureClamped);assert(!a.domain.pClamped);
 assert(spectralLW(250,[210,180],500,{pressureMbar:600}).domain.pClamped);
});
test('preselected heldout PDS orbit and wavelength limitations; comparative diagnostic is not climate validation',()=>{
 const r=read('./results.json'),o=read('./tes-observations.json'),p=read('./pds-labels.json');
 assert.deepEqual(o.records.map(x=>[x.orbit,x.eligible,x.selected.length]),[[21,193,12],[34,649,12]]);assert.equal(p.records[0].START_TIME,'1997-10-16T00:33:40');assert.equal(p.offsets.CAL_RADIANCE[0],152);
 assert.equal(r.spectrum[1].orbit,34);assert(r.spectrum[1].spectralGate);assert(r.spectrum[1].fixedProfileHoldRMSE<.25*r.spectrum[1].fixedGrayHoldRMSE);
 assert(r.fixed.rows.every(x=>Math.abs(x.closure)<1e-8&&Math.abs(x.frozenOLRDiff)<1e-8));
});
