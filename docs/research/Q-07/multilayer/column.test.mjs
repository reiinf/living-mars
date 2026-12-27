// Run from anywhere: node --test path/to/column.test.mjs. No packages/network.
import test from 'node:test';
import assert from 'node:assert/strict';
import {K,grid,initial,step,mass,energy,check,workspace,clone,snapshot,ledger,directionForcing,surfaceK} from './column.mjs';
import {ids,reference,forced,run} from './replay.mjs';
const waterSite={C:950000,water:24,salt:.24,dryMoles:45};
const near=(x,y,tol=1e-10)=>assert(Math.abs(x-y)<=tol,`${x} ≠ ${y} ± ${tol}`);
const sum=a=>a.reduce((x,y)=>x+y,0);
const b0=(net,P=10000,bottomW=0)=>({airK:230,pressurePa:P,h:0,sw:0,lw:0,testNet:net,bottomW});
test('V6 boundary conditions: existing mass, salt, C, genesis and nonidentical local depths',()=>{
 assert.deepEqual(ids,['valles','hellas','olympus']);
 for(const [id,m,s,C] of [['valles',8,.12,600000],['hellas',24,.24,950000],['olympus',2,.025,400000]]){
  const rr=reference(id,3),g=grid(rr.site),state=initial(g,rr.frames[0].T),p=snapshot(g,state);
  near(g.D,C*Math.sqrt(g.p.alpha)/g.p.gamma);near(sum(g.dx),g.D);near(sum(g.C),C,2e-8);
  near(p.waterKgM2,m);near(p.saltKgM2,s);near(p.iceKgM2,m);assert.equal(p.vaporKgM2+p.liquidKgM2,0);
  assert.equal(p.openLiquidKgM2,null);near(sum(p.layers.map(t=>t.storedJm2))+p.headVaporKgM2*K.LS,p.storedJm2,1e-7);
  assert(Math.max(...g.ice.map((x,i)=>x/g.maxCond[i]))<1);
 }
});
test('Burial and resolution alter locations, never inventory; impossible pore fill/depth rejected',()=>{
 const g=grid(waterSite,{burialM:.10,refine:3});
 near(sum(g.ice),24);near(sum(g.salt),.24);
 assert(g.ice.every((m,i)=>g.mid[i]+.5*g.dx[i]>.10||m===0));
 assert.throws(()=>grid(waterSite,{burialM:5}));assert.throws(()=>grid({...waterSite,water:10000}));
});
test('Cutting off the impact is a forcing control, not a second water source',()=>{
 const a=reference('hellas',75,false),c=reference('hellas',75,true);
 assert.deepEqual(a.site,c.site);near(a.frames[0].T,c.frames[0].T);near(a.frames[0].water,c.frames[0].water);
 assert(a.frames[75].pressurePa>2*c.frames[75].pressurePa);assert(a.frames[75].airK>c.frames[75].airK);
 const g=grid(a.site);const ff=Array.from({length:48},(_,i)=>forced(a,g,i*K.sol/48));
 assert(ff.some(x=>x.sw>100));assert(ff.some(x=>x.sw===0));assert(ff.every(x=>x.sw>=0&&x.lw>0&&x.pressurePa>0));
});
test('Day/night radiation: absorbed W not a prescribed skin-temperature proxy, LW separate, no heater',()=>{
 const g=grid(waterSite),s=initial(g,225);
 const x=directionForcing(g,{toa:0,airK:215,pressurePa:920,swDown:0,lwDown:37,h:0}),day={...x,sw:380};
 assert(surfaceK(g,s,day)>surfaceK(g,s,x));const prev=energy(s),b=step(g,s,x,60);
 near(b.swAbsJ,0);near(b.lwAbsDownJ,60*.95*37);assert(b.lwUpJ>0);near(b.bottomJ,0);near(b.imposedTestJ,0);
 near(energy(s)-prev,b.swAbsJ+b.lwAbsDownJ-b.lwUpJ+b.sensibleJ+b.bottomJ,1e-6);
});
test('Zero water stays zero; conduct top pulse through same face calculations; bottom sign is inward',()=>{
 const g=grid({...waterSite,water:0,salt:0}),s=initial(g,225),H=energy(s),w=workspace(g);const b=ledger(g,true);
 for(let i=0;i<100;i++)step(g,s,b0(8,600,2.25),60,b,w);
 near(mass(s),0);near(energy(s)-H,6000*(8+2.25),1e-5);near(b.bottomJ,13500);near(b.imposedTestJ,48000);
 assert(s.T[0]>s.T[1]);assert(s.T.at(-1)>s.T.at(-2));assert.equal(b.meltKg+b.freezeKg+b.sublimateKg+b.condenseKg,0);
});
test('Warm/cool closed brine can cycle in a finite layer without importing H2O or salt',()=>{
 const g=grid(waterSite,{permeability:0}),s=initial(g,252),w=workspace(g),b=ledger(g,true),H=energy(s);
 for(let i=0;i<180;i++)step(g,s,b0(90),120,b,w);
 const peak=sum(s.l);assert(peak>.01&&peak<24);
 for(let i=0;i<180;i++)step(g,s,b0(-90),120,b,w);
 assert(sum(s.l)<peak);assert(b.meltKg>0&&b.freezeKg>0);near(sum(s.v),0);
 near(mass(s),24);near(sum(g.salt),.24);near(energy(s)-H,0,1e-5);near(b.meltKg-b.freezeKg,sum(s.l),1e-12);check(s,g);
});
test('Positive transfers exchange with ONE exterior finite head; independent whole + per-layer ledgers',()=>{
 const g=grid(waterSite),s=initial(g,248),prev=clone(s),b=ledger(g,true),w=workspace(g);
 for(let i=0;i<100;i++)step(g,s,b0(18),90,b,w);
 assert(s.v.length===g.n+1&&s.v[g.n]>0);near(mass(s),24,1e-10);
 near(s.v[g.n]-prev.v[g.n],b.headFromPoresKg-b.headToPoresKg,1e-11);assert(b.maxPoreVaporDryRatio>0);
 near((sum(s.v)-sum(prev.v)),b.sublimateKg+b.evaporateKg-b.condenseKg-b.depositIceKg,1e-11);
 assert(b.condToVaporKg.some(x=>x>0));
 for(let i=0;i<g.n;i++){
  const netv=(i?b.vaporFaceKg[i-1]:-b.vaporFaceKg[g.n-1])-(i+1<g.n?b.vaporFaceKg[i]:0);
  const etop=i?b.heatFaceJ[i-1]:b.surfaceNetJ,ebot=i+1<g.n?b.heatFaceJ[i]:-b.bottomJ;
  near((s.m[i]+s.v[i])-(prev.m[i]+prev.v[i]),netv,1e-11);
  near((s.E[i]-prev.E[i])+K.LS*(s.v[i]-prev.v[i]),etop-ebot+K.LS*netv,1e-5);
 }
 near(energy(s)-energy(prev),b.surfaceNetJ+b.bottomJ,1e-5);check(s,g);
});
test('Short replay leaves both inputs untouched, deterministic, no canonical state mutation',()=>{
 const r=reference('hellas',3),opening=JSON.stringify(r.frames),cfg={ref:r,dt:450,end:3,observeAge:.5};
 const a=run(cfg),b=run(cfg);
 assert.deepEqual(a,b);assert.equal(JSON.stringify(r.frames),opening);
 assert.equal(a.selected.modelAge,.5);near(a.selected.waterKgM2,24);assert.equal(a.selected.layers.length,a.layerCount);
 assert(a.audit.maxWaterResidualKg<1e-10);assert(a.audit.maxCumulativeEnthalpyResidualJ<1e-5);
});
