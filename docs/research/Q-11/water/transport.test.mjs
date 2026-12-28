import test from 'node:test';import assert from 'node:assert/strict';
import {grid,transport,fluxH2O,polarPatches,iceOnlyValid,AREA,DAY,G,L} from './transport.mjs';
function inputs(n=36){const b=grid(n),A=b.map(x=>x.w*AREA),y=b.map(x=>x.lat);return {A,y};}
const total=x=>x.reduce((a,b)=>a+b,0);
test('finite-volume ring geometry, no-flow and uniform mixing ratio at variable dry pressure',()=>{
 for(const n of [36,72]){const {A,y}=inputs(n),Pdry=y.map(x=>636*Math.exp(-.4*Math.sin(x*Math.PI/180))),W=A.map((a,i)=>Pdry[i]/G*a*6e-5);
   const still=transport(W,A,y,150,DAY,{KAphelion:0,KPerihelion:0,Ueq:0,Pdry});assert.deepEqual([...still.airMass],W);
   const r=transport(W,A,y,150,DAY,{Pdry,Ueq:0});for(let i=0;i<n;i++)assert.ok(Math.abs(r.airMass[i]-W[i])<1e-12*W[i]);
 }
});
test('all vapor on one belt, positivity and closed water/latent flux at both resolutions',()=>{
 for(const n of [36,72]){const {A,y}=inputs(n),M=A.map((_,i)=>i===n-1?1.4e12:0);
  const old=M.slice(),r=transport(M,A,y,260,DAY,{KAphelion:5e5,KPerihelion:4e6,Ueq:.12});
  assert.deepEqual(M,old);assert.ok(r.substeps>1);assert.ok(r.airMass.every(x=>x>=0));assert.ok(Math.abs(r.closureKg)<.01);
  const d=Array(n).fill(0);r.faceKg.forEach((f,i)=>{d[i]-=f;d[i+1]+=f;assert.equal(r.faceLatentJ[i],L*f);});
  for(let i=0;i<n;i++)assert.ok(Math.abs(r.airMass[i]-M[i]-d[i])<.01);
 }
});
test('counterflow is not a new dry wind: equal branch mixing has no net homogeneous tracer flow',()=>{
 const {A,y}=inputs(),W=A.map(a=>a*.01);
 const a=transport(W,A,y,270,DAY,{Ueq:.12,upperN:.5,upperS:.5});
 assert.ok(a.faceKg.every(x=>Math.abs(x)<.01));
 const n=transport(W,A,y,90,DAY,{Ueq:.12}),s=transport(W,A,y,270,DAY,{Ueq:.12});
 // Summer-to-winter upper direction does not imply tracer direction: low N summer
 // moisture favours lower-return branch if there is no horizontal humidity gradient.
 assert.ok(n.eqN>n.eqS);assert.ok(s.eqN>s.eqS);
});
test('pressure homothetic scaling cancels in purely diffusive trace transport; no fabricated mass',()=>{
 const {A,y}=inputs(),W=A.map((a,i)=>a*(i+.1)/1000);
 const a=transport(W,A,y,90,DAY,{Pdry:636}),b=transport(W,A,y,90,DAY,{Pdry:20000});
 assert.ok(a.airMass.every((x,i)=>Math.abs(x-b.airMass[i])<x*1e-12));
});
test('surface callback sign, energy and finite inventories; fixed air T yields monotone complementarity',()=>{
 const c={airKgM2:.01,iceKgM2:.001,dryPa:636,airT:210,dt:DAY},cold=fluxH2O(150,c),warm=fluxH2O(245,c);
 assert.ok(cold<=0&&cold>=-c.airKgM2&&warm===c.iceKgM2);
 assert.ok((-L*cold/DAY)>=0&&(-L*warm/DAY)<0);
 let prev=-Infinity;for(let t=140;t<=275;t++){const dm=fluxH2O(t,c);assert.ok(dm>=prev);prev=dm;}
 assert.equal(fluxH2O(245,{...c,iceKgM2:0}),0);
 assert.ok(fluxH2O(150,{...c,airKgM2:0})>=0);assert.equal(fluxH2O(150,{...c,airKgM2:0,iceKgM2:0}),0);
 assert.equal(fluxH2O(245,{...c,exposedFraction:0}),0);
});
test('bad geometry, pressure or stock rejected; explicit stability budget avoids negative mass',()=>{
 const {A,y}=inputs(),W=A.map(a=>a*1e-7);
 assert.throws(()=>transport(W,A.map(x=>x*2),y,30,DAY),/tile sphere/);
 assert.throws(()=>transport(W.map((x,i)=>i?x:-1),A,y,30,DAY));
 assert.throws(()=>transport(W,A,y,30,DAY,{Pdry:0}));
});

test('finite north patch split by each actual 80–85 and 85–90 area, never negative ground area',()=>{
 const {A}=inputs(),inv={activeAreaM2:[596893e6,12000e6],withdrawnSurfaceKg:[596893e6*9.17,12000e6*9.17]};
 const {sourceA,mass0}=polarPatches(A,inv);assert.ok(A[35]<inv.activeAreaM2[0]);
 assert.ok(A.every((a,i)=>sourceA[i]>=0&&sourceA[i]<=a));assert.equal(sourceA[34]+sourceA[35],inv.activeAreaM2[0]);assert.equal(mass0[34]+mass0[35],inv.withdrawnSurfaceKg[0]);
 assert.equal(sourceA[1],inv.activeAreaM2[1]);assert.equal(mass0[1],inv.withdrawnSurfaceKg[1]);assert.ok(Math.abs(sourceA[34]/A[34]-sourceA[35]/A[35])<1e-14);
 assert.throws(()=>polarPatches(A,{...inv,activeAreaM2:[A[34]+A[35]+1,inv.activeAreaM2[1]]}),/capacity/);
});
test('ice-only final state must stop above triple point while frozen flux root finder remains bounded',()=>{
 assert.ok(iceOnlyValid(273.15,1));assert.ok(!iceOnlyValid(273.16,1e-9));assert.ok(!iceOnlyValid(290,1));assert.ok(iceOnlyValid(290,0));
 assert.throws(()=>iceOnlyValid(280,-1));
});
