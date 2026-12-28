import test from 'node:test';import assert from 'node:assert/strict';
import {MCS,H2O,tauMass,massTau,planckFrac,SIG,layerRT,fluxColumn,h2oCompare,h2oAbsTauFromVisible,mcsNadir} from './optics.mjs';
test('Finite condensate determines every band tau; zero ice transparent; no negative stock',()=>{
 for(const t of [0,.19,1]){const m=massTau('h2o',4e-6,t,2.5);assert.ok(Math.abs(tauMass('h2o',4e-6,m,2.5)-t)<1e-12);}
 assert.throws(()=>tauMass('h2o',4e-6,-1,2.5));assert.equal(h2oAbsTauFromVisible(1,2),0);
 assert.ok(Math.abs(h2oAbsTauFromVisible(1,15)-1.691*(1-.516)/2.5)<1e-14);
});
test('Planck fractions include tails and preserve total emitted flux',()=>{
 for(const T of [110,140,180,245,273,350]){const f=[0,5,11.6,20,100,Infinity].slice(0,-1).reduce((s,a,i)=>s+planckFrac(T,a,[5,11.6,20,100,Infinity][i]),0);assert.ok(Math.abs(f-1)<1e-7);}
});
test('Layer two-stream matches absorption analytic, pure scattering no absorption, split invariant',()=>{
 const a=layerRT({tau:1,w:0,g:0,mu:.5});assert.ok(Math.abs(a.t-Math.exp(-2))<1e-12&&a.r===0);
 const b=layerRT({tau:1,w:1,g:.8});assert.ok(Math.abs(b.a)<1e-12);
 const z={tau:.7,w:.85,g:.6,b:30};const x={Dtop:15,surfaceReflect:.3,surfaceEmit:30};
 const a1=fluxColumn({...x,layers:[z]}),a2=fluxColumn({...x,layers:Array.from({length:7},()=>({...z,tau:.1}))});
 assert.ok(Math.abs(a1.net-a2.net)<1e-10&&Math.abs(a1.ground-a2.ground)<1e-10);
});
test('Thermal equilibrium no fictitious heating and arbitrary layer closure',()=>{
 const B=SIG*180**4;const a=fluxColumn({Dtop:B,surfaceReflect:.15,surfaceEmit:.85*B,layers:[{tau:.5,w:.95,g:.8,b:B},{tau:.1,w:.1,g:.3,b:B}]});
 assert.ok(Math.abs(a.net)<1e-9&&Math.abs(a.ground)<1e-9&&a.heat.every(v=>Math.abs(v)<1e-9));
 for(const mode of ['spectral','gray','spectralAbsOnly','grayAbsOnly']){
 const b=h2oCompare({Ts:240,Tlayers:[190,165],cloudKgByLayer:[.001,.0005],SW:400,downLW:20,mode});assert.ok(Math.abs(b.cloud.closure)<1e-8);
 assert.ok(Math.abs(b.delta.net-b.delta.ground-b.delta.heat.reduce((a,b)=>a+b,0))<1e-8);}
});
test('Cloud-free control gives zero difference; moving same mass is not creating extra opacity',()=>{
 const z=h2oCompare({Ts:180,Tlayers:[190,165],cloudKgByLayer:[0,0],downLW:20});assert.equal(z.delta.ground,0);assert.equal(z.delta.net,0);
 const m=.001,a=h2oCompare({Ts:180,Tlayers:[190,165],cloudKgByLayer:[m,0],downLW:20}),
 b=h2oCompare({Ts:180,Tlayers:[190,165],cloudKgByLayer:[0,m],downLW:20});
 assert.equal(a.cloud.allCloudKg,b.cloud.allCloudKg);assert.notEqual(a.delta.downIR,b.delta.downIR);
 assert.throws(()=>h2oCompare({Ts:180,Tlayers:[190,165],cloudKgByLayer:[.001,.001],inventoryKg:.001,downLW:20}),/exceeds/);
 const c=h2oCompare({Ts:180,Tlayers:[190,165],cloudKgByLayer:[m,0],inventoryKg:.01,downLW:20});assert.ok(Math.abs(c.cloud.uncondensedKg-.009)<1e-14);
});
test('Narrow sensor proxy is bounded and converges, not broadband CO2 absorption',()=>{
 for(const channel of ['A4','A5']){const a=mcsNadir({channel,massKgM2:0,Ts:144,Tc:138});assert.ok(Math.abs(a.TbFirst-144)<1e-10);
 const m=massTau('co2',46e-6,.19,2.55),b=mcsNadir({channel,massKgM2:m,Ts:144,Tc:138,steps:96}),c=mcsNadir({channel,massKgM2:m,Ts:144,Tc:138,steps:192});
 assert.ok(b.TbFirst>=b.TbDirect&&b.TbFirst<=b.TbMax+1e-9);assert.ok(Math.abs(b.TbFirst-c.TbFirst)<.02);}
 assert.ok(MCS.A5.Q*(1-MCS.A5.w)<.002);assert.ok(H2O.LW[0].Q*(1-H2O.LW[0].w)>.6);
});
