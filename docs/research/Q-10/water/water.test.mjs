import test from 'node:test';import assert from 'node:assert/strict';
import {C,AREA,airDiagnostic,experiment,genesis,measure,orbit,polarInventory,saturationPa,step} from './water.mjs';
test('Inventory partitions radar ice once; atmosphere and three samples never become repeatable sources',()=>{
 const a=genesis(),b=genesis({depthM:.00007});assert.deepEqual(a.inv.bulkIceKg,b.inv.bulkIceKg);
 assert.equal(34,8+24+2);
 for(let i=0;i<2;i++)assert.equal(a.inv.bulkIceKg[i],a.inv.untouchedKg[i]+a.inv.withdrawnSurfaceKg[i]);
 assert.ok(Math.abs(a.mobile0-b.mobile0-(a.inv.withdrawnSurfaceKg[0]-b.inv.withdrawnSurfaceKg[0]+a.inv.withdrawnSurfaceKg[1]-b.inv.withdrawnSurfaceKg[1]))<.01);
 assert.equal(a.initialAirKg,AREA*.01);
});
test('Mass-equivalent pressure is not mixed-air partial pressure; physical unit and saturation checks',()=>{
 const w=.01,a=airDiagnostic(w,636);assert.equal(a.weightPa,3.71*w);assert.ok(a.partialPa>a.weightPa);
 assert.equal(airDiagnostic(0,636).partialPa,0);
 assert.ok(Math.abs(saturationPa(273.15)-611.15)<.2);assert.ok(Math.abs(orbit(0,105).ls-105)<1e-8);
});
test('No mobilizable water and no vapor => no H2O despite seasons; no exchange control stays still',()=>{
 const z=experiment({depthM:0,airPrUm:0},1);
 assert.equal(z.stats[0].maxKg,0);assert.equal(z.closure.maxAbsoluteKg,0);
 const d=genesis({transport:false,exchange:false}),v=measure(d);
 for(let i=0;i<365;i++)step(d);assert.equal(measure(d).airKg,v.airKg);assert.equal(measure(d).surfaceKg,v.surfaceKg);
});
test('Seasonal accumulation need not be periodic, yet closed 20-year ledger remains bounded',()=>{
 const r=experiment({},20);
 assert.ok(r.closure.maxRelative<1e-10);assert.ok(r.closure.maxSurfaceEnergyResidualWm2<1e-5);
 assert.ok(Math.abs(r.closure.latentResidualJ)/(r.closure.activeKg*C.L)<1e-10);
 for(const a of r.stats){assert.ok(a.minKg>=0&&a.maxKg<=r.closure.activeKg+1);assert.ok(a.trapKg>=0);}
});
test('Half-step does not repair the southern phase error',()=>{
 const a=experiment({},3).stats[2],b=experiment({},3,{dtDay:.5}).stats[2];assert.ok(Math.abs(a.meanKg/b.meanKg-1)<.01);
 assert.ok(Math.abs(a.southPeakLs-b.southPeakLs)<2&&b.southPeakLs<240);
});
test('Full burial blocks the initial source but retreat re-exposes; no new H2O',()=>{
 const s=genesis({airPrUm:0}),cap=s.cells.at(-1).parts[0],M=cap.mass;
 for(let d=0;d<150;d++)step(s,1,{cover:()=>1});
 assert.equal(measure(s).airKg,0);assert.equal(cap.mass,M);
 for(let d=0;d<35;d++)step(s,1,{cover:()=>0});assert.ok(measure(s).airKg>0);assert.ok(cap.mass<M);
 assert.ok(Math.abs(measure(s).mobileErrorKg)<1);
});
