import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync as read} from 'node:fs';
import {runCellPair as run,G} from './transport.mjs';
import {getFrame,analyze,compact,alternativeFrame,settings} from './run.mjs';
const a=getFrame(65),near=(x,y,t=1e-10)=>assert.ok(Math.abs(x-y)<=t,`${x} != ${y} ±${t}`);
test('canonical simultaneous stocks, correct clock, area is not water mass',()=>{
 near(a.ice,21.715126330280558);near(a.liquid,2.2664556565209213);near(a.vapor,.018418013198522574);
 near(a.poreRetainedKg,2.2);near(a.exposedKg,.06645565652092111);near(a.coverage,a.exposedKg/18);
 near(a.ice+a.liquid+a.vapor,24);near(a.saltTotal,.24);near(a.saltDissolved,.24);
 assert.equal(a.utc,'2026-12-27T21:18:24.945Z');
 const requested=getFrame('2026-12-27T21:04:14.000Z');assert.ok(requested.age<65);
 near(requested.exposedKg,.023945318123,2e-11);assert.ok(getFrame(68).coverage>.025);
});
test('partition never duplicates either the pore reservoir, solution salt, or the pre-existing vapor',()=>{
 const x=run(a);for(const p of x.initial){near(p.bedIceKg,a.ice/2);near(p.poreKg,1.1);near(p.vaporKg,a.vapor/2);
 near(p.surfaceWaterKg,a.exposedKg/2);near(p.surfaceSaltKg/p.surfaceWaterKg,a.saltDissolved/a.liquid);}
 near(x.totals.waterKg,24);near(x.totals.saltKg,.24);near(x.absorbedWaterKg,0);
});
test('seal, flat control or high sill stops discharge; independent pond area can reverse overtopping',()=>{
 for(const opts of [{labK:0},{slopeDeg:0},{sillM:.005},{sillM:.002,pondM2:.02}]){
  const r=run(a,opts);near(r.crossedWaterKg,0);near(r.crossedSaltKg,0);
 }
 assert.ok(run(a,{sillM:.002,pondM2:.005}).crossedWaterKg>0);
});
test('on an open route net receipt includes the co-moving dissolved salt, never the entire 240 g',()=>{
 const r=run(a,{exchangePerDay:0}),[src,recv]=r.final;
 assert.ok(r.crossedWaterKg>0 && r.crossedWaterKg<r.initial[0].surfaceWaterKg);
 near(r.crossedSaltKg/r.crossedWaterKg,a.saltDissolved/a.liquid);
 near(recv.surfaceSaltKg-r.initial[1].surfaceSaltKg,r.crossedSaltKg);near(src.poreKg+recv.poreKg,2.2);
 near(r.frictionHeatJ,(r.crossedWaterKg+r.crossedSaltKg)*G*r.geometry.dropM);
 assert.ok(r.frictionHeatJ>0 && r.frictionHeatJ<.1);
});
test('a different distribution of the same pore space admits ≤10 g; not an unexplained sink',()=>{
 const r=run(a,settings.shiftedCapacity);near(r.absorbedWaterKg,.01);near(r.final[1].poreKg-r.initial[1].poreKg,.01);
 near(r.final[0].poreCapacityKg+r.final[1].poreCapacityKg,2.2);
 near(r.initial.reduce((s,p)=>s+p.poreKg+p.surfaceWaterKg,0),a.liquid);near(r.totals.waterKg,24);
});
test('finite vapor/heat: grade-only adiabatic does not spend the deep ice again; IR control freezes/grants no heat',()=>{
 const ad=run(a),dry=run(a,{exchangePerDay:0}),co=run(a,{skyK:210});
 for(const r of [ad,dry,co])for(let i=0;i<2;i++)near(r.final[i].bedIceKg,r.initial[i].bedIceKg);
 near(ad.irToSpaceJ,0);assert.ok(co.irToSpaceJ>0);assert.ok(co.netFusionFreezeKg>.01);
 assert.ok(co.crossedWaterKg<ad.crossedWaterKg);assert.ok(ad.evapKg>0);
 near(dry.evapKg+dry.dewKg+dry.frostKg+dry.sublimeKg,0);
 const netv=co.final.reduce((s,x,i)=>s+x.vaporKg-co.initial[i].vaporKg,0);
 near(netv,co.evapKg+co.sublimeKg-co.dewKg-co.frostKg);
});
test('everything finite, nonnegative and conserved across all terrain, phase and sampling controls',()=>{
 for(const age of [64,64.7,65,68])for(const opt of Object.values(settings)){const r=run(getFrame(age),opt);
  for(const p of r.final)for(const [k,v] of Object.entries(p))if(k!=='temperatureC'){assert.ok(Number.isFinite(v)&&v>=-2e-14,k);}
  near(r.residual.waterKg,0,1e-11);near(r.residual.saltKg,0,1e-12);near(r.residual.energyJ,0,1e-6);
  near(r.totals.waterKg,24,1e-11);near(r.totals.saltKg,.24,1e-12);
 }
});
test('zero source, unfed cold/dry controls: finite stock cannot be manufactured',()=>{
 const zero={...a,ice:0,liquid:0,vapor:0,saltTotal:0,saltDissolved:0,poreRetainedKg:0,exposedKg:0};
 for(const opt of [{},{skyK:210}]){const r=run(zero,opt);near(r.totals.waterKg,0);near(r.totals.saltKg,0);
  assert.equal(r.geometry.canPrimeFromExisting,false);near(r.crossedWaterKg,0);}
 near(run(getFrame(64)).crossedWaterKg,0);
});
test('alternative binary liquidus, from genesis: falls below pores, no wet donor left to route',()=>{
 const f=alternativeFrame(),r=run(f);assert.ok(f.liquid<f.poreCapacityKg);near(f.exposedKg,0);
 near(r.crossedWaterKg,0);near(r.crossedSaltKg,0);near(r.final[0].surfaceWaterKg+r.final[1].surfaceWaterKg,0);
 near(r.totals.waterKg,24,1e-8); // source outputs rounded, not renormalized
});
test('step convergence near the lip, in the cold branch and during infiltration',()=>{
 for(const opts of [{},{skyK:210},{capacityShiftKg:.01},{sillM:.005}]){
  const r5=run(a,{...opts,stepS:5}),r2=run(a,{...opts,stepS:2.5}),r1=run(a,{...opts,stepS:1.25});
  near(r2.crossedWaterKg,r1.crossedWaterKg,2.1e-6);near(r5.crossedWaterKg,r1.crossedWaterKg,3.8e-6);
  near(r5.netSkinFreezeKg,r1.netSkinFreezeKg,5e-6);
 }
});
test('documented low pressure beyond model and invalid conditions rejected',()=>{
 for(const opt of [{stepS:0},{labK:-.01},{pondM2:1},{hours:0},{viscosity:0},{untrackedHeat:1}])assert.throws(()=>run(a,opt));
 assert.throws(()=>run({...a,poreRetainedKg:3}));assert.throws(()=>run({...a,pressureMbar:1}));
});
test('portable results are reproducible; live transport is unknown, not zero',()=>{
 const stored=JSON.parse(read(new URL('results.json',import.meta.url)));
 const regenerated=JSON.parse(JSON.stringify(compact(analyze()),(k,v)=>typeof v==='number'?Number(v.toPrecision(11)):v));
 assert.deepEqual(stored,regenerated);assert.equal(stored.decision.actualDischarge,null);
});
