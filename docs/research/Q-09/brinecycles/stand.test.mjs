import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync as read} from 'node:fs';
import {FRAMES,CASES,MAX_WT,meltPoint,run,analyze,incidence} from './stand.mjs';
const a=FRAMES.firstFuture,near=(x,y,t=1e-10)=>assert.ok(Math.abs(x-y)<=t,`${x} != ${y} ±${t}`);
test('VII snapshots simultaneously preserve water/NaCl, including future distinction',()=>{
 assert.ok(FRAMES.now.age<70);near(FRAMES.now.exposed,0);near(a.exposed,.005828942048913266);
 assert.ok(FRAMES.thresholdFuture.coverage>.025);
 for(const f of Object.values(FRAMES)){near(f.ice+f.liquid+f.vapor,24);near(f.salt,.24);near(f.p*f.vapor/(f.dryMol*.01801528+f.vapor),f.pv);near(f.exposed/18,f.coverage);}
});
test('binary NaCl endpoint, pure ice and VII initial concentration',()=>{
 near(MAX_WT,.23177919296,1e-12);near(meltPoint(1,0),0);near(meltPoint(0,.1),-21.2);
 for(const f of [a,FRAMES.thresholdFuture])near(meltPoint(f.liquid,f.salt),f.t,1e-11);
 assert.ok(meltPoint(.01,.001)<meltPoint(.02,.001));
});
test('null external boundary: closed mass and no radiative transfer conserve pulse',()=>{
 const x=run(a,{sols:1,massTransfer:0,airMixPerHour:0,bedG:0,solarTransmission:0,emissivity:0});
 near(x.final.wet.liquid,a.exposed,1e-12);near(x.final.wet.v,a.vapor/2);near(x.final.trap.v,a.vapor/2);near(x.final.trap.ice,0);
 near(x.flux.skyJ+x.flux.sunJ+x.flux.irJ,0);near(x.residual.energy,0,1e-8);
});
test('closed case has same astronomical forcing but no cross-phase vapor flux',()=>{
 const x=run(a,CASES.sealed),y=run(a);
 near(x.flux.sunJ,y.flux.sunJ,1e-8);near(x.flux.skyJ,y.flux.skyJ,1e-8);
 near(x.flux.evap+x.flux.subl+x.flux.dew+x.flux.frost,0);near(x.final.trap.ice,0);near(x.final.trap.taggedCond,0);
 near(x.final.wet.liquid+x.final.wet.ice,a.exposed);
});
test('a dry current skin cannot manufacture a saline film from a full underlying reservoir',()=>{
 const x=run(FRAMES.now);near(x.initial.wet.salt,0);near(x.final.wet.salt,0);near(x.final.wet.liquid,0);
 assert.ok(x.final.trap.ice>0);near(x.final.trap.taggedCond,0);
 assert.ok(x.sols.every(s=>s.maxLiquidKg===0));
});
test('first full exposure: natural boundary differs sharply with only sky temperature/contact',()=>{
 const x=run(a),y=run(a,CASES.coldSky),z=run(a,CASES.noBedLink);
 for(const r of [x,y,z])assert.equal(r.nights.filter(n=>n.complete).length,3);
 assert.equal(x.nights.filter(n=>n.survived).length,3);assert.equal(x.nights.filter(n=>n.initialWaterSurvived).length,3);
 for(const r of [y,z]){assert.equal(r.nights.filter(n=>n.survived).length,0);near(r.final.wet.liquid,0);
 assert.ok(r.intervals.length>=4);near(r.final.wet.solidSalt,r.initial.wet.salt);}
 near(z.flux.bedToWetJ+z.flux.bedToTrapJ,0);
});
test('aeolian/deposition source attribution: frost cannot be identified as the lost liquid pulse',()=>{
 const x=run(a),f=x.final;
 near(x.initial.wet.salt,a.salt*a.exposed/a.liquid);near(f.trap.salt,0);near(f.wet.salt,x.initial.wet.salt);
 assert.ok(f.trap.ice>.003);assert.ok(f.trap.taggedCond/f.trap.ice<.001);
 near(f.wet.taggedCond+f.trap.taggedCond+f.wet.taggedV+f.trap.taggedV,a.exposed);
});
test('all fixed scenarios conserve H2O, total salt, tagged water, and recorded energy',()=>{
 for(const a of Object.values(FRAMES))for(const opt of Object.values(CASES)){
  const r=run(a,opt);
  near(r.finalTotals.water,24,1e-10);near(r.finalTotals.salt,.24);
  near(r.finalTotals.tag,a.exposed);assert.ok(r.maxError.energy<1e-5);
  for(const x of [r.final.wet,r.final.trap,...r.sols.flatMap(x=>[x.wet,x.trap])]){
   for(const k of Object.keys(x).filter(k=>k!=='tempC'))assert.ok(Number.isFinite(x[k])&&x[k]>=-1e-12,k);
   near(x.solidSalt+x.dissolvedSalt,x.salt);assert.ok(x.taggedCond<=x.ice+x.liquid+1e-10);assert.ok(x.taggedV<=x.v+1e-10);
  }
  near(r.final.bed.maxOverflow,0,1e-10);
 }
});
test('step convergence keeps survival verdict and phase masses at milligram-to-centigram precision',()=>{
 for(const opt of [CASES.baseline,CASES.coldSky,CASES.ventilated,CASES.thinPatch]){
  const x=run(a,{...opt,stepS:30}),y=run(a,{...opt,stepS:15});
  near(x.final.wet.liquid,y.final.wet.liquid,2e-6);near(x.final.trap.ice,y.final.trap.ice,6e-6);
  assert.equal(x.nights.filter(n=>n.survived).length,y.nights.filter(n=>n.survived).length);
  assert.ok(Math.abs(x.intervals.reduce((s,n)=>s+n.hours,0)-y.intervals.reduce((s,n)=>s+n.hours,0))<.055);
 }
});
test('solar geometry cycles naturally and ignores negative incidence for direct sun',()=>{
 assert.ok(incidence(70,0)<0);assert.ok(incidence(70,8*3600)>0);
 const d=run(a,{sols:1,solarTransmission:0});near(d.flux.sunJ,0);
});
test('zero accessible water is not an unlimited atmosphere source; invalid inputs rejected',()=>{
 const f={...a,ice:0,liquid:0,vapor:0,salt:0,dissolved:0,pore:0,exposed:0};
 const x=run(f,{sols:1});near(x.finalTotals.water,0);near(x.finalTotals.salt,0);
 for(const options of [{steps:60},{massTransfer:-1},{wetArea:1},{stepS:0},{skinDepth:1000}])assert.throws(()=>run(a,options));
});
test('exact compact results reproduce from pinned fixtures, true duration unknown',()=>{
 const d=JSON.parse(read(new URL('results.json',import.meta.url)));
 const n=JSON.parse(JSON.stringify(analyze(),(k,v)=>typeof v==='number'?Number(v.toPrecision(10)):v));assert.deepEqual(d,n);
 assert.equal(d.result.actualNightSurvival,null);
});
