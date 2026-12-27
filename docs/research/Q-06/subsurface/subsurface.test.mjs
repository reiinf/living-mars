import test from 'node:test';
import assert from 'node:assert/strict';
import {configure,startFrozen,advanceFrozen,mass,energy,poreBounds,poreMultiplier,vaporDiffusivity,MY,LS} from './subsurface.mjs';
import {snapshots,forcing,replay,cases} from './run.mjs';
const profile={heatCapacityMJ:.95,dryGasMolM2:45,conductanceWPerK:1.25};
const opening={ice:24,liquid:0,vapor:0,groundTempC:-40};
const force={tC:-43,pMbar:340};
const near=(x,y,n=1e-10)=>assert.ok(Math.abs(x-y)<n,`${x} != ${y}`);
test('finite geometry: split existing 24 kg and C at same temperature, reject too-small pores',()=>{
 const m=configure(profile);near(m.cs+m.cb,profile.heatCapacityMJ);
 const s=startFrozen(opening,m,.5);near(mass(s),24);near(energy(s,m),profile.heatCapacityMJ*opening.groundTempC);
 assert.throws(()=>startFrozen(opening,configure(profile,{connectedIceLayerM:.01}),1));
 assert.throws(()=>configure(profile,{lidDepthM:10}));assert.throws(()=>startFrozen({...opening,liquid:.01},m,.5));
 assert.throws(()=>startFrozen({...opening,groundTempC:-20},m,0));
 assert.throws(()=>advanceFrozen(s,{...force,tC:-18},m,3600));
});
test('known unknowns: raw capacity, skin depth/suction not creation of a liquid pathway',()=>{
 const b=poreBounds(snapshots(45).hellas);assert.ok(b.liquidKg>0);near(b.minimumSaturatedThicknessM,.0652238,1e-5);
 assert.ok(b.liquidOnlyThicknessM<.003);assert.ok(b.dailyAmplitudeFraction<.01);assert.ok(b.annualAmplitudeFraction>.8);
 near(b.poreSuctionPa,15000,1e-7);assert.throws(()=>poreBounds(opening,{porosity:0}));
});
test('lab scaling is pressure-dependent within molecular regime; pore blocking reverses as ice leaves',()=>{
 const m=configure(profile,{sealingExponent:2}),s=startFrozen(opening,m,1);
 assert.ok(poreMultiplier(s,m)<.04);assert.equal(poreMultiplier({...s,iceBuriedKg:0},m),1);
 assert.ok(poreMultiplier(s,configure(profile,{sealingExponent:2,sealResistanceFraction:.05}))>poreMultiplier(s,m));
 near(vaporDiffusivity(-43,34000,m)*2,vaporDiffusivity(-43,17000,m));
});
test('no diffusion/no vent is thermal only; no new H2O or phase ledgers',()=>{
 const m=configure(profile,{diffusivity600:0,ventDays:Infinity}),s=startFrozen(opening,m,1);
 const x=advanceFrozen(s,force,m,3600);near(x.state.iceBuriedKg,24);assert.equal(x.state.vaporKg,0);
 near(x.budget.exportedVaporKg+x.budget.buriedSublimationKg+x.budget.buriedDepositionKg,0);
 assert.ok(x.budget.boundaryOutMJ>0&&x.budget.upHeatMJ>0);near(x.budget.energyResidualMJ,0);
});
test('ice + dry air + salt are not new water: zero mass and high exchange still dry',()=>{
 const m=configure(profile),s=startFrozen({...opening,ice:0},m,.5),x=advanceFrozen(s,force,m,86400);
 near(mass(x.state),0);assert.equal(x.budget.exportedVaporKg,0);near(x.budget.energyResidualMJ,0);
});
test('vapor flux from warmer buried ice can deposit to colder surface (no scripted directions)',()=>{
 const m=configure(profile,{ventDays:Infinity}),s=startFrozen(opening,m,.5);
 s.surfaceC=-60;s.buriedC=-35;
 const x=advanceFrozen(s,{...force,tC:-60},m,86400);
 assert.ok(x.budget.buriedSublimationKg>0&&x.budget.surfaceDepositionKg>0);near(mass(x.state),mass(s));
 near(x.budget.energyResidualMJ,0);assert.equal(x.budget.exportedVaporKg,0);
});
test('dry vent exports actual vapor only, with booked latent enthalpy in the external register; nothing disappears',()=>{
 const m=configure(profile,{ventDays:.1}),s=startFrozen(opening,m,1),x=advanceFrozen(s,force,m,86400);
 assert.ok(x.state.trapKg>0);near(x.state.trapKg,x.budget.exportedVaporKg);
 near(x.budget.exportedLatentMJ,LS*x.state.trapKg);near(mass(x.state),mass(s));near(x.budget.energyResidualMJ,0);
 assert.equal(s.trapKg,0);
});
const rows=forcing(MY);
const r=name=>replay(rows,...cases[name],4);
test('full archive entry: actual year after heat is frozen; separate control, open, sealed, surface migration',()=>{
 const a=r('surface-closed'),b=r('surface-vent'),c=r('buried-open-vent'),d=r('buried-self-sealed-vent');
 for(const id of ['valles','hellas','olympus']){
   assert.ok(a[id].final.iceBuriedKg>0);assert.equal(a[id].final.trapKg,0);
   assert.ok(d[id].final.trapKg<c[id].final.trapKg&&c[id].final.trapKg<b[id].final.trapKg);
   for(const v of [a[id],b[id],c[id],d[id]]){
     assert.ok(v.maxMassErrorKg<1e-9&&v.maxEnergyErrorMJ<1e-8);
     assert.ok(v.budget.maxLinearizationK<.05);assert.ok(v.maxBuriedC<-21.1);
     near(v.final.iceBuriedKg-v.opening.iceBuriedKg,v.budget.buriedDepositionKg-v.budget.buriedSublimationKg,1e-9);
   }
 }
});
test('half-year end-to-end rerun with smaller time-step checks convergence, not false precision',()=>{
 const b=[2,4,8].map(n=>replay(rows.slice(0,346),...cases['buried-open-vent'],n).hellas.final.trapKg);
 assert.ok(Math.abs(b[2]-b[1])<.001);assert.ok(Math.abs(b[2]-b[1])<Math.abs(b[1]-b[0]));
});
