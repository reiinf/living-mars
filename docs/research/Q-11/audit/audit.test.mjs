import assert from'node:assert/strict';import test from'node:test';import{readFileSync as read,existsSync}from'node:fs';import{resolve,join,dirname}from'node:path';import{fileURLToPath}from'node:url';import{createHash}from'node:crypto';
import {frozen,rootPath,scales,pair,phaseBudget,valve,run} from './independent.mjs';import{independentReplay}from'./verify-carbon.mjs';import{independentWater}from'./verify-water.mjs';
const here=dirname(fileURLToPath(import.meta.url)),find=xs=>xs.find(existsSync),m=await frozen(rootPath()),requireJSON=n=>JSON.parse(read(join(here,n)));
test('same canonical genesis, with and without impulse, source exhausted once',()=>{
 const r=requireJSON('independent-results.json');assert.deepEqual(r.baselines[0].withImpulse,r.baselines[0].withoutImpulse);
 assert.equal(r.baselines[4].withImpulse.geology.heat,0);assert.equal(r.baselines[5].withImpulse.geology.heat,0);
 assert(r.baselines.every(v=>Math.abs(v.withoutImpulse.geology.gas-260)<1e-10&&v.withoutImpulse.geology.heat===600));
});
test('inlet sensible heat scales by added column mass, independent of reference',()=>{
 const r=scales();assert(Math.abs(r.sensibleInlet.sourceMassKgM2-32.87)<.01);
 const [a,b,c]=r.sensibleInlet.inlet;assert.equal(a.sensibleBoundary_Jm2,-c.sensibleBoundary_Jm2);
 assert.equal(b.airTempAfterMixK,210);assert(c.airTempAfterMixK>210&&c.airTempAfterMixK<260);
 assert(r.atmosphere[0].C_toSeasonalGround<1&&r.atmosphere[2].C_toSeasonalGround>1);
 assert(Math.abs(r.atmosphere[0].l1eFoldDaysAir-r.atmosphere[2].l1eFoldDaysAir)<1e-10);
});
test('finite two-phase common latent budget and full reversal',()=>{
 const r=phaseBudget();assert(r.independentBothWouldUseJ>r.heatJ);
 for(const x of r.rows){assert(Math.abs(x.closedReversalResidualJ)<1e-10);assert(x.latentJ<=r.heatJ);assert(x.returnedJ===x.latentJ);assert(Object.values(x.remainingKg).every(v=>v>=0));}
});
test('conservative transported sensible and latent energy on unequal areas',()=>{
 const a=pair();assert.equal(a.totalMassResidual,0);assert(Math.abs(a.totalEnergyResidualJ)<1e-10);assert(a.newT[1]>a.T[1]&&a.newT[1]<a.T[0]);
 assert.throws(()=>pair({dMass:4}));
});
test('analytical seasonal valve bound, exact frozen source and no artificial gas',async()=>{
 const actual=await valve(m,{years:3}),closed=await valve(m,{mode:'closed',years:3}),control=await valve(m,{mode:'control',years:3}),empty=await valve(m,{years:3,remaining:0,mode:'closed'});
 for(const x of [actual,closed,control,empty]){assert(x.maxResidualMbarEq<1e-8);assert(x.totalReleaseMbar<=x.analyticUpperIfConstantSourceMbar+1e-8);assert(x.finalDeepMbar>=0);}
 assert(actual.totalReleaseMbar>.5);assert.equal(closed.totalReleaseMbar,0);assert(control.totalReleaseMbar<1e-8);
});
test('candidate dry CO2/energy: independent total store vs boundary flux, no mass creation',async()=>{
 const p=find([join(here,'../carbon/twolayer.mjs'),join(here,'../mars-q11-carbon/twolayer.mjs')]),mola=find([join(here,'../../../../assets/mola-height.bin'),join(here,'../mars-live-0919/assets/mola-height.bin')]);
 assert(p&&mola,'candidate test modules/geography required');
 const x=(await independentReplay({modulePath:p,molaPath:mola,days:687,phase:true,perturb:true})).stat;
 assert(!x.negative);assert(x.storageClosureJm2<.1);assert(x.dEsourceResidualJm2<1e-3);assert(x.boundaryCumResidualJm2<.5);
 assert(x.perSpeciesMassResidualMbarEq<1e-8);assert(x.totalSolarGeometryResidualWm2<1e-8);assert(x.componentOLRResidualWm2<1e-8);assert(x.transportNetResidualWm2<1e-8);
});
test('candidate H2O geometric flux agrees with independent Euler and saturation',async()=>{
 const p=find([join(here,'../water/transport.mjs'),join(here,'../mars-q11-water/transport.mjs')]);assert(p);
 const r=await independentWater(p);assert(r.twoEqualHemispheres.relativeAgainstEuler<1e-12);assert(r.twoEqualHemispheres.dailySteps100RelativeAgainstContinuous<.002);
 assert(r.nonuniformDryBalanced.relativeInvariant<1e-12&&r.nonuniformFront.minKg>=0);
 assert(r.nonuniformFront.latentRelativeClosure<1e-12&&r.nonuniformFront.latentRelativePerCellMismatch<1e-12);
 assert(Math.abs(r.iceVapor.fluxAtSat)<1e-12&&r.iceVapor.sublimate>0&&r.iceVapor.condense<0&&r.iceVapor.emptyIce===0);
});

test('joint fixed-point final sources, energy and mass closure, physical no-go',()=>{
 const r=requireJSON('joint-results.json'),c=find([join(here,'../carbon/twolayer.mjs'),join(here,'../mars-q11-carbon/twolayer.mjs')]),w=find([join(here,'../water/transport.mjs'),join(here,'../mars-q11-water/transport.mjs')]);
 for(const [key,p]of [['carbon',c],['water',w]])assert.equal(r.source[key],createHash('sha256').update(read(p)).digest('hex'));
 assert.equal(r.tests.length,4);for(const x of r.tests){assert(!x.invalid);assert(x.maxStepEnergyJm2<.1&&x.maxCumEnergyJm2<1);assert(x.maxDryMassMbarEq<1e-8&&x.maxWaterKg<.1);}
 const a=r.tests[1].reports,b=r.tests[3].reports;
 assert(a[3].PFS.areaEqualLsWeightedRmsePrUm>a[3].PFS.constantBaselineRmsePrUm);
 assert(Math.abs(a[1].PFS.areaEqualLsWeightedRmsePrUm-b[1].PFS.areaEqualLsWeightedRmsePrUm)<.2);
});

