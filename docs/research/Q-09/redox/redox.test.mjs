import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';
import {S,R,props,reactions,halfReactions,halfLedger,inventory,reactionDG,oneParcel,run} from './redox.mjs';
import {study,forcing} from './study.mjs';
const a=study(),near=(x,y,t)=>assert.ok(Math.abs(x-y)<=t,`${x} != ${y}`);
test('site chronology comes from exact pinned VII, rather than a wet-day narrative',()=>{
 assert.equal(forcing.rows.length,1401);assert.equal(a.firstSurfaceMgAge,70);assert.equal(a.firstLiquidMgAge,44);
 near(forcing.rows[65][1],1.7031646358106602,1e-12);near(forcing.rows[70][1],2.2058289420489134,1e-12);
 near(forcing.rows[70][4],.45394426515581454,1e-12);
 assert(forcing.rows[365][1]>10*forcing.rows[70][1]);assert(forcing.rows[365][4]<forcing.rows[70][4]/20);
});
test('both reactions conserve all atoms, neutral charge, and four redox electrons',()=>{
 for(const r of Object.keys(reactions)){
  const nu=props(r).nu;for(const x of Object.values(inventory(nu)))near(x,0,1e-15);
  near(Object.entries(nu).reduce((n,[k,v])=>n+v*S[k].M,0),0,1e-15);
  near(Object.entries(nu).reduce((n,[k,v])=>n+v*S[k].fe2,0),-4,0);
  near(Object.entries(nu).reduce((n,[k,v])=>n+v*S[k].fe3,0),4,0);
  assert.equal(nu.o2,-1);
  const halves=halfReactions(r);
  for(const half of halves)for(const x of Object.values(halfLedger(half)))assert.equal(x,0);
  for(const k of new Set(halves.flatMap(Object.keys)))assert.equal((halves[0][k]||0)+(halves[1][k]||0),nu[k]||0);
 }
});
test('reference thermodynamic table and pressure/water activity signs',()=>{
 near(props('goethite').H,-543800,1e-6);
 near(props('goethite').entropy,-322.532,1e-9);
 near(reactionDG('goethite',298.15,1,1e5),-447636.9082,1);
 assert(reactionDG('goethite',260,.8,.01)>reactionDG('goethite',260,1,.1));
 near(reactionDG('hematite',260,.3,.1),reactionDG('hematite',260,1,.1),1e-9);
});
test('one finite parcel matches independent exact gas-integral and internal energy balance',()=>{
 const T=266,aw=.9,p=.4,V=.001,n=p*V/(R*T);
 const r=oneParcel('goethite',{T,aw,p,volumeM3:V,faMol:1,accessibleWaterMol:1,captureFraction:1});
 near(r.dx,n,1e-20);near(r.inMol,r.outMol+r.dx,1e-20);
 near(r.workJ,n*(-reactionDG('goethite',T,aw,p)-R*T),1e-12);
 near(r.heatJ,n*(543800-R*T),1e-12);
 near(r.energyResidualJ,0,1e-8);
});
test('independent exact depletion bound for tiny mineral or water; no invented reactants',()=>{
 const q={T:265,aw:.9,p:1,volumeM3:1,faMol:1,accessibleWaterMol:1,captureFraction:1};
 near(oneParcel('goethite',{...q,faMol:1e-7}).dx,5e-8,1e-15);
 near(oneParcel('goethite',{...q,accessibleWaterMol:2e-7}).dx,1e-7,1e-15);
 near(oneParcel('goethite',{...q,p:0}).dx,0,0);
});
test('every one of 15 actual-forcing alternatives conserves reactants, atoms, energy and volume',()=>{
 for(const x of Object.values(a.outcomes)){
  assert(x.consumedO2Mg>=-1e-10&&x.consumedO2Mg<=x.suppliedO2Mg+1e-10);
  assert(x.faConsumedMg<=x.faG*1000+1e-9&&x.waterBoundMg<=24e6);assert(x.usedVolumeL<=x.airBudgetL+1e-12);
  assert(x.chemicalWorkCeilingJ>=0&&x.heatIfNoWorkJ>=x.chemicalWorkCeilingJ);
  assert(x.peakResiduals.massKg<1e-12&&x.peakResiduals.atomMol<1e-10&&x.peakResiduals.energyJ<3e-7&&x.peakResiduals.electronMol<1e-12);
  assert(Math.abs(x.cumulativeMassResidualKg)<1e-12&&x.cumulativeAtomResidualMol<1e-10&&Math.abs(x.cumulativeElectronResidualMol)<1e-12);
  assert(x.unresolvedRealMars.actualChemicalWork===null);
 }
});
test('controls reject conclusions without liquid, electron donor, oxygen or gas access; no one-J life gate',()=>{
 for(const k of ['noWet','noO2','noFeII','noAccess']){assert.equal(a.outcomes[k].chemicalWorkCeilingJ,0);assert.equal(a.outcomes[k].oneJReportingAge,null);}
 assert.equal(a.canonicalLocalRedox,null);assert.equal(a.canonicalGlobalFluxChange,0);
});
test('same finite parcels: complete capture, kinetics, late access, alternative mineral product',()=>{
 const o=a.outcomes;near(o.maximum.suppliedO2Mg,o.reference.suppliedO2Mg,1e-12);assert(o.reference.chemicalWorkCeilingJ<o.maximum.chemicalWorkCeilingJ);
 assert(o.verySlow.chemicalWorkCeilingJ<o.slow.chemicalWorkCeilingJ&&o.slow.chemicalWorkCeilingJ<o.reference.chemicalWorkCeilingJ);
 assert(o.delayedMaximum.chemicalWorkCeilingJ<o.maximum.chemicalWorkCeilingJ/20);
 assert(o.delayed.oneJReportingAge===null);
 assert(o.dryProduct.waterBoundMg===0&&o.reference.waterBoundMg>0);
 near(o.dryProduct.consumedO2Mg,o.reference.consumedO2Mg,1e-7);
 assert(o.smallMineral.consumedO2Mg<o.maximum.consumedO2Mg);
});
test('checked-in compact result is deterministic',()=>assert.deepEqual(a,JSON.parse(fs.readFileSync(new URL('./results.json',import.meta.url)))));
