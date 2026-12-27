import test from 'node:test';import assert from 'node:assert/strict';import {make} from './snapshot.mjs';import {geometry,harmonicSlab,inventory,balance,holdoutCheck,LF,LS,SOL,MY} from './physics.mjs';import {forcedSlab,phaseLedger} from './solver-audit.mjs';import {runBacking} from './backing.mjs';import {crossCheck,loadVerifiedBins} from './meda-crosscheck.mjs';
const a=make(), T='2026-12-27T15:00:00Z', zero={absorbedSwJ:0,absorbedLwJ:0,emittedLwJ:0,sensibleIntoJ:0,bottomIntoJ:0};
const near=(x,y,t)=>assert(Number.isFinite(x)&&Math.abs(x-y)<=t,x+' vs '+y+' +/-'+t);
const row=()=>({layers:[{dzM:.5,capacityJperK:100000,tempC:-5,iceKg:1,liquidKg:0,vaporKg:0,saltKg:.01}],headVaporKg:0});
test('pinned V6 ×30 live, three finite one-square-metre columns and no future journal',()=>{
 const s=a.snapshot(T);near(s.age,57.116338541666664,1e-12);assert.equal(s.dayLabel,58);near(s.TglobalC,-31.54387197,1e-8);near(s.pMbar,64.69514205,1e-8);
 assert.deepEqual(s.sites.map(p=>p.id),['valles','hellas','olympus']);const [v,h,o]=s.sites;
 for(const [x,water,liquid] of [[v,8,.688443565876],[h,24,1.3645416919655],[o,2,0]]){near(x.iceKgM2+x.vaporKgM2+x.liquidKgM2,water,1e-8);near(x.liquidKgM2,liquid,1e-11);assert.equal(x.exposedKgM2,0);}
 assert.deepEqual(s.journal.map(n=>n.age),[44,47]);const before=structuredClone(s);a.byAge(2000);assert.deepEqual(a.snapshot(T),before);assert.deepEqual(make().snapshot(T),before);
});
test('archival trace, first complete state and wet journal are not the same instant',()=>{
 const {liquid,exposed,wet,wetFirstFullExposedKgM2}=a.thresholds();assert.equal(liquid.firstFullAge,44);assert.equal(exposed.firstSampleUtc,'2026-12-27T20:56:14.698Z');assert.equal(exposed.firstFullAge,65);assert.equal(wet.firstFullAge,68);
 assert.equal(wet.firstSampleUtc,'2026-12-27T23:17:39.372Z');assert.equal(wet.firstFullUtc,'2026-12-27T23:42:24.945Z');near(wetFirstFullExposedKgM2,.5320325509655657,1e-11);
 assert(!a.snapshot(wet.firstSampleUtc).journal.some(j=>j.key==='wet-1'));assert(a.snapshot(wet.firstFullUtc).journal.some(j=>j.key==='wet-1'));
});
test('thermal depth, gas geometry and phase depth are distinct outside displayed liquid thresholds',()=>{
 const g=a.geometryAt(T).find(c=>c.id==='hellas');near(g.g.depthM,.6975191193,1e-10);near(g.g.skinDepthM,.03332473306,1e-11);near(g.g.notionalParcelM3m2,9.34217484,1e-8);assert(g.g.freePoreVolumeUpperM3m2<.254);
 assert(g.g.parcelToTotalPoreVolume>33&&g.g.parcelToTotalPoreVolume<34);const start=a.geometryAt(a.world.epoch).find(c=>c.id==='hellas');assert(start.g.parcelToTotalPoreVolume>271);
 assert(g.cases[0].DoverDelta>20&&g.cases[1].DoverDelta<1);near(g.cases[1].phaseDeg,-67.38734993,1e-8);near(g.cases[1].lagBeyondDeepEarthDays,42.72082219,1e-8);
});
test('harmonic semi-analytical oracle satisfies surface/base flux, exact enthalpy and cell balances',()=>{
 const h=harmonicSlab({gamma:270,alpha:3.93e-8,D:.69751911931,period:MY,fluxAmplitude:1.75,phase:.68});
 for(const t of [0,MY*.123,MY*.726,MY]){near(h.atFlux(t,0),h.surfaceFlux(t),1e-12);near(h.atFlux(t,.69751911931),0,1e-12);near(h.storage(t)-h.storage(0),h.integral(0,t),1e-6);
  const a=.02,b=.13,dt=2,der=h.cvol*(b-a)*(h.at(t+dt,a,b)-h.at(t-dt,a,b))/(2*dt);near(der,h.atFlux(t,a)-h.atFlux(t,b),1e-8);}
});
test('audit rejects an extra external energy source, created water, salt, negative mass, duplicate heat capacity',()=>{
 const a=row(),b=structuredClone(a);b.layers[0].liquidKg=.1;b.layers[0].iceKg-=.1;b.layers[0].tempC-=LF*.1/b.layers[0].capacityJperK;near(balance(a,b,zero).residualJ,0,1e-8);
 assert.throws(()=>balance(a,b,{...zero,originalV6GroundJ:118000}));const dup=structuredClone(b);dup.layers[0].tempC+=.5;assert.throws(()=>balance(a,dup,zero));
 const newWater=structuredClone(b);newWater.headVaporKg=.1;assert.throws(()=>balance(a,newWater,{...zero,absorbedSwJ:.1*LS}));const salt=structuredClone(b);salt.layers[0].saltKg+=.01;assert.throws(()=>balance(a,salt,zero));
 assert.throws(()=>inventory({layers:[{...a.layers[0],iceKg:-1}]}));const c=structuredClone(a);c.layers[0].capacityJperK=200000;assert.throws(()=>balance(a,c,{...zero,sensibleIntoJ:-500000}));
});
test('actual FV reproduces finite dry-slab heat wave under independent exact flux',()=>{
 const ds=[1,2,4].map(refine=>forcedSlab({refine,nTime:128*refine}));for(let i=1;i<ds.length;i++){assert(ds[i].maxSkinAbsErrorK<ds[i-1].maxSkinAbsErrorK/2.5);assert(ds[i].cellRmsErrorK<ds[i-1].cellRmsErrorK/2.5);}
 const fine=ds[2];assert(fine.maxSkinAbsErrorK<.05);assert(fine.cellRmsErrorK<.01);assert(Math.abs(fine.skinPhaseDeg-fine.exactPhaseDeg)<.1);for(const d of ds){assert(d.maxWholeResidualJ<1e-5);assert(d.maxLayerResidualJ<1e-5);}
});
test('wet stress transfers close by cell, route, head and globally; dry, sealed, isothermal controls',()=>{
 const w=phaseLedger({nTime:256,numSols:4}),dry=phaseLedger({nTime:128,numSols:1,water:0,salt:0}),closed=phaseLedger({nTime:128,numSols:1,permeability:0}),constant=phaseLedger({nTime:64,numSols:1,constantK:240,water:0,salt:0});
 for(const c of [w,dry,closed,constant]){assert(c.maxStockErrorKg<=1e-8&&c.maxLayerMassErrorKg<=1e-9);assert(c.maxStepHeatErrorJ<1e-5&&c.maxLayerHeatErrorJ<1e-5&&Math.abs(c.cumulativeClosureJ)<=.01);}
 assert(w.melt>.1&&w.freeze>.1&&w.evap>.1&&w.headOut>.1&&w.headIn>.1);assert.equal(dry.maxLiquid,0);assert.equal(dry.endHeadKg,0);assert.equal(closed.headOut,0);assert.equal(closed.headIn,0);assert.equal(constant.minSurface,240);assert.equal(constant.maxSurface,240);assert.equal(constant.net,0);
});
test('held-out errors, coverage, target leakage and transfer scope cannot be hand-waved away',()=>{
 const rows=[34,35].map(id=>({id,rmseK:3,biasK:1,rangeErrorK:4,fractionHours:.8,hasNight:true,hasAfternoon:true}));const a={trainIds:[30,31],holdoutIds:[34,35],targetInForcing:false,targetUsedToChooseTrials:false,scope:'dry-Jezero',rows};
 assert(holdoutCheck(a).pass);for(const b of [{targetInForcing:true},{targetUsedToChooseTrials:true},{scope:'Jezero -> wet Hellas'},{trainIds:[30,35]},{rows:[]},{rows:rows.map(r=>({...r,hasNight:false}))},{rows:rows.map(r=>({...r,rmseK:5.1}))},{rows:rows.map(r=>({...r,biasK:3.1}))},{rows:rows.map(r=>({...r,rangeErrorK:-10.1}))}])assert(!holdoutCheck({...a,...b}).pass);
});
test('inert lower layers exchange signed heat but cannot contribute water/gas/salt or manufacture stored energy',()=>{
 const a=runBacking({end:2,depthSkin:0,dt:900}),b=runBacking({end:2,depthSkin:4,dt:900});assert.deepEqual(a.upperGeometry,b.upperGeometry);
 const g=b.backing;assert.equal(g.waterKg,0);assert.equal(g.saltKg,0);assert.equal(g.dryGasMol,0);assert.equal(g.initialGradientK,0);
 assert(g.addedCapacityJPerK>0&&g.dryDepthStartM===a.upperGeometry.depthM);
 near(g.netEnergyFromWetJ,-b.ledger.signedFromDeepJ,1e-5);assert(b.ledger.grossDownJ+b.ledger.grossUpJ>0);
 assert(b.ledger.maxStepResidualJ<1e-5&&b.ledger.maxWholeResidualJ<.01);assert.equal(a.ledger.signedFromDeepJ,0);assert(a.ledger.maxWaterErrorKg<1e-8&&b.ledger.maxWaterErrorKg<1e-8);
});
test('real held-out dry solver gate remains failed; results cannot be promoted because numerical checks pass',()=>{
 const d=loadVerifiedBins(),out=crossCheck(d);assert.equal(out.selectedGamma,250);assert.equal(out.checks.pass,false);
 near(out.held[0].rmseK,9.42542635,.005);near(out.held[1].rmseK,10.28105714,.005);
 assert(out.held.every(s=>s.biasK< -8&&s.maxNumericalDifferenceK<.32));assert(out.checks.averageRmseK>9.8);
});
