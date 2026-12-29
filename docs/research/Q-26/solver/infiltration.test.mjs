import test from 'node:test';import assert from 'node:assert/strict';import {readFile} from 'node:fs/promises';import {fileURLToPath} from 'node:url';
import {advance,elapsed,sealedCapacity} from './infiltration.mjs';import {warmFluid,pureVaporPa} from './fluid.mjs';
import {laboratory,satoControls} from './laboratory.mjs';import {sampler,verifyBaseline,nativeProbe,scenarios} from './run.mjs';
const root=process.env.MARS_Q26_ROOT||fileURLToPath(new URL('../../../../',import.meta.url));
const obsPath=process.env.MARS_Q26_OBSERVATIONS||new URL('../sources/observations.json',import.meta.url);
const eq=(a,b,tol=2e-11)=>assert(Math.abs(a-b)<=tol*Math.max(1,Math.abs(a),Math.abs(b)),a+' != '+b);
const p={areaM2:.2,pondAreaM2:1,depthM:.3,deltaTheta:.25,permeabilityM2:1e-13,capillaryPa:1000,gravityMS2:3.71,directionDownCos:1,
 densityKgM3:1005,viscosityPaS:.0017,ambientPa:15000,vaporPa:630};
const initial={donorWaterKg:10,donorSaltKg:.2,donorTracerMol:.05};
function ledger(b,a=initial){
 eq(b.donorWaterKg+b.receiverWaterKg,(a.donorWaterKg||0)+(a.receiverWaterKg||0));eq(b.donorSaltKg+b.receiverSaltKg,(a.donorSaltKg||0)+(a.receiverSaltKg||0));
 eq(b.donorTracerMol+b.receiverTracerMol,(a.donorTracerMol||0)+(a.receiverTracerMol||0));
 assert(b.donorWaterKg>=0&&b.donorSaltKg>=0&&b.receiverWaterKg>=0&&b.receiverSaltKg>=0);
 if(b.transferredWaterKg>0&&a.donorWaterKg>0){eq(b.transferredSaltKg/b.transferredWaterKg,a.donorSaltKg/a.donorWaterKg);eq(b.transferredTracerMol/b.transferredWaterKg,a.donorTracerMol/a.donorWaterKg);}
}
test('Washburn exact singular start, independent of gravity at zero-head horizontal; no fictitious impulse',()=>{
 const q={...p,headMode:'fixed',imposedHeadM:0,directionDownCos:0};const duration=3600;
 const z=Math.sqrt(2*p.permeabilityM2*p.capillaryPa*duration/(p.viscosityPaS*p.deltaTheta));
 for(const gravityMS2 of [0,3.71,9.81]){let x=advance(initial,{...q,gravityMS2},duration);eq(x.frontM,z);ledger(x);eq(advance(initial,{...q,gravityMS2},0).frontM,0);}
});
test('unit pressure-gradient Darcy control and zero net drive',()=>{
 const q={...p,headMode:'fixed',imposedHeadM:0,capillaryPa:0},t=10;
 eq(advance(initial,q,t).frontM,p.permeabilityM2/(p.viscosityPaS*p.deltaTheta)*p.densityKgM3*p.gravityMS2*t);
 for(const x of [{...q,gravityMS2:0},{...q,directionDownCos:0},{...q,directionDownCos:-1},{...q,permeabilityM2:0},{...q,connected:false}])eq(advance(initial,x,1e6).frontM,0);
 assert.equal(elapsed(0,.1,0,0,1e-7),Infinity);
 eq(elapsed(0,.1,0,5,1e-7),2e5);
});
test('finite falling head semigroup and complete donor/receiver exhaustion; no moving salt without carrier',()=>{
 const x=advance(initial,p,3600),a=advance(initial,p,1800),b=advance(a,p,1800);
 eq(x.frontM,b.frontM);eq(x.donorWaterKg,b.donorWaterKg);eq(x.donorSaltKg,b.donorSaltKg);ledger(x);ledger(b,a);
 const donor={donorWaterKg:.12,donorSaltKg:.001,donorTracerMol:.0001};
 const y=advance(donor,p,1e9);eq(y.donorWaterKg,0);eq(y.donorSaltKg,0);eq(y.receiverWaterKg,.12);ledger(y,donor);
 const z=advance(initial,{...p,depthM:.01},1e9);eq(z.frontM,.01);eq(z.receiverWaterKg+z.receiverSaltKg,.2*.25*.01*1005);ledger(z);
 eq(advance(z,{...p,depthM:.01},1e9).transferredWaterKg,0);
 assert.throws(()=>advance({donorWaterKg:0,donorSaltKg:.01},p,10));
 assert.throws(()=>advance({donorWaterKg:1,donorSaltKg:.31},p,10));
 eq(advance({donorWaterKg:0},p,10).frontM,0);
});
test('opposing gravity approaches capillary rise pressure limit without crossing it',()=>{
 const q={...p,headMode:'fixed',imposedHeadM:0,directionDownCos:-1,capillaryPa:100},lim=100/(p.densityKgM3*p.gravityMS2);
 for(const t of [10,100,10000,1e6]){let x=advance(initial,q,t);assert(x.frontM<lim);eq(x.frontLimitM,lim);ledger(x);}
});
test('separate static trapped-gas bound, no dynamic claim or bypass',()=>{
 const q={...p,gravityMS2:0,headMode:'fixed',imposedHeadM:0},G=p.areaM2*p.depthM*p.deltaTheta;
 let x=sealedCapacity(initial,q,G),expected=G*p.capillaryPa/(p.ambientPa+p.capillaryPa);
 eq(x.maxSolutionM3,expected);eq(x.gasPressureAtLimitPa,p.ambientPa+p.capillaryPa);assert(x.noDynamics);
 let y=sealedCapacity(initial,q,G*2);eq(y.maxSolutionM3,2*expected);
 assert.throws(()=>advance(initial,{...q,gasVent:'sealed'},3600));assert.throws(()=>sealedCapacity(initial,q,G*.5));
});
test('warm single-liquid gate, explicit unsupported tension and invalid states',()=>{
 const q=advance(initial,{...p,ambientPa:500,vaporPa:600},100);assert.equal(q.gate.supported,false);eq(q.transferredWaterKg,0);
 const tension=advance(initial,{...p,ambientPa:1000,vaporPa:600,capillaryPa:1000},100);assert.equal(tension.gate.supported,false);
 assert.equal(advance(initial,{...p,ambientPa:1000,vaporPa:600,capillaryPa:1000,allowUnsupportedTension:true},100).gate.tension,true);
 for(const x of [{...p,deltaTheta:1.2},{...p,directionDownCos:1.3},{...p,viscosityPaS:0}])assert.throws(()=>advance(initial,x,5));
 assert.throws(()=>advance({...initial,frontM:.05},p,10));assert.throws(()=>advance(initial,p,-1));
});
test('aqueous property basis molarity from molality and applicable temperature gate',()=>{
 eq(warmFluid(0,0).densityKgM3,999.87);eq(warmFluid(25,0).viscosityPaS,.00089);eq(warmFluid(0,0).viscosityPaS,.00179);
 for(const T of [0,25])for(const m of [.15,.26,1]){const x=warmFluid(T,m);eq(x.molarityMolL,m*x.densityKgM3/1000/(1+.05844277*m));assert(x.relativeViscosity>1);}
 assert.equal(warmFluid(-.1,.2),null);assert.equal(warmFluid(25.1,.2),null);assert.equal(warmFluid(0,2),null);
 assert(pureVaporPa(20)>pureVaporPa(0));
});
test('strict validation does not leak heldout mobile Δθ/K/F into h10 fit; show coarse failure',async()=>{
 const data=JSON.parse(await readFile(obsPath,'utf8')),a=laboratory(data);
 assert.equal(a.aggregates.all.strict.points,581);assert(a.aggregates.all.strict.pooledRmseCm<1.10&&a.aggregates.all.strict.pooledRmseCm>1.0);
 assert(a.aggregates.all.strictNoSuction.pooledRmseCm>2.4);
 assert.equal(a.validation.filter(x=>x.all.strict.rmseCm>x.all.strictNoSuction.rmseCm).length,4);
 const altered=structuredClone(data);for(const row of altered.table1_rows)if(row[2]!==10){row[7]=.2;row[9]*=2;}
 const b=laboratory(altered);assert.deepEqual(a.fit,b.fit);assert.deepEqual(a.validation.map(x=>x.all.strict),b.validation.map(x=>x.all.strict));
 assert.notDeepEqual(a.aggregates.all.conditioned,b.aggregates.all.conditioned);
 assert(satoControls().every(x=>x.caveat.includes('not available')));
});
test('unchanged native inputs and finite donor/receiver split at age103: no lifting existing retained water',async()=>{
 await verifyBaseline(root);const sample=await sampler(root),a=sample(103);
 assert.deepEqual(a,sample(103));for(const row of a.slice(0,2)){
  const x=nativeProbe(row,scenarios.reference1h),slow=nativeProbe(row,scenarios.slow1h),fast=nativeProbe(row,scenarios.fast1h),wide=nativeProbe(row,scenarios.biggerReceiver1d);
  eq(x.waterMassBefore,row.exposedWaterKg);eq(x.saltBefore,row.dissolvedSaltKg*row.exposedWaterKg/row.waterKg);
  assert(x.transferWaterKg>2&&x.transferWaterKg<2.3);assert(slow.transferWaterKg<.23&&fast.transferWaterKg>4.9);
  assert(x.sealedStaticMaximumWaterKg<.4);eq(wide.transferWaterKg,row.exposedWaterKg);
  eq(x.totalSaltResidualKg,0);eq(x.totalWaterResidualKg,0);eq(nativeProbe(row,scenarios.noContact1h).transferWaterKg,0);
 }
 assert.equal(nativeProbe(a[2],scenarios.reference1h),null);
 for(const age of [136,365,520])assert.equal(nativeProbe(sample(age)[2],scenarios.reference1h),null);
});
