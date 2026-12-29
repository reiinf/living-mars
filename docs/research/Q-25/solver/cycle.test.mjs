import test from 'node:test';import assert from 'node:assert/strict';import {fileURLToPath} from 'node:url';
import {neglectedDrainageChallenge} from './external-challenge.mjs';import {runCycle,FLOOR} from './cycle.mjs';import {dependencies,verifyBaseline,worldSampler,geometrySummary,summarize,scenarios} from './run.mjs';
const repo=process.env.MARS_Q25_ROOT||fileURLToPath(new URL('../../../../',import.meta.url));
const deps=await dependencies(repo),eq=(a,b,t=3e-12)=>assert(Math.abs(a-b)<=t*Math.max(1,Math.abs(a),Math.abs(b)),a+' != '+b);
const row=(age,W,T=5,other={})=>{
 const dissolved=.5*.05844*W, s=.2;
 if(dissolved>s)throw new Error('test salt budget');
 return {age,groundC:T,saltMolal:W>0?.5:null,packet:{pressureAtm:.1,waterKg:W,waterVaporMol:.004,gasCO2Mol:2,nonCO2DryMol:.5,
  dissolvedSaltKg:dissolved,drySaltKg:s-dissolved,...other}};
};
const r=(rows,o={})=>runCycle(rows,o,deps);
const assertClosure=states=>{for(const s of states){
 eq(s.gasCO2Mol+s.activeDICMol+s.unresolvedWetMol+s.unresolvedNonliquidMol+s.exportedCO2Mol,s.totalInitialCMol);
 assert(s.gasCO2Mol>=0&&s.activeDICMol>=0&&s.unresolvedWetMol>=0&&s.unresolvedNonliquidMol>=0&&s.exportedCO2Mol>=0);
 if(s.phase==='dry'){eq(s.activeDICMol,0);eq(s.unresolvedWetMol,0);}
 if(s.phase!=='warm'){assert.equal(s.pHm,null);assert.equal(s.activeDICMol,0);assert.equal(s.targetDICMol,null);}
}};
test('initial row only opens packet; finite contact/no-phase-change, no per-day reloading',()=>{
 const rows=Array.from({length:11},(_,i)=>row(i,1,5,{gasCO2Mol:i===0?2:1e6,nonCO2DryMol:i===0?.5:4}));
 const x=r(rows),y=r(rows,{exposurePerDay:0}),z=r(rows,{exposurePerDay:.05});
 assert.equal(x[0].activeDICMol,0);assert(x[1].activeDICMol>0);
 eq(x.at(-1).activeDICMol,x[1].activeDICMol);
 assert(x.slice(2).every(a=>Math.abs(a.transfer.warmUptakeMol)+Math.abs(a.transfer.warmOutgasMol)<3e-12));
 eq(y.at(-1).activeDICMol,0);eq(y.at(-1).gasCO2Mol,2);eq(x.at(-1).otherDryMol,.5);
 eq(z.at(-1).activeDICMol,x[1].activeDICMol*(-Math.expm1(-.5)));
 assert.equal(z.at(-1).pHm,null);assertClosure(x);assertClosure(z);
});
test('cold unknown store, exact 0 vs nonzero trace cutoff; acid/base stocks disallowed',()=>{
 const q=[row(0,1,-1,{gasCO2Mol:1}),row(1,FLOOR*.01,-3),row(2,0,-20)];
 const a=r(q,{loss:'closure',retention:1,initialWetMol:.75});
 eq(a[0].unresolvedWetMol,.75);assert.equal(a[1].phase,'trace');eq(a[1].unresolvedWetMol,.75);eq(a[1].unresolvedNonliquidMol,0);
 assert.equal(a[2].phase,'dry');eq(a[2].unresolvedWetMol,0);eq(a[2].unresolvedNonliquidMol,.75);
 for(const ion of ['NaOHmol','HClmol','liquidCarbonMol'])assert.throws(()=>r([row(0,1,5,{[ion]:.01})]));
 assert.throws(()=>r([row(0,0,-5)],{initialWetMol:.01}));
 assert.throws(()=>r([row(0,0,-5,{nonCO2DryMol:0})]));
 assert.throws(()=>r([row(0,1,5),row(0,1,5)]));assertClosure(a);
});
test('monotone loss pro-rata telescopes; selective export closes carbon without replenishment',()=>{
 const rows=[row(0,2,-2,{gasCO2Mol:1.75}),row(1,1.5,-4),row(2,1,-5),row(3,.5,-10),row(4,0,-22)];
 for(const retention of [0,.3,1])for(const selectiveVent of [0,.37,1]){
  const o={initialWetMol:.25,loss:'pro-rata',retention,selectiveVent,exposurePerDay:0},x=r(rows,o);
  for(let i=0;i<rows.length;i++){
    const associated=.25*rows[i].packet.waterKg/2,removed=.25-associated,gas=removed*(1-retention);
    eq(x[i].unresolvedWetMol,associated);eq(x[i].unresolvedNonliquidMol,removed*retention);
    eq(x[i].exportedCO2Mol,gas*selectiveVent);eq(x[i].gasCO2Mol,1.75+gas*(1-selectiveVent));
  }
  assertClosure(x);
 }
});
test('cold concentration vs net-loss policy diverge, then cold-thaw never creates/reopens C',()=>{
 const rows=[row(0,2,-2),row(1,1,-5),row(2,1.5,-2),row(3,0,-22),row(4,1,-10),row(5,0,-24)];
 const p=r(rows,{initialWetMol:.4,loss:'pro-rata',retention:.5}),q=r(rows,{initialWetMol:.4,loss:'closure',retention:.5});
 eq(p[1].unresolvedWetMol,.2);eq(q[1].unresolvedWetMol,.4);
 eq(p[2].unresolvedWetMol,.2);eq(p[2].unresolvedNonliquidMol,.1);
 eq(p[3].unresolvedNonliquidMol,.2);eq(p[4].unresolvedNonliquidMol,.2);eq(p[4].unresolvedWetMol,0);
 eq(p[5].gasCO2Mol,2.2);eq(p[5].transfer.coldRejectMol,0);assertClosure(p);assertClosure(q);
});
test('synthetic warm-freeze-thaw sequence: reaccess is once; permanent retained separate; vent irrecoverable',()=>{
 const rows=[row(0,0,-25),row(1,2,5),row(2,1,-3),row(3,0,-22),row(4,.3,-5),row(5,2,5),row(6,2,5)];
 let a=r(rows,{retention:1,reaccess:'warm'}),b=r(rows,{retention:1,reaccess:'none'}),c=r(rows,{retention:0,selectiveVent:1});
 const x=a[1].activeDICMol;assert(x>0);
 eq(a[3].unresolvedNonliquidMol,x);eq(a[4].unresolvedWetMol,0);eq(a[4].unresolvedNonliquidMol,x);
 eq(a[5].transfer.reaccessMol,x);eq(a[5].activeDICMol,x);eq(a[6].transfer.reaccessMol,0);
 eq(b[5].unresolvedNonliquidMol,x);assert(b[5].activeDICMol>0&&b[5].activeDICMol<x);assert.equal(b[5].pHm,null);
 eq(c[3].exportedCO2Mol,x);eq(c[5].exportedCO2Mol,x);assert(c[5].activeDICMol<x);
 for (const z of [a,b,c])assertClosure(z);
});
test('zero carbon and empty-gas spectator check; fractional relaxation semigroup and scale',()=>{
 let zero=r([row(0,0,-5,{gasCO2Mol:0}),row(1,1,5),row(2,0,-5),row(3,1,5)]);
 for(const s of zero)eq(s.gasCO2Mol+s.activeDICMol+s.unresolvedWetMol+s.unresolvedNonliquidMol,0);
 const coarse=r([row(0,1),row(1,1)],{exposurePerDay:.7}),fine=r([0,.25,.5,.75,1].map(a=>row(a,1)),{exposurePerDay:.7});
 eq(coarse[1].activeDICMol,fine.at(-1).activeDICMol);assertClosure(fine);
});
test('baseline byte identifiers and native no-impact control; end-interval flows not current state',async()=>{
 await verifyBaseline(repo);const w=await worldSampler(repo,deps),without=await worldSampler(repo,deps,{noImpact:true});
 for(const age of [0,42,103,450,687,1032,1386,1424,36525])for(const s of without.sample(age))eq(s.packet.waterKg,0);
 for(const [id,day] of [['valles',1249],['hellas',1386],['olympus',520]]){
   const at=a=>w.sample(a).find(s=>s.site===id),a=at(day-1),b=at(day);
   assert(a.packet.waterKg>0);eq(b.packet.waterKg,0);assert(b.iceKg>a.iceKg);assert(a.nextDayWaterFlows.freeze>0);
   const audit=geometrySummary([a,b],deps);const cross=audit.crossings[0];assert.equal(cross.type,'liquid-disappears');eq(cross.nativeFullIntervalFlows.freeze,a.nextDayWaterFlows.freeze);
 }
});
test('sparse native regression: warm Q24 only, all C survives in known budget through colder wet and complete freeze',async()=>{
 const w=await worldSampler(repo,deps),ages=[0,46,99,100,103,400,750,751,768,769,790,791,823,824,829,830,1248,1249,1258,1287,1288,1309,1327,1328,36525];
 const rows=ages.map(a=>w.sample(a)[0]),a=summarize(rows,scenarios.closureRetained,deps),b=summarize(rows,scenarios.closureRejection,deps);
 assert(a.terminalNonliquidGramsC>1.6&&a.terminalNonliquidGramsC<1.8);eq(b.terminalNonliquidGramsC,0);
 eq(a.terminal.gasCO2Mol+a.terminal.unresolvedNonliquidMol,a.initialCMol);eq(b.terminal.gasCO2Mol,b.initialCMol);
});

test('primary terrestrial budget falsifies two-destination transfer as a universal law',()=>{
 const r=neglectedDrainageChallenge();
 for(const x of [r.reference,r.binaryGivenIce,r.binaryFitGas])eq(Object.values(x).reduce((a,b)=>a+b,0),1);
 eq(r.gasOverestimateFactorIfIceCorrect,84.625);assert(r.iceOverestimateFactorIfGasCorrect>3);eq(r.missingCompartmentAbsoluteFraction,.669);
});
