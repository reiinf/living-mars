import test from 'node:test';
import assert from 'node:assert/strict';
import {COUPLED_DEFAULTS as D,COUPLED_CLOCK as CLOCK,runCoupled,coupledChange,coupledWallDays} from '../src/long-cycle-coupled.js';

const MY=CLOCK.marsYearDays, Y=CLOCK.earthYearDays, cutoff=D.heatJ/D.heatFluxW/86400;
const last=(r)=>r.frames.at(-1), near=(a,b,tol)=>assert.ok(Math.abs(a-b)<=tol,`${a} vs ${b}; tolerance ${tol}`);
const sunny={transmission:.95}, after3=[cutoff,cutoff+MY,cutoff+2*MY,cutoff+3*MY];
function conservation(f){
 const b=f.balances;for(const k of ['waterKg','Cmol','CaMol','SiMol','Omol'])near(b[k],0,1e-8);
 near(b.energyResidualJ,0,.1);near(b.grossFluxResidualJ,0,.1);near(b.heaterResidualJ,0,.1);
 for(const k of ['waterSourceKg','waterReceiverKg','liquidA','liquidB','waterColdTrapKg','sourceHeatRemainingJ','gasReceiverMol','gasSourceMol','carbonateMol','silicaMol','rockMol'])
   assert.ok(f[k]>=-1e-12,k);
 assert.ok(f.liquidA<=f.waterSourceKg+1e-10 && f.liquidB<=f.waterReceiverKg+1e-10);
}

test('matched H0/H1/H2: gas communication alone does not create receiving water; opening without delivered heat is insufficient',()=>{
 const h0=last(runCoupled({...sunny,case:'H0'},after3)),h1=last(runCoupled({...sunny,case:'H1'},after3)),h2=last(runCoupled(sunny,after3));
 for(const f of [h0,h1,h2])conservation(f);
 assert.equal(h0.gasReceiverMol,0); assert.ok(h1.gasReceiverMol>0);
 assert.equal(h0.waterReceiverKg,0);assert.equal(h1.waterReceiverKg,0);assert.ok(h2.waterReceiverKg>5);
 for(const q of [{heatJ:0},{heatFluxW:0},{hydraulicMPerDay:0},{waterKg:0}])assert.equal(last(runCoupled({...sunny,...q},after3)).waterReceiverKg,0);
});
test('equal finite joules at insufficient power may never melt the source; H2 is not a switch for life or groundwater',()=>{
 for(const heatFluxW of [.05,.5,1]){const r=runCoupled({...sunny,heatFluxW},[6200]);assert.equal(last(r).sourceHeatRemainingJ,0);assert.equal(r.firstFlow,null);}
 assert.ok(last(runCoupled({...sunny,heatFluxW:5},[3000])).waterReceiverKg>1);
});
test('three post-impulse Mars years: dark sunny patch repeatedly melts and freezes; the cold one preserves redistributed ice only',()=>{
 const warm=runCoupled(sunny,after3),cold=runCoupled({},after3);
 for(let i=2;i<warm.frames.length;i++){const f=warm.frames[i];conservation(f);near(f.window.heaterJ,0,1e-5);
   assert.ok(f.window.freezeKg>3 && f.window.meltKg>3 && f.window.carbonateMol>0);
   assert.equal(cold.frames[i].window.meltKg,0);assert.equal(cold.frames[i].window.carbonateMol,0);}
 assert.ok(warm.firstFlow<warm.pulseEndsDays&&warm.firstWet<warm.pulseEndsDays&&warm.firstRefreeze!==null);
 assert.ok(last(cold).waterReceiverKg>1);
});
test('local radiative feedback, solar control and finite reactants separate storage from recurrence',()=>{
 const bright=last(runCoupled({...sunny,case:'H3'},after3));
 const weak=last(runCoupled({...sunny,case:'H3',iceAlbedoRise:.04},after3));
 const dark=last(runCoupled({...sunny,case:'H3',iceAlbedoRise:0},after3)),h2=last(runCoupled(sunny,after3));
 assert.equal(bright.window.meltKg,0);assert.ok(weak.window.meltKg>5);assert.ok(weak.window.meltKg<dark.window.meltKg);
 assert.deepEqual(dark,h2);
 for(const q of [{rockMol:0},{gasMol:0},{reactionMolPerWetDay:0}]){const f=last(runCoupled({...sunny,...q},after3));assert.ok(f.window.meltKg>5);assert.equal(f.carbonateMol,0);conservation(f);}
 assert.equal(last(runCoupled({...sunny,sunScale:.77},after3)).window.meltKg,0);
 assert.equal(last(runCoupled({...sunny,sunScale:0},after3)).window.meltKg,0);
});
test('wet years need retention: exports close mass and energy, pre-existing mineral persists after drying',()=>{
 const f=last(runCoupled({...sunny,leakKgPerWetDay:.01,iceLeakAt250K:.00005},[90*Y,100*Y]));conservation(f);
 assert.ok(f.waterColdTrapKg>8);near(f.waterColdTrapKg,f.evaporatedKg+f.sublimedKg,1e-7);
 assert.ok(f.evaporatedKg>0 && f.sublimedKg>0); assert.ok(f.waterReceiverKg<1e-5 && f.carbonateMol>0);
 assert.equal(f.window.carbonateMol,0);
});
test('finite aperture can retain remaining water; disabling pore feedback is matched, never creates matter',()=>{
 const cfg={...sunny,iceLeakAt250K:.00005,leakKgPerWetDay:.0001,reactionMolPerWetDay:.0002};
 const sealed=runCoupled({...cfg,cementSealsOutlet:1},[90*Y,250*Y]),bare=runCoupled({...cfg,cementSealsOutlet:0},[90*Y,250*Y]);
 const s=last(sealed),b=last(bare);conservation(s);conservation(b);
 assert.ok(sealed.firstSealed!==null&&s.sidePoreFilled===1);assert.ok(s.waterReceiverKg>b.waterReceiverKg+.01);
 assert.ok(s.waterColdTrapKg<b.waterColdTrapKg);
});
test('24/48/96 substeps retain dry/thaw classification on both sides, and resolve active-branch throughput',()=>{
 const runs=[24,48,96].map(stepsPerSol=>last(runCoupled({...sunny,stepsPerSol},[3*MY,4*MY])));
 for(const x of runs){assert.ok(x.window.meltKg>0&&x.window.carbonateMol>0);conservation(x);}
 near(runs[2].window.meltKg/runs[1].window.meltKg,1,.04);
 near(runs[2].window.meltKg/runs[0].window.meltKg,1,.12);
 for(const stepsPerSol of [24,96])assert.equal(last(runCoupled({stepsPerSol},[3*MY,4*MY])).window.meltKg,0);
});
test('one observed day = seven physical days: gross cycling and chemical change visible with both snapshots completely frozen',()=>{
 const r=runCoupled(sunny,[700,707,1000,1007]);const report=coupledChange(r.frames[1],r.frames[2]);near(coupledWallDays(7),1,0);
 assert.equal(report.previous.liquidKg,0);assert.equal(report.current.liquidKg,0);assert.ok(report.causes.thermalMeltKg>10&&report.causes.thermalFreezeKg>10);
 assert.ok(report.deltas.carbonateMol>0);near(report.deltas.receiverWaterKg,report.causes.sourceWaterDeliveredKg-report.causes.waterExportedToTrapKg,1e-9);
 near(report.deltas.receiverCO2Mol,report.causes.sourceCO2ToPoreMol-report.causes.fixedCO2Mol,1e-9);assert.equal(report.causes.heaterJ,0);
 assert.equal(coupledChange(r.frames[3],r.frames[4]).causes.thermalMeltKg,0);
 const extra=last(runCoupled(sunny,[700,707,899.123,1007]));near(extra.tempB,last(r).tempB,1e-10);near(extra.carbonateMol,last(r).carbonateMol,1e-12);
 assert.throws(()=>coupledChange(r.frames[2],r.frames[1]));assert.throws(()=>runCoupled({transmission:2},[1]));
});


// Q-00B asks for substeps no longer than 60, 15 and 5 Earth minutes, not one
// twenty-fourth of a sol mislabeled as one hour. Vary only the integration grid.
test('under 60/15/5-minute grids give the same physical branch; finer two converge',()=>{
 const opts=[25,100,300],frames=(transmission)=>opts.map(stepsPerSol=>last(runCoupled({stepsPerSol,transmission},[3*MY,4*MY])));
 const warm=frames(.95),cold=frames(.75);
 opts.forEach((s,i)=>{assert.ok(1440*CLOCK.solDays/s<=[60,15,5][i]);conservation(cold[i]);conservation(warm[i]);assert.equal(cold[i].window.meltKg,0);assert.ok(warm[i].window.meltKg>400);});
 near(warm[2].window.meltKg/warm[1].window.meltKg,1,.005);near(warm[2].window.carbonateMol/warm[1].window.carbonateMol,1,.005);
});

test('historic comparison of different branches is not a causal change; JSON roundtrips and same reruns work',()=>{
 const warm=runCoupled(sunny,[700,707]),cold=runCoupled({},[707]),refined=runCoupled({...sunny,stepsPerSol:96},[707]);
 const b=JSON.parse(JSON.stringify(warm.frames[1])),a=JSON.parse(JSON.stringify(last(runCoupled(sunny,[707]))));
 const delta=coupledChange(b,a);
 assert.equal(delta.interpretation,'changing-mineral-inventory');near(delta.causes.thermalMeltKg,19.4994,.001);
 near(delta.deltas.carbonateMol*100086.9,1.7732,.002);
 for(const other of [last(cold),last(refined),{...a,experimentKey:undefined}])assert.throws(()=>coupledChange(b,other),/same experiment/);
});

test('fractional visits cannot reverse precipitation or gross phase cycles; substep peaks include both endpoints',()=>{
 // This tiny interval used to reverse the mass of newly melted ice: each
 // request integrated an incompatible partial step from the same origin.
 const tiny=runCoupled(sunny,[700.13,700.135]);
 const change=coupledChange(tiny.frames[1],tiny.frames[2]);
 assert.ok(change.causes.thermalMeltKg>0);
 assert.ok(change.readouts.every(x=>x.kind==='interpolated-step'));
 near(change.thermalWetDays,.005,1e-10);
 const intervals=[
   Array.from({length:1201},(_,i)=>700+i*.005),                 // multiple wet/dry diurnal crossings
   [cutoff-1e-6,cutoff,cutoff+1e-6],                           // exact heating shutoff
   Array.from({length:251},(_,i)=>16+i*.005),                  // first flow and precipitation
 ];
 for(const opts of [sunny,{...sunny,leakKgPerWetDay:.01,iceLeakAt250K:.00005},{}]){
   const frames=runCoupled(opts,intervals.flat()).frames;
   for(let i=1;i<frames.length;i++){
     const a=frames[i-1],b=frames[i],d=coupledChange(a,b);
     conservation(b);
     for(const k of Object.keys(b.all))assert.ok(b.all[k]>=a.all[k],k+' reversed at day '+b.days);
     for(const k of ['carbonateMol','silicaMol','waterColdTrapKg','evaporatedKg','sublimedKg'])assert.ok(b[k]>=a[k],k+' reversed');
     for(const k of ['rockMol','sourceHeatRemainingJ','waterSourceKg'])assert.ok(b[k]<=a[k],k+' rose');
     assert.ok(b.window.maxLiquidKg>=Math.max(a.liquidB,b.liquidB));
     assert.ok(b.window.peakK>=Math.max(a.tempB,b.tempB));
     assert.ok(Number.isInteger(b.all.wetSols));
     assert.ok(b.readout.bracketDays[0]<=b.days&&b.days<=b.readout.bracketDays[1]);
     if(b.liquidB>0&&b.liquidB<b.waterReceiverKg)assert.equal(b.tempB,273.15);
     assert.ok(d.thermalWetDays>=0&&d.thermalWetDays<=b.days-a.days+1e-9);
     near(d.deltas.receiverWaterKg,d.causes.sourceWaterDeliveredKg-d.causes.waterExportedToTrapKg,1e-9);
     near(d.deltas.receiverCO2Mol,d.causes.sourceCO2ToPoreMol-d.causes.fixedCO2Mol,1e-9);
     for(const [stat,reported] of [['meltKg','thermalMeltKg'],['freezeKg','thermalFreezeKg'],['flowKg','sourceWaterDeliveredKg']])assert.equal(b.window[stat],d.causes[reported]);
     near(b.window.carbonateMol,d.deltas.carbonateMol,1e-12);
   }
 }
});

test('same canonical trajectory under sparse, dense, and single-visit fractional requests, including a sub-nanoday',()=>{
 const times=[1e-12,16.6538,16.65399,16.654,cutoff-1e-6,cutoff,cutoff+1e-6,700.13,700.135,707,1007];
 const dense=runCoupled(sunny,[...times,...Array.from({length:200},(_,i)=>700+i*.005)]);
 const sparse=runCoupled(sunny,times);
 const state=({window,...rest})=>rest;
 for(const t of times){
   const f=dense.frames.find(x=>x.days===t),s=sparse.frames.find(x=>x.days===t),one=runCoupled(sunny,[t]);
   assert.deepEqual(state(f),state(s));
   assert.deepEqual(state(f),state(last(one)));
   for(const name of ['firstFlow','firstWet','firstRefreeze','firstMineral','firstHalfRock','firstSealed'])
     assert.ok(one[name]===null||one[name]<=t);
 }
 const merged=coupledChange(sparse.frames.at(-4),last(sparse));
 let sum=0;for(let i=sparse.frames.length-3;i<sparse.frames.length;i++)sum+=coupledChange(sparse.frames[i-1],sparse.frames[i]).causes.thermalMeltKg;
 near(sum,merged.causes.thermalMeltKg,1e-9);
 const t=700.13;
 const node=runCoupled(sunny,[t]).frames.at(-1),slightlyLater=runCoupled(sunny,[t,t+1e-10]).frames;
 assert.deepEqual(state(node),state(slightlyLater[1]));assert.ok(coupledChange(slightlyLater[1],slightlyLater[2]).causes.thermalMeltKg>=0);
});
