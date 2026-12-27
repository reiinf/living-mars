import {makeFixture,COMMIT,SHA} from './replay.mjs';
import {K,marsM2,apertureM2,kgM2PerMbarEq,feOPerO2,impingementKgM2S,constantLegacyFraction,exposedCrater} from './oxygen.mjs';
import assert from 'node:assert/strict';
const f=await makeFixture(process.argv[2]);try{
 const n=36525,at=[0,1,44,65,70,75,90,120,180,365,687,1400,3652,36525],keys=['co2','n2','ar','o2','co','other'];
 const tests=[
  ['VII',null],['decoupled-legacy-015',constantLegacyFraction(.015)],['decoupled-legacy-006',constantLegacyFraction(.006)],
  ['no-mineral-sink',constantLegacyFraction(0)],['crater-contacts-ceiling',exposedCrater()],
  ['crater-probability-0.01',exposedCrater(.01)],['crater-finite-450-kg-FeOeq-per-m2',exposedCrater(1,450)]];
 const trajectories={},base=[],publicReference=f.untouched(),events={};let genesis,day1;
 for(const [name,tr] of tests){
  const summary={frames:{},maxAbsDeltaFromVII:{},maxSpeciesClosureMbarEq:0,maxO2ClosureMbarEq:0,
     maxGlobalMassClosureMbarEq:0,maxStartingLocalWaterClosureKgM2:0,
     firstLiquid:[null,null,null],firstExposedMg:[null,null,null],firstOpen2p5:[null,null,null],lastLiquid:[null,null,null],oxygenHalfByMassDay:null,firstDifferenceDay:null,life:false,ejectedO2MbarEq:0};
  const src=f.world(tr),iters=src.ticks(n);
  for(const s of iters){
   const {day,gasState:g}=s;
   const a=g.air.o2,b=g.bound.o2, partial=s.oxygenMbar,gs=[g.air,g.deep,g.bound,g.escaped],
    L=Object.fromEntries(keys.map(k=>[k,gs.reduce((t,v)=>t+v[k],0)]));
   const water=s.sites.map(z=>z.column.ice+z.column.liquid+z.column.vapor),Vs=s.sites.map(z=>z.water);
   const vector={oxygenMbar:partial,qO2MbarEq:a,boundMbarEq:b,totalPMbar:s.pressure,tempC:s.temp,gasDeepMbarEq:s.geology.gas,hellasLiquidKgM2:s.sites[1].column.liquid};
   if(day===0&&!genesis)genesis={L,water,vector};if(name==='VII' && day===1)day1=vector;
   if(name==='VII')base.push(vector);
   summary.maxO2ClosureMbarEq=Math.max(summary.maxO2ClosureMbarEq,Math.abs(L.o2-genesis.L.o2));
   for(const k of keys)summary.maxSpeciesClosureMbarEq=Math.max(summary.maxSpeciesClosureMbarEq,Math.abs(L[k]-genesis.L[k]));
   summary.maxGlobalMassClosureMbarEq=Math.max(summary.maxGlobalMassClosureMbarEq,Math.abs(Object.values(L).reduce((a,b)=>a+b,0)-Object.values(genesis.L).reduce((a,b)=>a+b,0)));
   water.forEach((v,i)=>summary.maxStartingLocalWaterClosureKgM2=Math.max(summary.maxStartingLocalWaterClosureKgM2,Math.abs(v-genesis.water[i])));
   Object.entries(vector).forEach(([k,v])=>{
    const d=v-base[day][k];if(Math.abs(d)>Math.abs(summary.maxAbsDeltaFromVII[k]?.signed??0))summary.maxAbsDeltaFromVII[k]={signed:d,day};
   });
   if(summary.firstDifferenceDay===null&&a!==base[day].qO2MbarEq)summary.firstDifferenceDay=day;
   if(summary.oxygenHalfByMassDay===null&&a<=.5*genesis.L.o2)summary.oxygenHalfByMassDay=day;
   summary.life ||=s.sites.some(z=>z.life!==0||z.complexity!==0||z.settled);
   summary.ejectedO2MbarEq=Math.max(summary.ejectedO2MbarEq,g.escaped.o2);
   assert.equal(g.deep.o2,0);assert(a>=0&&b>=0&&b<=K.capacityMbarEq);
   for(const [i,id] of ['valles','hellas','olympus'].entries()){
    const liquid=s.sites[i].column.liquid; if(liquid>=1e-6){summary.firstLiquid[i]??=day;summary.lastLiquid[i]=day;}
    if(liquid-f.hydro[id].poreRetentionKgM2>=1e-6)summary.firstExposedMg[i]??=day;
    if(Vs[i]>=.025)summary.firstOpen2p5[i]??=day;
   }
   if(at.includes(day)){
    summary.frames[day]=vector;
    if(name==='VII'&&day<=687){const v=publicReference.sample(src.epoch+day*86400000);
     assert.equal(v.temp,s.temp);assert.equal(v.pressure,s.pressure);assert.equal(v.oxygenMbar,s.oxygenMbar);
     for(const r of ['air','deep','bound','escaped'])assert.deepEqual(v.atmosphere.state[r],g[r]);
    }
   }
  }
  assert(!summary.life&&summary.ejectedO2MbarEq===0);assert(summary.maxO2ClosureMbarEq<1e-12&&summary.maxSpeciesClosureMbarEq<1e-9&&summary.maxGlobalMassClosureMbarEq<1e-9&&summary.maxStartingLocalWaterClosureKgM2<1e-9);
  trajectories[name]=summary;
 }
 const M=genesis.L.o2*kgM2PerMbarEq,p=genesis.vector.oxygenMbar*100,J=impingementKgM2S(p,genesis.vector.tempC+273.15)*86400,fA=apertureM2/marsM2,nominal=.015*M;
 const bounds={planetM2:marsM2,craterM2:apertureM2,siteFractionMax:3/marsM2,footprintFraction:fA,
  initialO2KgM2:M,initialO2Kg:M*marsM2,initialO2PartialPa:p,pinnedCapacityO2KgM2:.02*kgM2PerMbarEq,
  FeOequivToFullyUseCapKgM2:.02*kgM2PerMbarEq*feOPerO2,FeOequivToUseInitialO2KgM2:M*feOPerO2,
  dryControlReferenceKgM2Day:nominal,grossIntoApertureKgM2DayProjected:J,
  grossIntoApertureKgM2DayPlanet:J*fA,oldToOneApertureGross:nominal/(J*fA),
  minPerfectlyActiveKm2:nominal*marsM2/J/1e6,minPerfectlyActiveDiameterKm:2*Math.sqrt(nominal*marsM2/J/Math.PI)/1e3,
  requiredFeOequivKgPerCraterM2:M*feOPerO2/fA,depthMIfDensity3000And15PctFeO:M*feOPerO2/fA/450,
  oneIllustrativeMeterCapacityFractionOfInitialO2:450*fA/feOPerO2/M,
  boundsNotPlanetEstimate:true};
 console.log(JSON.stringify({referenceCommit:COMMIT,hashes:SHA,scenarioStep:'model Earth days (86400 s); 36525 days = 100 Julian Earth years',bounds,trajectories},null,2));
}finally{f.close();}

