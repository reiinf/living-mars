import assert from 'node:assert/strict';import {createDegas,legacyTransfer,geometryBounds,ambientExit,AREA,KG_PER_MBAR,CRATER_AREA,RS,G,DAY} from './degas.mjs';import {makeFixture,expectedWorldHash} from './replay.mjs';
const f=await makeFixture(process.argv[2]);try{
 const trials=[['VIII',null,1,1],['no-impact',null,0,0],['heat-only',null,1,0]];
 // Uncalibrated sensitivity axes. Some deliberately extreme abstract conductances
 // falsify the simple porous-flow regime; not assigned geographically.
 for(const P of [1e5,1e6,2e6])for(const C of [1e-10,1e-7,1e-4,1e-2])trials.push([`P${P/1e5}bar-C${C}`,createDegas({pressurePa:P,conductanceM3:C}),1,1]);
 trials.push(['P10bar-C0.01-rise20km',createDegas({pressurePa:1e6,conductanceM3:.01,riseM:20000}),1,1]);
 trials.push(['literal198mbar-extreme',createDegas({pressurePa:19800,conductanceM3:10}),1,1]);
 const days=[0,1,42,67,70,100,365,687,1585,3652,36525],n=36525,refs=f.reference(),keys=['co2','n2','ar','o2','co','other'],names=['Mariner','Hellas','Olympus'];
 let genesis;
 const results={},baseVectors=[],replayStats={};
 for(const [id,operator,heat,volatiles] of trials){
  const summary={params:operator?.params??null,heat,volatiles,frames:{},firstPositiveLiquidDay:{},lastPositiveLiquidDay:{},firstExposureDay:{},
   heatSpentDegreeEq:0,maxSpeciesErrorMbarEq:0,firstReleaseKgS:null,totalReleasedMbarEq:0,maxReleaseKgS:0,maxDryPressureMbar:0,
   maxTempC:-1e9,maxRelativeDevFromInertAtmosphere:0,maxMassErrorMbarEq:0,maxLocalWaterErrorKgM2:0,
   maxCalculatedOpeningMachAtCrater:null,boundaryNeverOvershot:true,minimumDeepGasMbarEq:Infinity,lifetimeModelYears:null};
  const w=f.world({trial:operator?.step,heat,volatiles});
  let prev=null,prevDeep=null;
  for(const s of w.ticks(n)){
   const d=s.day,g=s.gasState;let S=Object.fromEntries(keys.map(k=>[k,g.air[k]+g.deep[k]+g.escaped[k]+g.bound[k]]));const H=s.geology.heat,D=Object.values(g.deep).reduce((a,b)=>a+b,0);
   const W=s.sites.map(c=>c.column.ice+c.column.liquid+c.column.vapor),vector={day:d,Pmbar:s.pressure,Tc:s.temp,deepMbarEq:D,heatRemainingDegreeEq:H,qCo2MbarEq:g.air.co2,qO2MbarEq:g.air.o2,pO2Mbar:s.oxygenMbar,water:s.sites.map(c=>({liquidKgM2:c.column.liquid,exposed:c.water}))};
   if(d===0&&!genesis)genesis={S,W,heat:H,deep:D};if(d===0){assert.deepEqual(S,genesis.S);assert.deepEqual(W,genesis.W);assert.equal(H,genesis.heat);assert.equal(D,genesis.deep);}
   if(id==='VIII')baseVectors.push(vector);
   summary.maxSpeciesErrorMbarEq=Math.max(summary.maxSpeciesErrorMbarEq,...keys.map(k=>Math.abs(S[k]-genesis.S[k])));
   summary.maxMassErrorMbarEq=Math.max(summary.maxMassErrorMbarEq,Math.abs(keys.reduce((a,k)=>a+S[k]-genesis.S[k],0)));
   summary.maxLocalWaterErrorKgM2=Math.max(summary.maxLocalWaterErrorKgM2,...W.map((v,k)=>Math.abs(v-genesis.W[k])));
   assert.equal(g.deep.o2,0);assert.equal(g.escaped.o2,0);assert(!s.sites.some(c=>c.life||c.complexity||c.settled));
   if(prev){
    const rel=keys.reduce((a,k)=>a+prevDeep[k]-g.deep[k],0),rate=rel*KG_PER_MBAR/DAY;
    if(d===1)summary.firstReleaseKgS=rate;
    summary.maxReleaseKgS=Math.max(summary.maxReleaseKgS,rate);
    assert(D<=prev.deepMbarEq+1e-11&&H<=prev.heatRemainingDegreeEq+1e-10);
    if(operator){
      const ctx={oldPressure:prev.Pmbar,deepTotal:prev.deepMbarEq,initialGasMbarEq:f.spec.geology.gasMbarEq,volatiles};
      const opening=operator.openingRateKgS(ctx);
      if(prev.Pmbar>0)summary.maxCalculatedOpeningMachAtCrater=Math.max(summary.maxCalculatedOpeningMachAtCrater??0,ambientExit({rateKgS:opening,pressurePa:prev.Pmbar*100,tempK:operator.params.tempK}).machRequired);
      // The pore-fluid substep cannot release past pressure parity; subsequent
      // sinks modify atmosphere. Check the transfer, NOT the post-sink gas pressure.
      const k=operator.params.pressurePa/f.spec.geology.gasMbarEq*operator.hydroFactor,expected=Math.min(prev.deepMbarEq,Math.max(0,(k*prev.deepMbarEq-100*operator.params.backFactor*prev.Pmbar)/(k+100*operator.params.backFactor)));
      if(rel>expected+1e-10)summary.boundaryNeverOvershot=false;
    }
   }
   for(let i=0;i<3;i++){const c=s.sites[i],name=names[i];if(c.column.liquid>=1e-6){summary.firstPositiveLiquidDay[name]??=d;summary.lastPositiveLiquidDay[name]=d;}
     if(c.water>0)summary.firstExposureDay[name]??=d;}
   summary.totalReleasedMbarEq=genesis.deep-D;summary.heatSpentDegreeEq=genesis.heat-H;
   summary.maxDryPressureMbar=Math.max(summary.maxDryPressureMbar,s.pressure);
   summary.maxTempC=Math.max(summary.maxTempC,s.temp);
   summary.minimumDeepGasMbarEq=Math.min(summary.minimumDeepGasMbarEq,D);
   if(summary.lifetimeModelYears===null&&H===0)summary.lifetimeModelYears=d/365.25;
   if(days.includes(d)){summary.frames[d]=vector;
    if(id==='VIII'&&d<=1585){
     const x=refs.sample(w.epoch+d*DAY*1000);assert.equal(x.pressure,s.pressure);assert.equal(x.temp,s.temp);assert.deepEqual(x.atmosphere.state,g);
    }
   }
   prev=vector;prevDeep=g.deep;
  }
  assert(summary.maxSpeciesErrorMbarEq<1e-8&&summary.maxMassErrorMbarEq<1e-8&&summary.maxLocalWaterErrorKgM2<1e-9&&summary.boundaryNeverOvershot);
  results[id]=summary;
 }
 const M=genesis.deep*KG_PER_MBAR,required=results.VIII.firstReleaseKgS,Pback=6.36*100;
 const inverse=[];
 for(const pressurePa of [19800,1e5,1e6,2e6]){
  const o=createDegas({pressurePa,conductanceM3:1});const ctx={oldPressure:6.36,deepTotal:genesis.deep,initialGasMbarEq:genesis.deep};
  const C=required/o.openingRateKgS(ctx);const v=geometryBounds({massKg:M,pressurePa});
  const kAtDepth=[100,1000,20000].map(L=>({L,permeabilityNeededM2:C*L/CRATER_AREA}));
  // If flow is supplied across a 12-km projected mouth at ambient pressure.
  inverse.push({pressurePa,requiredConductanceM3:C,geometry:v,kAtDepth});
 }
 console.log(JSON.stringify({reference:'07918cf526273149ae6f79199d6674e51861ac09',worldHash:expectedWorldHash,
  units:{daySeconds:DAY,mbarMassKg:KG_PER_MBAR,planetAreaM2:AREA,fictionalCraterAreaM2:CRATER_AREA,mixtureSpecificGasConstant:RS},
  genesis,requiredInitialVIIIReleaseKgS:required,inverse,openingAmbientExitRequired:ambientExit({rateKgS:required,pressurePa:Pback}),
  distinction:'260 mbar-equivalent weight from stock; T=300K, viscosity=15 micro-Pa s and chosen conductances are independent conditional scenarios, not measurements. Weakly compressible composition, single gas phase. No coupling of gas energy to independent 600 degree-eq heat.',
  results},null,2));
}finally{f.close();}

