import {K,run,competingSublimation} from './energy.mjs';
const cases={
  exposed:{},
  sealed:{accessible:0},
  halfExposed:{accessible:.5},
  dry:{waterKg:0},
  noExchange:{exchangeMps:0},
  coldDarker:{highA:.25},
  frosty:{albedoFeedback:.15},
  airborneDust:{t:.48,r:.22,ir:.52},
  noSeasons:{seasons:false},
  calm:{exchangeMps:.001,h:.25},
  sameBulkAirMoreMass:{pDryPa:19800},
  noTerrain:{horizonDeg:0,peerView:0},
  bright:{highA:.67},
  seasonalMidlat:{latitude:32},
  polarRejected:{latitude:70}
};
function row(r){
 const x=r.summary,total=(l)=>l[0]+l[1];
 return {fromDay:r.fromSeconds/86400,toDay:r.endSeconds/86400,meanSurfaceAbsWm2:x.surfaceSW.map(j=>j/r.seconds),TminK:x.min,TmaxK:x.max,grossReturnG:total(x.grossSub)*1e3,grossDepositG:total(x.grossDep)*1e3,
  icePeakG:x.peakIce.map(v=>v*1e3),liqMaxG:x.liqMax*1e3,netIceEndG:total(r.iceEnd)*1e3,
  vaporEndG:r.vaporEnd*1e3,protectedG:r.protectedIceKg*1e3,pH2O_Pa:[x.minPa,x.peakPa],
  netEnergyResidualJ:r.energyResidualJ,maxEnergyResidualJ:r.maxEnergyErrorJ,maxWaterResidualKg:r.maxWaterErrorKg,
  maxSWResidualWm2:r.maxShortwaveErrorWm2,minCO2marginK:r.minCo2MarginK,meanWm2:r.timeMeanWm2,
  absoluteNetStorageChangeJ:r.energyDeltaJ,externalNetJ:r.externalJ};
}
const result={description:'3rd Mars year; no current-world prediction; two 1 m² patches; no geological heat; step 600 s unless specified',
 cases:{},sensitivity:{},seasonDurationsEarthDays:[],allocation:competingSublimation(1e6,10,10,1,1)};
for(const [id,c] of Object.entries(cases)){
 try{result.cases[id]=row(run(c));}catch(e){if(id!=='polarRejected')throw e;result.cases[id]={notApplicable:e.message};}
}
for(const v of [1200,600,300,150])result.sensitivity[v]=row(run({}, {step:v}));
for(const year of [1,2,3,7,10])result['year'+year]=row(run({}, {years:year,warmup:year-1}));
for(const id of ['exposed','airborneDust'])result[id+'AtDustSeason']=row(run(cases[id],{years:2.55,warmup:2.5}));
function phaseDays(lsDeg){
 const f=(lsDeg-K.lsPeri)*Math.PI/180;
 const E=2*Math.atan2(Math.sqrt(1-K.e)*Math.sin(f/2),Math.sqrt(1+K.e)*Math.cos(f/2));return (E-K.e*Math.sin(E))*K.my/(2*Math.PI*86400);
}
for(let q=1;q<=4;q++){const d=phaseDays(q*90)-phaseDays((q-1)*90);result.seasonDurationsEarthDays.push((d+K.my/86400)%(K.my/86400));}
result.globalAnnualSW={normalPeri:K.s0/(1-K.e)**2,normalAp:K.s0/(1+K.e)**2,meanTOA:K.s0/4/Math.sqrt(1-K.e*K.e)};
console.log(JSON.stringify(result,null,2));
