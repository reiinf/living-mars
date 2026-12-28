// Q11 independent dimensional / boundary tests. Not a new world predictor.
// External source constants and frozen hashes are documented in README.md.
import {readFileSync as read,existsSync} from "node:fs";
import {createHash} from "node:crypto";
import {fileURLToPath,pathToFileURL} from "node:url";
import {resolve,dirname,join} from "node:path";
const here=dirname(fileURLToPath(import.meta.url));
export const g=3.71,R=3389500,A=4*Math.PI*R**2,k=100/g,day=86400,year=687,kgMbar=k*A;
const finite=x=>Number.isFinite(x);
const sum=x=>Object.values(x).reduce((a,b)=>a+b,0);
const snap=x=>JSON.parse(JSON.stringify(x));
export function rootPath(){
 if(process.env.MARS_ROOT)return resolve(process.env.MARS_ROOT);
 for(const p of [join(here,'../frozen-v8'),join(here,'../../frozen-v8'),join(here,'../mars-q11-release/docs/research/frozen-v8')]){
 if(existsSync(join(p,'sha256.json')))return resolve(p);
 }
 throw Error('Frozen V8 not found; set MARS_ROOT');
}
// Check all frozen climate files; no accidental active or VII inputs.
const SHA='8b0f7ed92293e302c4043274cfc7cd7d2d667757f5d4dbbe24f16b58eb96214b';
const hash=p=>createHash('sha256').update(read(p)).digest('hex');
export async function frozen(root){
 root=resolve(root);
 const expected=JSON.parse(read(join(here,'frozen-v8-sha256.json')));
 if(hash(join(root,'data/world.json'))!==SHA)throw Error('wrong baseline');
 for(const [p,h] of Object.entries(expected))if(hash(join(root,p))!==h)throw Error('wrong frozen '+p);
 const spec=JSON.parse(read(join(root,'data/world.json')));
 if(spec.historyRevision!=='co2-dry-reference-genesis-v1')throw Error('wrong revision');
 const {createWorld,DAY}=await import(pathToFileURL(join(root,'src/world.js')));
 const {stepAtmosphere,openAtmosphere,diagnoseAtmosphere}=await import(pathToFileURL(join(root,'src/atmosphere.js')));
 return {spec,createWorld,DAY,stepAtmosphere,openAtmosphere,diagnoseAtmosphere};
}
const range=(min,max)=>({min,max});
export function scales({sourceQ=1.219582902234,cp=800}={}){
 const Klo=1e5,Khi=1e6,Kmid=3.7e5,D0=.015,Cg=1.3e6,Tref=210;
 const atmosphere=[6.36,72.43272,198].map(P=>{
  const C=k*P*cp,D=D0*P/6.36,
   DfromK=Kmid*C/R**2,betaP=100*P*1.3e-4;
  return {P_mbar:P,airColumn_kgm2:k*P,C_atm_Jm2K:C,C_toSeasonalGround:C/Cg,
   D_fromEddy_K37e4:DfromK,D_fromEddySensitivity:range(Klo*C/R**2,Khi*C/R**2),
   D_oldLinear:D,eddyK_impliedByOldD_m2s:R**2*D/C,
   l1eFoldDaysAir:C/(2*D)/day,l1AirPlusGroundDays:(C+Cg)/(2*D)/day,
   localPolarFluxCoefficientGierasch:betaP};
 });
 const cAtm=atmosphere[0].C_atm_Jm2K,deltaM=k*sourceQ,Cn=cAtm+cp*deltaM;
 // E relative to 210 K; gas from reservoir already carries enthalpy in the chosen reference.
 const inlet=[160,210,260].map(Tsrc=>{
  const hSrc=deltaM*cp*(Tsrc-Tref);
  return {sourceT_K:Tsrc,airTempAfterMixK:Tref+hSrc/Cn,airAndGroundAfterMixK:Tref+hSrc/(Cn+Cg),
    sensibleBoundary_Jm2:hSrc,sensibleBoundary_Wm2:hSrc/day,
    globalSensibleBoundary_J:hSrc*A,ifIgnoredEnergyResidual_Jm2:hSrc};
 });
 const observedCO2N=3.5e15,observedCO2S=6.6e15,Lat=590000;
 return {note:'Sensitivity at fixed cp, not measured Q11; sensible ground 1.3 MJ m-2 K-1 seasonal parameter. Do not equate Gierasch cap flux and zonal D.',
  cp,atmosphere,sensibleInlet:{sourceQ_mbarEq:sourceQ,sourceMassKgM2:deltaM,inlet},
  annualSolar:{modernEccentricity:.0934,modernAbsorbedWm2:586.2*.76/(4*Math.sqrt(1-.0934**2)),
   modernOLRMeasuredWm2:111.7,uncertaintyWm2:2.4,worldCircularAbsorbedWm2:586.2*.75/4},
  capBudgetPerGlobalM2:{northPeakMass_kg:observedCO2N,southPeakMass_kg:observedCO2S,
   northWeightMbar:observedCO2N/kgMbar,southWeightMbar:observedCO2S/kgMbar,
   northLatentJm2:observedCO2N*Lat/A,southLatentJm2:observedCO2S*Lat/A,
   northMeanWm2_171days:observedCO2N*Lat/A/(171*day),southMeanWm2_171days:observedCO2S*Lat/A/(171*day),
   observedModelNetLatentAmplitudeWm2:[1,2]},
  waterScale:{north100umKgM2:.1,south50umKgM2:.05,mean10umKgM2:.01,globalOpticalEquivalent10um_kg:.01*A,
   annualMassEquivWaterIceKm3_kg:[917e9,2*917e9],waterAdvectiveEnergyAt10umOver30days_Wm2:.01*2.834e6/(30*day)}};
}
// Independent exact enthalpy transport pair, mass fraction / donor cap.
// All units are per cell mass and total energy (J), never kg/m² times wrong area.
export function pair({m=[3,8],area=[2,11],C=[10000,30000],T=[250,170],dMass=2,cf=1850,L=2.834e6,Tref=210}={}){
 const b=C.map((c,i)=>c+cf*m[i]),before=b.map((ci,i)=>ci*(T[i]-Tref)+L*m[i]);
 if(dMass<0||dMass>m[0])throw Error('negative donor');
 const E=dMass*(L+cf*(T[0]-Tref));
 const newMass=[m[0]-dMass,m[1]+dMass],after=[before[0]-E,before[1]+E],
   newC=C.map((c,i)=>c+cf*newMass[i]),newT=after.map((e,i)=>Tref+(e-L*newMass[i])/newC[i]);
 return {m,newMass,area,T,newT,before,after,exportedJ:E,totalMassResidual:sum(newMass)-sum(m),
  totalEnergyResidualJ:sum(after)-sum(before),localKgM2:newMass.map((v,i)=>v/area[i])};
}
// Rival phases in one control volume; reversibility positive/negative latent with no boundary.
export function phaseBudget({heatJ=1e6,cap={co2:3,h2o:1}}={}){
 const L={co2:590000,h2o:2834000},single={},rows=[];
 for(const a of ['co2','h2o']){
  single[a]=Math.min(cap[a],heatJ/L[a]);
  const b=a==='co2'?'h2o':'co2',req=single[a],left=heatJ-req*L[a],
   moved={[a]:req,[b]:Math.min(cap[b],Math.max(0,left)/L[b])},
   latentJ=moved[a]*L[a]+moved[b]*L[b],unused=heatJ-latentJ;
  rows.push({order:[a,b],movedKg:moved,remainingKg:{co2:cap.co2-moved.co2,h2o:cap.h2o-moved.h2o},
   latentJ,unusedJ:unused,reverseCondensesKg:moved,returnedJ:latentJ,closedReversalResidualJ:latentJ+unused-heatJ});
 }
 return {heatJ,independentBothWouldUseJ:single.co2*L.co2+single.h2o*L.h2o,independentSingleMaximaKg:single,rows,
 constraint:'No prediction of allocation priority. With real phase competition, saturation and energy solve together.'};
}
// Seasonal prescribed caps isolate mechanical feedback, not forecast.
// Use exact frozen VIII source operator, disable unrelated sinks so upper bound is analytic.
export async function valve(model,{years=100,amplitude=1,remaining=68.354,mode='actual'}={}){
 if(!['actual','closed','control','isothermal'].includes(mode)||!finite(amplitude)||amplitude<0||!finite(remaining)||remaining<0)throw Error('bad setup');
 const {stepAtmosphere,openAtmosphere}=model;
 const initial=260, q0=198, initialDeep=remaining;
 let s=openAtmosphere(q0,0,initialDeep),caps=0,release=0,latent=0,peakP=q0,minP=q0,
  maxResidual=0,maxSpecies=0,maxEnergy=0,perYearRelease=[],yearRelease=0,lastYear={min:Infinity,max:-Infinity};
 const ledger0=Object.fromEntries(Object.keys(s.air).map(key=>[key,s.air[key]+s.deep[key]]));
 // bookkeeping control "air+caps" is explicitly NOT actual pressure at a vent.
 for(let d=0;d<year*years;d++){
 const newCap=amplitude*(1-Math.cos(2*Math.PI*(d+1)/year))/2,dm=newCap-caps;
 const oldCap=caps,airCo2=s.air.co2-dm;
 if(airCo2<0)throw Error('negative CO2');
 s.air.co2=airCo2;caps=newCap;
 const latentStep=dm*kgMbar*590000/A;
 latent+=latentStep;
 maxEnergy=Math.max(maxEnergy,Math.abs(latent-caps*kgMbar*590000/A));
 const p=sum(s.air),remainingDeep=sum(s.deep),effectiveSource=mode==='isothermal'?198*remainingDeep/initialDeep:198;
 const qDesired=mode==='closed'?0:Math.min(remainingDeep,Math.max(0,effectiveSource-p-(mode==='control'?caps:0))*.007*Math.sqrt(remainingDeep/initial));
 // exact source law if actual. Other branch gates explicit; no negative "recharge".
 const factor=p===198||qDesired===0?0:qDesired/(Math.max(0,198-p)*.007*Math.sqrt(remainingDeep/initial));
 const r=stepAtmosphere(s,{tempC:-55,weather:1,volatiles:factor,initialGasMbarEq:initial,oxygenOxidationFraction:0,escapeFraction:0});
 s=r.state;release+=r.degassedMbarEq;yearRelease+=r.degassedMbarEq;
 let p1=sum(s.air);peakP=Math.max(peakP,p1);minP=Math.min(minP,p1);
 if(d>=year*(years-1)){lastYear.min=Math.min(lastYear.min,p1);lastYear.max=Math.max(lastYear.max,p1);}
 maxResidual=Math.max(maxResidual,Math.abs(sum(s.air)+sum(s.deep)+caps-q0-initialDeep));
 for(const k of Object.keys(s.air))maxSpecies=Math.max(maxSpecies,Math.abs(s.air[k]+s.deep[k]+(k==='co2'?caps:0)-ledger0[k]));
 if(d%year===year-1){perYearRelease.push(yearRelease);yearRelease=0;}
 }
 return {method:mode,years,amplitudeMbar:amplitude,initialAirMbar:q0,initialDeepMbar:initialDeep,
  finalAirMbar:sum(s.air),finalCapsMbar:caps,finalDeepMbar:sum(s.deep),totalReleaseMbar:release,
  firstYearRelease:perYearRelease[0],lastYearRelease:perYearRelease.at(-1),lastYear,
  peakP,minP,maxResidualMbarEq:maxResidual,maxSpeciesResidualMbarEq:maxSpecies,
  prescribedCapLatentClosureJm2:maxEnergy,analyticUpperIfConstantSourceMbar:Math.min(amplitude,remaining),fate:'conditional prescribed cap, not phase or vent prediction'};
}
export async function run(root=rootPath()){
 const m=await frozen(root),w=m.createWorld(m.spec),w0=m.createWorld({...m.spec,chapters:m.spec.chapters.map(x=>({...x,heat:0,volatiles:0}))});
 function frame(x,d){
   const f=x.sample(Date.parse(m.spec.epoch)+d*m.DAY);
   return {d,temperatureC:f.temp,pressureMbar:f.pressure,geology:f.geology};
 }
 const baselines=[0,1,67,180,1585,6870].map(d=>({withImpulse:frame(w,d),withoutImpulse:frame(w0,d)}));
 const v=await Promise.all(['actual','closed','control','isothermal'].map(mode=>valve(m,{mode})));
 return {schema:1,sourceCommit:"07918cf526273149ae6f79199d6674e51861ac09",worldSHA:SHA,
 baselines,scales:scales({sourceQ:m.spec.geology.gasMbarEq-baselines[1].withImpulse.geology.gas}),transportPair:pair(),phaseBudget:phaseBudget(),valve:v};
}
if(process.argv[1]&&resolve(process.argv[1])===fileURLToPath(import.meta.url))console.log(JSON.stringify(await run(process.argv[2]||rootPath()),null,2));

