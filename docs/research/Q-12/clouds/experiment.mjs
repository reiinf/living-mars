import {writeFileSync} from 'node:fs';
import {species,R,G,SIG,SOL,parcel,phaseEnergy,pPartial,internalEnergy,cloudMassForTau,tauForMass,waterOptics,settleTime,sediment,compare} from './cloud.mjs';
const m=(id,p,H,T)=>p*H*species[id].M/(R*T),tauCO2=.19,rC=46e-6,
 massH=tau=>cloudMassForTau('h2o',4e-6,tau,2.5),massC=tau=>cloudMassForTau('co2',rC,tau,2.55);
const tropical=parcel({H:5000,T:180,otherKg:.6,vapor:{co2:m('co2',100,5000,180),h2o:.002}});
const polar=parcel({H:5000,T:140,otherKg:1.6,vapor:{co2:m('co2',200,5000,140),h2o:.00005}});
const warm=parcel({H:5000,T:205,otherKg:.6,vapor:{co2:m('co2',100,5000,205),h2o:.002}});
const phases={};
for(const [id,s] of Object.entries({warm,tropical,polar})){
 phases[id]={opening:s,cases:{}};
 for(const [k,q,nuclei] of [['zero',0,true],['heatOneHour',3600,true],['coolOneHour',-3600,true],['coolTenHours',-36000,true],['noNuclei',0,false]]){
  const r=phaseEnergy(s,q,{nuclei:{h2o:nuclei,co2:nuclei}}),u=r.state;
  const times=Object.fromEntries(['h2o','co2'].map(k=>[k,settleTime(k,k==='h2o'?4e-6:rC,u.H,u.T,pPartial(u,'co2')).timeSec]));
  const fall=sediment(u,3600,times),reheat=phaseEnergy(u,36000);
  phases[id].cases[k]={...r,tauVis:{water:tauForMass('h2o',4e-6,u.cloud.h2o,2.5),co2:tauForMass('co2',rC,u.cloud.co2,2.55)},
    oneHourSediment:{mass:fall.fall,thermalJ:fall.thermalJ,energyResidual:fall.energyResidual,times},reheat36kJ:reheat};
 }
}
const massBudgets={water:[.1,.5,1].map(t=>({tauVis:t,iceKgM2:massH(t),fractionOfQ10InitialVapor:massH(t)/.01,
  latentJ:massH(t)*species.h2o.L,settle5kmAt100Pa: settleTime('h2o',4e-6,5000,180,100)})),
 co2:[.04,.19,.34].map(t=>({tauVis:t,iceKgM2:massC(t),massEquivalentPa:massC(t)*G,latentJ:massC(t)*species.co2.L,
   settling5kmAt200Pa: settleTime('co2',rC,5000,140,200),
   latentMaintenanceWm2:massC(t)*species.co2.L/settleTime('co2',rC,5000,140,200).timeSec}))};
const water=[];
for(const tau of [.1,.5,1]){
 const opt=waterOptics(massH(tau));
 for(const b of [
   {id:'night-low-cloud',Ts:180,Tc:190,SW:0,downLW:20},{id:'night-cold-cloud',Ts:180,Tc:165,SW:0,downLW:20},
   {id:'night-no-background',Ts:180,Tc:180,SW:0,downLW:0},
   {id:'day',Ts:245,Tc:180,SW:400,downLW:10}
 ]){
  const {id,...x}=b;
  for(const [branch,lw] of [['greyAbsOnly',{tau:opt.irAbsTau,ssa:0,g:0}],['greyExtScat',opt.lw]]){
   const f=compare({...x,albedo:.23,eps:.96,sw:opt.sw,lw});
   water.push({id,tau,branch,...x,optics:{sw:opt.sw,lw},...f});
  }
 }
}
const co2=[];
for(const tau of [.04,.19,.34])for(const Tc of [128,138,145])
 for(const b of [{id:'absOnly',ssa:0,g:0},{id:'scatterForward',ssa:1,g:.8},{id:'scatterIso',ssa:1,g:0},{id:'mixed',ssa:.8,g:.8}]){
  // IR extinction ratio .9 = MCS channel-range proxy, not measured broadband.
  const x={Ts:142,Tc,SW:0,downLW:4,eps:.85,albedo:.6,sw:{tau,ssa:.999,g:.8},lw:{tau:tau*.9,ssa:b.ssa,g:b.g}};
  co2.push({tau,branch:b.id,...x,...compare(x)});
 }
const result={schema:'q12-cloud-conservative-lab-v1',notes:'No canonical atmosphere feedback. Isolated fixed parcel with nuclei/capacity hypotheses; one slab optical sensitivity not spectrum or equilibrium climate. Water Q10 air amount is conditional. CO2 modern cloud transfer coefficient bracketing is not measured broadband. Inputs selected before comparing fluxes.',massBudgets,phases,water,co2};
const out=JSON.stringify(result,null,2)+'\n';if(process.argv.includes('--write'))writeFileSync(new URL('results.json',import.meta.url),out);else process.stdout.write(out);
