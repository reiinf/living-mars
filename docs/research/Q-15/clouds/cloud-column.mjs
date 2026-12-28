/* Q15 diagnostic cloud placement, no evolving climate/no mass source.
 * Uses exact Q13 SW solver and H2O spectrum, checks source hashes.
 * Bottom->top weights refer pressure intervals, not a geographical footprint.
 */
import fs from 'node:fs'; import path from 'node:path'; import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';
const here=path.dirname(fileURLToPath(import.meta.url));
const project=[process.env.MARS_Q15_ROOT,path.resolve(here,'../../../..'),path.resolve(here,'../mars-live-q14')].filter(Boolean).find(p=>fs.existsSync(path.join(p,'docs/research/Q-13/solar/solar.mjs')));
if(!project)throw Error('missing read-only Q14 project (MARS_Q15_ROOT)');
const pin=async(rel,sha)=>{const f=path.join(project,rel);if(createHash('sha256').update(fs.readFileSync(f)).digest('hex')!==sha)throw Error('frozen physics mismatch: '+rel);return import(pathToFileURL(f).href);};
const {directionalSW}=await pin('docs/research/Q-13/solar/solar.mjs','6da643d961f5783775808f15bc54667fbca55f9cb4b23e707bf4108ce8b5c641');
const {H2O,massTau,tauMass,h2oColumn}=await pin('docs/research/Q-13/clouds/optics.mjs','4243d962c0c3b87bed758db4b5ce3c93afe3008b3fe491d199217f4281286773');
const {cloudMassForTau,settleTime,species,G,SOL}=await pin('docs/research/Q-12/clouds/cloud.mjs','3fb26d161896dd0ae552a29e2980ad387dba92ee9e1c9d204ac1a53e9cc2d1f7');
const sum=a=>a.reduce((s,x)=>s+x,0),pos=x=>Number.isFinite(x)&&x>=0;
function weights(w){if(!Array.isArray(w)||!w.length||!w.every(pos)||Math.abs(sum(w)-1)>1e-10)throw RangeError('weights');return w;}
export function massAllocation({speciesId,radiusM,totalCloudKg,availableKg,layerWeights,Q}){
 if(!(pos(totalCloudKg)&&pos(availableKg)&&totalCloudKg<=availableKg))throw RangeError('finite source mass');
 const w=weights(layerWeights),mass=w.map(x=>totalCloudKg*x),tau=mass.map(m=>tauMass(speciesId,radiusM,m,Q));
 return {mass,tau,totalCloudKg,remainingKg:availableKg-totalCloudKg,latentIfNewCondensationJ:species[speciesId].L*totalCloudKg};
}
// Analytic scale-height sensitivity: uniform optical depth per altitude within
// the reported cloud extent (not an observation of extinction or mass profile).
export function boxWeights({z0,z1,H,edges=[1,.5,0]}){
 if(!(pos(z0)&&z1>z0&&H>0&&Number.isFinite(z1+H)&&edges[0]===1&&edges.at(-1)===0&&edges.every((x,i)=>pos(x)&&(i===0||edges[i-1]>x))))throw RangeError('altitude box');
 const z=p=>p===0?Infinity:-H*Math.log(p);
 return edges.slice(0,-1).map((p,i)=>Math.max(0,Math.min(z1,z(edges[i+1]))-Math.max(z0,z(p)))/(z1-z0));
}
function merge(d,c){const tau=d.tauVis+c.tauVis,sc=d.tauVis*d.omega+c.tauVis*c.omega;
 return {tauVis:tau,omega:tau?sc/tau:0,g:sc?(d.tauVis*d.omega*d.g+c.tauVis*c.omega*c.g)/sc:0};
}
export function forcedColumn({layerWeights,cloudTau=.35,dustTau=.38,S=400,mu=.7,albedo=.23,availableKg=.01,psPa=600,Tlayers,Ts=235}){
 const w=weights(layerWeights),n=w.length,m2=massTau('h2o',4e-6,cloudTau,H2O.SW.Q);
 const cloud=massAllocation({speciesId:'h2o',radiusM:4e-6,Q:H2O.SW.Q,totalCloudKg:m2,availableKg,layerWeights:w});
 // Fixed .38 dust + .92 SSA/.75 g (HW04); same pressure-uniform dust in controls.
 const dust=w.map(()=>({tauVis:dustTau/n,omega:.92,g:.75}));
 const active=dust.map((d,i)=>merge(d,{tauVis:cloud.tau[i],omega:H2O.SW.w,g:H2O.SW.g}));
 const swinput={S,mu,albedo};
 const clear=directionalSW({...swinput,layers:dust}),withCloud=directionalSW({...swinput,layers:active});
 const dGroundSW=withCloud.surfaceAbsorbed-clear.surfaceAbsorbed,deltaAirSW=withCloud.layerAbsorbed.map((v,i)=>v-clear.layerAbsorbed[i]),dReflectSW=withCloud.reflected-clear.reflected;
 const cp=730,layerMass=psPa/G/n;
 // Not a predicted daily warming: constant-flux equivalent K per sol if isolated.
 const deltaKisolatedPerSol=deltaAirSW.map(x=>x*SOL/(layerMass*cp));
 // LW isolated H2O comparison (no gas or dust extinction), exact Q13 H2O bands.
 // Do not add to active climate; cloud temperature and downwelling gas unknown.
 const temp=Tlayers??w.map((_,i)=>210-45*i/Math.max(1,n-1));
 const q={Ts,Tlayers:temp,cloudKgByLayer:cloud.mass,inventoryKg:availableKg,SW:0,downLW:0,albedo};
 const clearLW=h2oColumn({...q,clouds:false}),cloudLW=h2oColumn(q),dLWAir=cloudLW.heat.map((v,i)=>v-clearLW.heat[i]);
 const res={cloud,temperatureLayersK:temp,clearSW:clear,cloudSW:withCloud,delta:{groundSW:dGroundSW,airSW:deltaAirSW,reflectSW:dReflectSW,closureSW:dGroundSW+sum(deltaAirSW)+dReflectSW,constantSWKPerSol:deltaKisolatedPerSol,
 groundLW:cloudLW.ground-clearLW.ground,airLW:dLWAir,OLR:cloudLW.OLR-clearLW.OLR,closureLW:cloudLW.closure-clearLW.closure}};
 return res;
}
export function co2SnowSensitivity({tau=.19,availableKg,layerWeights,H=5000,T=140,pPa=200}){
 const radiusM=46e-6,Q=2.55,totalCloudKg=cloudMassForTau('co2',radiusM,tau,Q),cloud=massAllocation({speciesId:'co2',radiusM,Q,totalCloudKg,availableKg,layerWeights});
 const fall=settleTime('co2',radiusM,H,T,pPa);
 // Winter-night SW exactly 0; unknown broadband LW not synthesized.
 return {cloud,settlingHours:fall.timeSec/3600,latentIfRecondensedWm2:totalCloudKg*species.co2.L/fall.timeSec,SWnight:0,LW:null};
}
