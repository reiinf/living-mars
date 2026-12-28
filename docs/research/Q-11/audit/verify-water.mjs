// Q11 independent finite-volume check of tracer transport against analytical two-ring diffusion.
// No import of the candidate's tests, scores, or calibration data.
import {createHash} from "node:crypto";import {readFileSync as read,existsSync} from "node:fs";
import {resolve,dirname,join} from "node:path";import {fileURLToPath,pathToFileURL} from "node:url";
import {g,R,A,day} from "./independent.mjs";
const here=dirname(fileURLToPath(import.meta.url));
const sum=a=>[...a].reduce((x,y)=>x+y,0);
function b2(P=[636,636]){return {area:[A/2,A/2],lats:[-45,45],P};}
function error(a,b){return Math.max(...a.map((v,i)=>Math.abs(v-b[i])));}
export async function independentWater(modulePath){
 const {transport,fluxH2O}=await import(pathToFileURL(resolve(modulePath)));
 const K=1e6,M=[2e12,0],B=b2(),dT=100*day,r=2*K/(Math.PI*R**2);
 const pure=transport(M,B.area,B.lats,90,dT,{KAphelion:K,KPerihelion:K,Ueq:0,Pdry:B.P});
 const analytic=x=>[(M[0]+M[1]+(M[0]-M[1])*x)/2,(M[0]+M[1]-(M[0]-M[1])*x)/2];
 let daily=M;for(let i=0;i<100;i++)daily=Array.from(transport(daily,B.area,B.lats,90,day,{KAphelion:K,KPerihelion:K,Ueq:0,Pdry:B.P}).airMass);
 const expected=analytic((1-2*r*dT/pure.substeps)**pure.substeps),continuum=analytic(Math.exp(-2*r*dT));
 // Non-uniform geometry, pressure. Initial equal mass mixing ratio exactly:
 const ar=[A*.12,A*.38,A*.3,A*.2],lats=[-70,-25,19,65],P=[740,450,900,570],q=1e-4,balanced=ar.map((a,i)=>a*P[i]*q/g);
 const equal=transport(balanced,ar,lats,270,100*day,{KAphelion:K,KPerihelion:K,Ueq:0,Pdry:P});
 const front=transport([0,5e12,0,0],ar,lats,270,100*day,{KAphelion:K,KPerihelion:K,Ueq:.12,Pdry:P});
 let energyStore=[0,5e12,0,0].map(x=>2.834e6*x),sumEn=0;
 for(let i=0;i<front.faceKg.length;i++){const latent=front.faceKg[i]*2.834e6;energyStore[i]-=latent;energyStore[i+1]+=latent;}
 const maxLatentMismatch=error(energyStore,Array.from(front.airMass,x=>x*2.834e6)),
  closureLatent=Math.abs(sum(front.airMass)*2.834e6-5e12*2.834e6);
 // Independent equilibrium by inversion of exact humidity fraction. q_s equals q.
 const T=205,pDry=636,frac=.8,Mw=.01801528,Mdry=.04334,e=Mw/Mdry,
  satP=Math.exp(9.550426-5723.265/T+3.53068*Math.log(T)-.00728332*T);
 // Solve q(w) = qs(P(w)), monotone separate bisection.
 let lo=0,hi=100;for(let i=0;i<60;i++){
 const w=(lo+hi)/2,qs=e*satP/(pDry+g*w-(1-e)*satP),qv=w/(w+frac*pDry/g);
 if(qv>qs)hi=w;else lo=w;}
 const w=(lo+hi)/2,common={iceKgM2:1,exposedFraction:1,dryPa:pDry,dryMolarKg:Mdry,airT:T,f:frac,dt:day,exchangeVelocity:.006};
 const fluxAtSat=fluxH2O(T,{...common,airKgM2:w}),sublimate=fluxH2O(T,{...common,airKgM2:w*.1}),
  condense=fluxH2O(T,{...common,airKgM2:10*w}),emptyIce=fluxH2O(T,{...common,iceKgM2:0,airKgM2:w*.1});
 let invalidWarm;try{invalidWarm={accepted:true,kgM2:fluxH2O(290,{...common,airT:290,airKgM2:w})};}catch(e){invalidWarm={accepted:false,error:String(e)};}
 return {sourceSHA:createHash('sha256').update(read(modulePath)).digest('hex'),
 twoEqualHemispheres:{actual:Array.from(pure.airMass),analyticEuler:expected,exactContinuous:continuum,steps:pure.substeps,
  relativeAgainstEuler:error(Array.from(pure.airMass),expected)/sum(M),relativeAgainstContinuous:error(Array.from(pure.airMass),continuum)/sum(M),dailySteps100RelativeAgainstContinuous:error(daily,continuum)/sum(M)},
 nonuniformDryBalanced:{relativeInvariant:error(Array.from(equal.airMass),balanced)/sum(balanced),plainTotalResidualKg:equal.closureKg},
 nonuniformFront:{minKg:Math.min(...front.airMass),plainTotalResidualKg:front.closureKg,faceLatentMaxMismatchJ:maxLatentMismatch,
  latentRelativeClosure:closureLatent/(5e12*2.834e6),latentRelativePerCellMismatch:maxLatentMismatch/(5e12*2.834e6),
  independentlyDerivedFluxLatentsMatch:front.faceLatentJ.every((v,i)=>v===front.faceKg[i]*2.834e6)},
 iceVapor:{T,satP,satWaterKgM2:w,fluxAtSat,sublimate,condense,emptyIce,invalidWarm,classification:'The ice-only function may be iterated outside bounds during a solver; the final physical state must be rejected if above triple with accessible water, or a liquid phase is required.'}};
}
if(process.argv[1]&&resolve(process.argv[1])===fileURLToPath(import.meta.url))console.log(JSON.stringify(await independentWater(process.argv[2]||[join(here,'../water/transport.mjs'),join(here,'../mars-q11-water/transport.mjs')].find(existsSync)),null,2));

