
import fs from 'node:fs';import path from 'node:path';import {pathToFileURL,fileURLToPath} from 'node:url';
import {project,Q11,init3,step3,replaceAir3} from './solver.mjs';import {warmState,attachState,physicalState} from './run.mjs';
const{G,L,CP,TR,sumQ,caps,DAY,KG}=Q11,mola=fs.readFileSync(path.join(project,'assets/mola-height.bin')),
{observedOptics}=await import(pathToFileURL(path.join(project,'docs/research/Q-12/carbon/observed-optics.mjs')).href);
const q12=await import(pathToFileURL(path.join(project,'docs/research/Q-11/carbon/run.mjs')).href),q={...q12.canonicalQ,co2:2.83e16/KG};
export function exactCheck(h=20){
 const o=observedOptics(),base={legacySW:null,directional:true,spectral:false,angularSurface:true,optics:o.fn},op=warmState(base,1),results={},states={};
 for(const [id,opticalLag,dt] of [['exact',false,1],['lag',true,1],['lagHalf',true,.5]]){
 const s=init3(mola,q,{...base,spectral:true,opticalLag,dt,orbit:'modern'});attachState(s,op);s.ix=Math.round(s.day/dt);
 // Shared state; never inject ad hoc energy. Nonlinear reference always evaluates actual temperature opacity.
 const energy=()=>s.bands.reduce((a,g,i)=>{const c=s.cols[i],at=s.layer[i];return a+g.w*(c.C.reduce((z,v,j)=>z+v*(c.T[j]-TR),0)+CP*c.m*(c.T[0]-TR)-L*c.m+sumQ(s.q)*100/G*CP*g.pFactor*((at[0]+at[1])/2-TR));},0);
 const total=()=>sumQ(s.q)+caps(s).reduce((a,b)=>a+b,0);let err=0,net=0,pressureErr=0,ext=0;
 for(let j=0;j<h/dt;j++){
  const E0=energy(),m0=total();step3(s);const z=s.lastFlux,E=(z.absorbed+z.heat+z.latentH2O-z.olr)*DAY*dt;err=Math.max(err,Math.abs(energy()-E0-E));net+=energy()-E0-E;pressureErr=Math.max(pressureErr,Math.abs(total()-m0));
 }
 states[id]=physicalState(s);results[id]={dt,opticalLag,openingDigest:op.sha256,endPressure:sumQ(s.q),cap:caps(s),lastOLR:s.lastFlux.olr,lastASR:s.lastFlux.absorbed,independentStepClosureJm2:err,accumulatedClosureJm2:net,massClosureMbar:pressureErr,reportedEnergy:s.maxClosure,clampedTemperatures:s.spectralTClamped,clampedPressure:s.spectralPClamped};
 }
 const dif=(a,b)=>({surfaceK:Math.max(...a.ground.map((x,i)=>Math.abs(x.T[0]-b.ground[i].T[0]))),airK:Math.max(...a.air.flatMap((x,i)=>x.map((v,j)=>Math.abs(v-b.air[i][j])))),pressureMbar:Math.abs(sumQ(a.q)-sumQ(b.q))});
 return {days:h,results,exactVsLag:dif(states.exact,states.lag),exactVsLagHalf:dif(states.exact,states.lagHalf),lagVsHalf:dif(states.lag,states.lagHalf),note:'one gray angular year from identical genesis opening, true nonlinear and lagged from same ground/air/CO2 state; diagnostics, not steady climatology. Half-day splits also solve climate discretization.'};
}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url)console.log(JSON.stringify(exactCheck(),null,2));

