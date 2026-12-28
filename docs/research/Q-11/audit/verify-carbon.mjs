// Q11 carbon independent replay: total elemental mass and total enthalpy across storage + boundaries.
// The coupled model supplies states only; no use of reported residual in the recomputation.
import {readFileSync as read,existsSync} from "node:fs";import {createHash} from "node:crypto";
import {resolve,dirname,join} from "node:path";import {pathToFileURL,fileURLToPath} from "node:url";
import {frozen,rootPath,g,R,A,k,day} from "./independent.mjs";
const here=dirname(fileURLToPath(import.meta.url));
const sha=p=>createHash("sha256").update(read(p)).digest("hex");
const MOLA_SHA="991d406ae23768199d91be16dc2c49b1921428329a4f45ec2bf5418a5a4a8616";
const ownL=590000,sig=5.670374419e-8,weights=o=>Object.values(o).reduce((a,b)=>a+b,0),mole={co2:44.0095,n2:28.0134,ar:39.948,o2:31.9988,co:28.0101,other:40};
const moles=o=>Object.entries(o).reduce((a,[k,v])=>a+v/mole[k],0),pco2=o=>weights(o)*o.co2/(mole.co2*moles(o));
export function snapshot(s,modelCP=735,ref=150){
 let E=0,air=0,ground=0,iceSens=0,iceLat=0,cap=0,neg=false;
 const P=weights(s.q);
 for(let i=0;i<s.bands.length;i++){
 const b=s.bands[i],c=s.cols[i],w=b.w,co2=c.m; if(co2<0)neg=true;
 air+=w*k*P*b.pFactor*modelCP*(s.air[i]-ref);
 ground+=w*c.C.reduce((a,v,j)=>a+v*(c.T[j]-ref),0);
 if(s.c.phase)iceSens+=w*co2*modelCP*(c.T[0]-ref);
 iceLat-=w*ownL*co2;
 cap+=w*co2/k;
 }
 E=air+ground+iceSens+iceLat;
 return {E,air,ground,iceSens,iceLat,capQ:cap,P,pCO2:pco2(s.q),negative:neg};
}
function loadMola(path){
 const b=read(path);
 if(sha(path)!==MOLA_SHA)throw Error('wrong MOLA bytes');
 // uint8 raster: 125m per count, the project format shared with Q10.
 if(b.length!==720*360)throw Error('wrong raster length');
 return b;
}
function skyAlpha(p,tauHi){
 let t0=.004*600**.4551,t100=.004*10000**.4551,t=p<=6?t0*(p/6):p<=100?.004*(100*p)**.4551:t100+(tauHi-t100)*Math.min(1,(p-100)/100);
 return 2*(1-1/(1+.75*t));
}
// Independent geometry of globally averaged TOA incident energy for chosen orbital phase.
function solarOrbital(day,orbit){
 if(orbit==="world")return 586.2;
 const ecc=.0934,angle=25.2*Math.PI/180,lp=251*Math.PI/180;
 const n0=Math.asin(Math.sin(12*Math.PI/180)/Math.sin(angle))-lp,ea0=2*Math.atan2(Math.sqrt(1-ecc)*Math.sin(n0/2),Math.sqrt(1+ecc)*Math.cos(n0/2)),ma=ea0-ecc*Math.sin(ea0)+day*2*Math.PI/687;
 let u=ma;for(let i=0;i<15;i++)u=ma+ecc*Math.sin(u);
 return 586.2/(1-ecc*Math.cos(u))**2;
}
export async function independentReplay({modulePath,molaPath,days=687,dt=1,orbit="modern",phase=true,perturb=false,pressure=6.36}){
 const mod=await import(pathToFileURL(resolve(modulePath)));
 const m=await frozen(rootPath()),q=m.openAtmosphere(pressure,pressure*.0013,260).air;
 const s=mod.init2(loadMola(molaPath),q,{dt,orbit,phase});
 const C=mod.CP??735,ref=mod.TR??150,stat={days,dt,orbit,phase,perturb,pressure,storageClosureJm2:0,
  boundaryCumResidualJm2:0,dEsourceResidualJm2:0,perSpeciesMassResidualMbarEq:0,totalSolarGeometryResidualWm2:0,
  componentSolarAbsResidualWm2:0,componentOLRResidualWm2:0,transportNetResidualWm2:0,surfaceAirAntisymmetryWm2:0,
  minTempK:Infinity,maxTempK:-Infinity,maxCapQ:0,minAirP:Infinity,maxAirP:0,avgAbsWm2:0,avgOLRWm2:0,netLatentAbsWm2:0,
  maxNetLatentWm2:0,negative:false,requestedExternalHeatJm2:0,reportedModelResidualMaxJm2:0,externalDrySensibleJm2:0};
 let E0=snapshot(s,C,ref).E,cum=0,ext={...q},dailyCapPrev=0;
 const n=Math.round(days/dt),samples=[];
 for(let ix=0;ix<n;ix++){
 const oldTop=snapshot(s,C,ref),time=ix*dt;
 // Deliberately finite synthetic boundary: add 1mbar of dry CO2 then remove a quarter later;
 // local air temperature on entry/exit. Not a new source proposal.
 let dq=perturb&&ix===Math.round(10/dt)?1:perturb&&ix===Math.round(300/dt)?-.25:0;
 if(dq){const next={...s.q,co2:s.q.co2+dq};const expected=s.bands.reduce((a,b,i)=>a+b.w*k*dq*C*b.pFactor*(s.air[i]-ref),0);
 const dE=mod.replaceAir(s,next);ext.co2+=dq;stat.externalDrySensibleJm2+=expected;cum+=expected;
 stat.dEsourceResidualJm2=Math.max(stat.dEsourceResidualJm2,Math.abs(dE-expected),Math.abs(snapshot(s,C,ref).E-oldTop.E-expected));}
 const old=snapshot(s,C,ref),co2Before=s.cols.map(c=>c.m),e=skyAlpha(old.pCO2,s.c.tauHi),
  sol=mod.sun(s.bands,s.ix,s.c.orbit,s.c.dt).S,Sglob=s.bands.reduce((a,b,i)=>a+b.w*sol[i],0);
 stat.totalSolarGeometryResidualWm2=Math.max(stat.totalSolarGeometryResidualWm2,Math.abs(Sglob-solarOrbital(time+dt/2,orbit)/4));
 const heat=perturb&&time>=90&&time<92?2:0;
 const latent=perturb&&time>=181&&time<182?s.bands.map((b,i)=>i===0?1:i===s.N-1?-s.bands[0].w/b.w:0):null;
 const h2o=latent?s.bands.reduce((a,b,i)=>a+b.w*latent[i],0):0;
 mod.step2(s,{heatW:heat,latentH2OW_m2:latent});
 const after=snapshot(s,C,ref);
 let asr=0,olr=0;
 for(let i=0;i<s.bands.length;i++){
 const b=s.bands[i],c=s.cols[i],f=co2Before[i]/(co2Before[i]+1),up=sig*(.96*(1-f)+c.ei*f)*c.T[0]**4;
 asr+=b.w*sol[i]*(1-c.ab*(1-f)-c.ai*f);
 olr+=b.w*((1-e)*up+e*sig*s.air[i]**4);
 stat.minTempK=Math.min(stat.minTempK,c.T[0],s.air[i]);stat.maxTempK=Math.max(stat.maxTempK,c.T[0],s.air[i]);
 }
 const env=(asr+heat+h2o-olr)*day*dt;
 cum+=env;stat.storageClosureJm2=Math.max(stat.storageClosureJm2,Math.abs(after.E-old.E-env));
 stat.boundaryCumResidualJm2=Math.max(stat.boundaryCumResidualJm2,Math.abs(after.E-E0-cum));
 stat.componentSolarAbsResidualWm2=Math.max(stat.componentSolarAbsResidualWm2,Math.abs(s.lastFlux.absorbed-asr));
 stat.componentOLRResidualWm2=Math.max(stat.componentOLRResidualWm2,Math.abs(s.lastFlux.olr-olr));
 stat.transportNetResidualWm2=Math.max(stat.transportNetResidualWm2,Math.abs(s.lastFlux.diff));
 stat.surfaceAirAntisymmetryWm2=Math.max(stat.surfaceAirAntisymmetryWm2,s.maxSensFlux);
 stat.reportedModelResidualMaxJm2=Math.max(stat.reportedModelResidualMaxJm2,s.maxClosure);
 stat.maxCapQ=Math.max(stat.maxCapQ,after.capQ);stat.minAirP=Math.min(stat.minAirP,after.P);stat.maxAirP=Math.max(stat.maxAirP,after.P);
 stat.negative||=after.negative||Object.values(s.q).some(x=>x<0);
 stat.avgAbsWm2+=asr/n;stat.avgOLRWm2+=olr/n;
 const lat=(after.capQ-old.capQ)*k*ownL/(day*dt);stat.netLatentAbsWm2+=Math.abs(lat)/n;stat.maxNetLatentWm2=Math.max(stat.maxNetLatentWm2,Math.abs(lat));
 stat.requestedExternalHeatJm2+=heat*day*dt;
 for(const [key,v] of Object.entries(s.q))stat.perSpeciesMassResidualMbarEq=Math.max(stat.perSpeciesMassResidualMbarEq,Math.abs(v+(key==='co2'?after.capQ:0)-ext[key]));
 if((ix+1)%Math.round(687/dt)===0||ix===n-1)samples.push({d:time+dt,after});
 }
 return {sourceSHA:sha(modulePath),stat,samples};
}
if(process.argv[1]&&resolve(process.argv[1])===fileURLToPath(import.meta.url)){
 const mp=resolve(process.argv[2]||[join(here,'../carbon/twolayer.mjs'),join(here,'../mars-q11-carbon/twolayer.mjs')].find(existsSync)),
  mola=resolve(process.argv[3]||[join(here,'../../../../assets/mola-height.bin'),join(here,'../mars-live-0919/assets/mola-height.bin')].find(existsSync));
 const result=[];
 for(const a of [{phase:false,days:687},{phase:true,days:1374},{phase:true,days:687,perturb:true},
 {phase:true,days:687,dt:.5,perturb:true},{phase:true,days:687,pressure:198,orbit:'world',perturb:true}]){
 try{result.push(await independentReplay({modulePath:mp,molaPath:mola,...a}));}
 catch(e){result.push({a,error:String(e),stack:e.stack});}
 }
 console.log(JSON.stringify({tests:result},null,2));
}

