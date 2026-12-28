// Q11 small coupled stand: solve CO2 and H2O latent heat with one ground/air budget.
// Water sensible mass, opacity and liquid phase are intentionally NOT added. This is
// the dilute ice/vapor approximation; fail closed if its assumptions are exceeded.
// Compare to separate dry control, not a calendar continuation of live VIII.
import {readFileSync as read,existsSync} from "node:fs";import {createHash} from "node:crypto";
import {resolve,dirname,join} from "node:path";import {fileURLToPath,pathToFileURL} from "node:url";
import {frozen,rootPath,g,A,day,kgMbar} from "./independent.mjs";import {snapshot} from "./verify-carbon.mjs";
const here=dirname(fileURLToPath(import.meta.url)),find=paths=>paths.find(existsSync)??(()=>{throw Error('missing immutable input')})();
const imp=p=>import(pathToFileURL(p)),sum=a=>[...a].reduce((z,v)=>z+v,0),sha=p=>createHash("sha256").update(read(p)).digest("hex");
const cPath=find([join(here,'../carbon/twolayer.mjs'),join(here,'../mars-q11-carbon/twolayer.mjs')]);
const wPath=find([join(here,'../water/transport.mjs'),join(here,'../mars-q11-water/transport.mjs')]);
const q10=find([join(here,'../../Q-10/water/water.mjs'),join(here,'../mars-live-0919/docs/research/Q-10/water/water.mjs')]);
const scorePath=find([join(here,'../water/score.mjs'),join(here,'../mars-q11-water/score.mjs')]);
const molaPath=find([join(here,'../../../../assets/mola-height.bin'),join(here,'../mars-live-0919/assets/mola-height.bin')]);
const C=await imp(cPath),W=await imp(wPath),V=await frozen(rootPath()),Q10=await imp(q10),S=await imp(scorePath);
const MOLA_SHA='991d406ae23768199d91be16dc2c49b1921428329a4f45ec2bf5418a5a4a8616';
if(sha(molaPath)!==MOLA_SHA)throw Error('wrong MOLA');
const mola=read(molaPath),L=W.L,waterSource=Q10.polarInventory(),agg=Q10.genesis().cells;
const pfs=join(dirname(q10),'inputs/h2o_ls_lat.tab'),O=S.observations(agg,pfs);
function openWater(s,withWater=true){
 const a=s.bands.map(b=>b.w*A),w=a.map(x=>withWater?x*.01:0),ice=a.map(()=>0),area=a.map(()=>0);
 const si=1,north=[a.length-2,a.length-1],northTotal=sum(north.map(i=>a[i]));
 if(withWater){
 area[si]=waterSource.activeAreaM2[1];ice[si]=waterSource.withdrawnSurfaceKg[1];
 for(const ni of north){area[ni]=waterSource.activeAreaM2[0]*a[ni]/northTotal;ice[ni]=waterSource.withdrawnSurfaceKg[0]*a[ni]/northTotal;}}

 if(area.some((z,i)=>z>a[i]))throw Error('patch larger than latitude belt');
 return {a,w,ice:a.map((x,i)=>[{A:area[i],m:ice[i]},{A:x-area[i],m:0}])};
}
function waterMass(w){return sum(w.w)+sum(w.ice.flatMap(x=>x.map(z=>z.m)));}
function molar(q){const mol=C.mol;return .001*C.sumQ(q)/Object.entries(q).reduce((a,[k,v])=>a+v/mol[k],0);}
function waterDemand(s,w,dt){
 const demand=[],P=C.sumQ(s.q)*100,md=molar(s.q),pa=s.bands.map(b=>b.pFactor*P);
 for(let i=0;i<s.N;i++){
 const Ts=s.cols[i].T[0],Ta=s.air[i],totalIce=sum(w.ice[i].map(z=>z.m));
 if(Ts>=273.16&&totalIce>1e-8*w.a[i])return {invalid:'ice-only surface >= triple with old H2O ice',band:i,Ts,totalIce};
 const W0=w.w[i]/w.a[i];
 if(g*W0>.01*pa[i])return {invalid:'not dilute water by local pressure',band:i,Ts,W0,dryPa:pa[i]};
 const row=w.ice[i].map(z=>z.A===0?0:W.fluxH2O(Ts,{
 airKgM2:W0,iceKgM2:z.m/z.A,airT:Ta,dryPa:pa[i],dryMolarKg:md,dt})*z.A);
 // One shared vapor donor per belt. Do not separately credit sublimation and then
 // condensate on the same step; neither patch may overdraw its finite store.
 const incoming=sum(row.map(v=>Math.max(0,-v))),factor=incoming?Math.min(1,w.w[i]/incoming):1;
 let remaining=w.w[i];
 const move=row.map((v,j)=>{if(v>=0)return Math.min(v,w.ice[i][j].m);const c=Math.min(-v*factor,remaining);remaining-=c;return -c;});
 if(Ts>=273.16&&sum(move)<-1e-8*w.a[i])return {invalid:'would create condensed phase above triple',band:i,Ts};
 demand.push(move);
 }
 return {demand,pa,latent:demand.map((d,i)=>-L*sum(d)/(w.a[i]*dt))};
}
function applyWater(s,w,sol,dt,ls,transportOn=true){
 for(let i=0;i<s.N;i++){for(let j=0;j<w.ice[i].length;j++){
 const m=sol.demand[i][j];w.ice[i][j].m-=m;w.w[i]+=m;
 if(w.ice[i][j].m<0||w.w[i]<0)throw Error('negative phase');
 }}
 let tr={eqN:0,eqS:0,faceLatentJ:[],closureKg:0};
 if(transportOn){const old=w.w;tr=W.transport(w.w,w.a,s.bands.map(b=>b.lat),ls,dt,{Pdry:sol.pa,Ueq:.03});
 w.w=Array.from(tr.airMass);
 const pred=old.map(v=>v*L);
 for(let i=0;i<tr.faceLatentJ.length;i++){pred[i]-=tr.faceLatentJ[i];pred[i+1]+=tr.faceLatentJ[i];}
 tr.relativeLatentResidual=Math.max(...pred.map((p,i)=>Math.abs(p-L*w.w[i])))/(waterMass(w)*L||1);}
 return tr;
}
function step(s,w,{coupled=true,ls,transportOn=true,dt=day}={}){
 const old=snapshot(s,C.CP,C.TR),Wbefore=sum(w.w),before=old.E+L*Wbefore/A;
 let F=Array(s.N).fill(0),trial,sol,error=Infinity,n=0;
 // Same opening climate and water inventory for ALL trial evaluations: a failed
 // trial spends neither gas, hidden heat nor the water donor. Damped fixed point.
 for(;n<40;n++){
 trial=structuredClone(s);const season=C.step2(trial,{heatW:0,latentH2OW_m2:F});
 if(!coupled){const after=snapshot(trial,C.CP,C.TR);return {s:trial,w,n:1,ls:season,closure:after.E-old.E-(trial.lastFlux.absorbed-trial.lastFlux.olr)*dt};}
 sol=waterDemand(trial,w,dt);
 if(sol.invalid)return sol;
 error=Math.max(...F.map((x,i)=>Math.abs(x-sol.latent[i])));
 if(error<1e-7){ls=season??ls;break;}
 F=F.map((v,i)=>.25*v+.75*sol.latent[i]);
 }
 if(n===40)return {invalid:'fixed-point did not converge',error};
 const tr=applyWater(trial,w,sol,dt,ls,transportOn),after=snapshot(trial,C.CP,C.TR),total=after.E+L*sum(w.w)/A,
  boundary=(trial.lastFlux.absorbed-trial.lastFlux.olr)*dt;
 return {s:trial,w,n:n+1,ls,closure:total-before-boundary,error,eqN:tr.eqN,eqS:tr.eqS,
  latentTransportResidual:tr.relativeLatentResidual||0,globalWaterFlux:sum(sol.latent.map((v,i)=>v*s.bands[i].w)),maxLocalLatent:Math.max(...sol.latent.map(Math.abs))};
}
function go({pressure=6.36,modern=true,years=3,coupled=true,dt=1}){
 let q=V.openAtmosphere(pressure,pressure*.0013,260).air;
 if(modern)q.co2=2.83e16/kgMbar; // independent Q10 mobile CO2 inventory incl seasonal cap
 let s=C.init2(mola,q,{dt,orbit:modern?'modern':'world',D0:.015,Dpower:1}),w=openWater(s,coupled);
 if(!modern){for(const c of s.cols)c.T.fill(218);s.air.fill(205);}
 const baseDry=C.sumQ(s.q),baseWater=waterMass(w),opening=snapshot(s,C.CP,C.TR).E+L*sum(w.w)/A;
 let closure=0,maxMass=0,maxWater=0,maxN=0,maxError=0,cum=0,cumErr=0,maxLat=0,maxLoc=0,maxTr=0,reports={},lim=years*687/dt;
 for(let y=1;y<=years;y++){
  const counts=Array(72).fill(0),b=s.bands.map(z=>({...z,data:Array(72).fill(0)}));let avgAir=0,avgOLR=0,eqN=0,eqS=0,minP=Infinity,maxP=0,minT=Infinity,maxT=-Infinity;
  for(let ix=0;ix<687/dt;ix++){
  const ls=modern?C.geometry(s.day+dt/2,'modern').ls:((s.day+dt/2)*360/687+Math.asin(12/25.2)*180/Math.PI)%360,r=step(s,w,{coupled,dt:dt*day,ls});
  if(r.invalid)return {pressure,modern,years,coupled,dt,invalid:{day:s.day,...r},reports,maxMass,maxWater,maxN,maxError,cumErr};
  s=r.s;w=r.w;const snap=snapshot(s,C.CP,C.TR);
  cum+=(s.lastFlux.absorbed-s.lastFlux.olr)*day*dt;
  const E=snap.E+L*sum(w.w)/A;
  closure=Math.max(closure,Math.abs(r.closure));cumErr=Math.max(cumErr,Math.abs(E-opening-cum));
  maxMass=Math.max(maxMass,Math.abs(snap.P+snap.capQ-baseDry));
  maxWater=Math.max(maxWater,Math.abs(waterMass(w)-baseWater));
  maxN=Math.max(maxN,r.n);maxError=Math.max(maxError,r.error||0);maxLat=Math.max(maxLat,Math.abs(r.globalWaterFlux||0));maxLoc=Math.max(maxLoc,r.maxLocalLatent||0);maxTr=Math.max(maxTr,r.latentTransportResidual||0);
  avgAir+=sum(w.w)/(687/dt);avgOLR+=s.lastFlux.olr/(687/dt);eqN+=r.eqN||0;eqS+=r.eqS||0;
  minP=Math.min(minP,snap.P);maxP=Math.max(maxP,snap.P);minT=Math.min(minT,...s.cols.map(c=>c.T[0]));maxT=Math.max(maxT,...s.cols.map(c=>c.T[0]));
  const k=Math.floor((r.ls??ls)/5);counts[k]++;
  w.w.forEach((v,i)=>{const a=w.a[i],p=s.bands[i].pFactor*snap.P*100;b[i].data[k]+=1000*v/a*610/(p+g*v/a);});
 }
 b.forEach(z=>z.data=z.data.map((v,i)=>v/counts[i]));
 reports[y]={avgAirKg:avgAir,avgOLR,pressure:[minP,maxP],surfaceT:[minT,maxT],eqN,eqS,
   PFS:modern&&coupled?S.scorePfs(S.reducer(b,agg),agg,O):null};
 }
 return {pressure,modern,years,coupled,dt,initialDryMbarEq:baseDry,initialWaterKg:baseWater,reports,
  maxStepEnergyJm2:closure,maxCumEnergyJm2:cumErr,maxDryMassMbarEq:maxMass,maxWaterKg:maxWater,maxN,maxFluxConvergenceWm2:maxError,maxGlobalWaterLatentWm2:maxLat,maxLocalWaterLatentWm2:maxLoc,maxLatentTransportRelativeResidual:maxTr};
}
const cases=[{coupled:false},{},{modern:false,pressure:198,years:1},{modern:true,years:1,dt:.5}];
const ci=process.argv.find(x=>x.startsWith('--case='));const selected=ci?[cases[Number(ci.split('=')[1])]]:cases;
if(selected.some(x=>x===undefined))throw Error('invalid case index');
const result={source:{carbon:sha(cPath),water:sha(wPath),pfs:sha(pfs),version:'Q11 independent fixed-point prototype'},
 scope:'One shared CO2/H2O latent budget with dilute vapor; no H2O opacity, sensible transport, liquid, water albedo feedback, atmospheric escape, natural source heat or canonical edits. 198 mbar branch is synthetic closed already-dense dry gas; does not read later VIII events. Northern Q10 source 596893 km² spans 80–90 N by belt area, no patch exceeds its latitude belt.',
 tests:selected.map(go)};
console.log(JSON.stringify(result,null,2));

