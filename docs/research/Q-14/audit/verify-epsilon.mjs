// Independent Q14 epsilon-only surface change: actual state budget and TOA
// reconstruction from opening finite frost/air inventory and unmodified Q13 radiation.
import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';
const here=path.dirname(fileURLToPath(import.meta.url)),find=xs=>xs.find(fs.existsSync),sha=p=>createHash('sha256').update(fs.readFileSync(p)).digest('hex'),load=p=>import(pathToFileURL(p).href);
const solverPath=find([path.join(here,'../carbon/solver.mjs'),path.join(here,'../mars-q14-carbon/solver.mjs')]),icePath=find([path.join(here,'../ice/ice.mjs'),path.join(here,'../mars-q14-ice/ice.mjs')]);
const S=await load(solverPath),I=await load(icePath),Q=S.Q11,{G,CP,TR,L,DAY,KG,pp,tf,sumQ,sun,geometry}=Q,kk=100/G,W=[.5,.5],sum=a=>a.reduce((x,y)=>x+y,0);
const {canonicalQ,mola}=await load(path.join(S.project,'docs/research/Q-11/carbon/run.mjs'));
const SW=await load(path.join(S.project,'docs/research/Q-13/solar/solar.mjs')),SURF=await load(path.join(S.project,'docs/research/Q-13/solar/surface.mjs')),LW=await load(path.join(S.project,'docs/research/Q-13/energy/non-gray.mjs'));
function calc(s){const P=sumQ(s.q);let E=0,ice=0;for(let i=0;i<s.N;i++){const g=s.bands[i],c=s.cols[i],T=s.layer[i];
 E+=g.w*(c.C.reduce((a,v,j)=>a+v*(c.T[j]-TR),0)+c.m*CP*(c.T[0]-TR)-c.m*L+kk*P*g.pFactor*CP*((T[0]+T[1])/2-TR));
 ice+=g.w*c.m/kk;}return {E,ice,P,pc:pp(s.q)};}
const q={...canonicalQ,co2:2.83e16/KG},cfg={phase:true,dt:1,n:12,orbit:'modern',legacySW:null,directional:true,spectral:true,opticalLag:true,angularSurface:true,dust:{vis:.3,ir:1.66*.3/2.6,ssa:.93,g:.65,weights:W},surfaceOptics:x=>({iceEmissivity:I.surfaceOptics(x,{kind:'iceBands'}).iceEmissivity})};
const s=S.init3(mola,q,cfg);
const mass0=sumQ(s.q),newIce=8;
for(let i=0;i<s.N;i++){const c=s.cols[i],g=s.bands[i];if(Math.abs(g.lat)>70){c.m=newIce;s.q.co2-=g.w*newIce/kk;}}
s.capP=sumQ(s.q);for(let i=0;i<s.N;i++)if(s.cols[i].m)s.cols[i].T[0]=tf(pp(s.q)*s.bands[i].pFactor);
const open=calc(s).E,initial={...q};let cum=0,maxE=0,maxC=0,maxM=0,maxTOA=0,maxSW=0,maxLW=0,altered=0;
for(let j=0;j<12;j++){
 const old=calc(s),orb=geometry(s.day+.5,'modern'),inc=sun(s.bands,s.ix,s.c.orbit,s.c.dt),mol=old.P/Object.entries(s.q).reduce((a,[k,v])=>a+v/Q.mol[k],0)/1000,
  frost=s.cols.map(c=>c.m),opening=s.layer.map(t=>Array.from(t));S.step3(s);
 let ASR=0,OLR=0;
 for(let i=0;i<s.N;i++){
  const g=s.bands[i],c=s.cols[i],m=frost[i],f=m/(1+m),x={lat:g.lat,lo:g.lo,hi:g.hi,ls:inc.ls,CO2iceKgM2:m,bareAlbedo:c.ab,frostAlbedo:c.ai,frostFraction:f,lwFrostFraction:f,bareEmissivity:.96,iceEmissivity:c.ei};
  const iceE=I.surfaceOptics(x,{kind:'iceBands'}).iceEmissivity,eps=.96*(1-f)+iceE*f;
  if(f>0&&iceE!==c.ei)altered++;
  const alb=SURF.angularAlbedo({bareAlbedo:c.ab,frostAlbedo:c.ai,frostFraction:f}),dust=cfg.dust,layers=W.map(w=>({tauVis:dust.vis*w,omega:dust.ssa,g:dust.g}));
  const sw=SW.dailySW({band:g,declinationRad:orb.decl,Snormal:orb.S,layers,normalizeTo:inc.S[i],albedo:alb}),lw=LW.prepareFrozenLW(old.pc*g.pFactor,{pressureMbar:old.P*g.pFactor,weights:W,meanMolarMass:mol,dust,cloud:s.c.cloud,epsSurface:eps,opacityTemperatures:opening[i]}).evaluate(c.T[0],Array.from(s.layer[i]));
  ASR+=g.w*(sw.incoming-sw.reflected);OLR+=g.w*(lw.upLW.at(-1)-lw.downLW.at(-1));
  maxSW=Math.max(maxSW,Math.abs(sw.incoming-sw.reflected-sw.surfaceAbsorbed-sum(sw.layerAbsorbed)));maxLW=Math.max(maxLW,Math.abs(lw.netLWsurface+sum(lw.netLWlayers)+lw.olr));
 }
 const after=calc(s),bound=(ASR-OLR)*DAY;cum+=bound;maxE=Math.max(maxE,Math.abs(after.E-old.E-bound));maxC=Math.max(maxC,Math.abs(after.E-open-cum));
 maxTOA=Math.max(maxTOA,Math.abs(ASR-s.lastFlux.absorbed),Math.abs(OLR-s.lastFlux.olr));
 for(const [k,v]of Object.entries(s.q))maxM=Math.max(maxM,Math.abs(v+(k==='co2'?after.ice:0)-initial[k]));
}
console.log(JSON.stringify({reference:'Independent 12-day closed modern synthetic finite preexisting CO₂ frost (mass transferred from atmosphere before start); actual epsilon-only hook. No source/heat, actual opening SW/LW and final-state energies recomputed.',source:{solver:sha(solverPath),ice:sha(icePath)},initialMbarEq:mass0,alteredFrostBandSteps:altered,maxEnergyJm2:maxE,maxCumulativeJm2:maxC,maxSpeciesMbarEq:maxM,maxIndependentTOAWm2:maxTOA,maxIndependentSWWm2:maxSW,maxIndependentLWWm2:maxLW,pass:altered>0&&maxE<.1&&maxC<1&&maxM<1e-8&&maxTOA<1e-7&&maxSW<1e-7&&maxLW<1e-7},null,2));
