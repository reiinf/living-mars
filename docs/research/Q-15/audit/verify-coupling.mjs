// Independent ledger for actual Q15 state update: reconstruct TOA and every SW
// absorbed layer from opening finite inventory, original orbit, per-ray evaluator.
import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';
const here=path.dirname(fileURLToPath(import.meta.url)),find=xs=>xs.find(fs.existsSync),sha=p=>createHash('sha256').update(fs.readFileSync(p)).digest('hex'),load=p=>import(pathToFileURL(p).href);
const SPath=find([path.join(here,'../carbon/solver.mjs'),path.join(here,'../mars-q15-carbon/solver.mjs')]),APath=find([path.join(here,'../carbon/adapter.mjs'),path.join(here,'../mars-q15-carbon/adapter.mjs')]),EPath=find([path.join(here,'../energy/vertical.mjs'),path.join(here,'../mars-q15-energy/vertical.mjs')]);
const S=await load(SPath),A=await load(APath),E=await load(EPath),Q=S.Q11,{G,CP,TR,L,DAY,KG,pp,tf,sumQ,sun,geometry}=Q,kk=100/G,W=[.5,.5],sum=a=>a.reduce((x,y)=>x+y,0);
const {canonicalQ,mola}=await load(path.join(S.project,'docs/research/Q-11/carbon/run.mjs'));
const SW=await load(path.join(S.project,'docs/research/Q-13/solar/solar.mjs')),SURF=await load(path.join(S.project,'docs/research/Q-13/solar/surface.mjs')),LW=await load(path.join(S.project,'docs/research/Q-13/energy/non-gray.mjs'));
function calc(s){const P=sumQ(s.q);let E=0,ice=0;for(let i=0;i<s.N;i++){const g=s.bands[i],c=s.cols[i],T=s.layer[i];
 E+=g.w*(c.C.reduce((a,v,j)=>a+v*(c.T[j]-TR),0)+c.m*CP*(c.T[0]-TR)-c.m*L+kk*P*g.pFactor*CP*((T[0]+T[1])/2-TR));
 ice+=g.w*c.m/kk;}return {E,ice,P,pc:pp(s.q)};}
const q={...canonicalQ,co2:2.83e16/KG},cfg={phase:true,dt:1,n:12,orbit:'modern',legacySW:null,directional:true,spectral:true,opticalLag:true,angularSurface:true,dust:{vis:.3,ir:1.66*.3/2.6,ssa:.93,g:.65,weights:[.25,.75]},solarOperatorTag:'Q15 independent ledger',prepareSolar:A.makePrepare()};
const s=S.init3(mola,q,cfg);
const mass0=sumQ(s.q),newIce=8;
for(let i=0;i<s.N;i++){const c=s.cols[i],g=s.bands[i];if(Math.abs(g.lat)>70){c.m=newIce;s.q.co2-=g.w*newIce/kk;}}
s.capP=sumQ(s.q);for(let i=0;i<s.N;i++)if(s.cols[i].m)s.cols[i].T[0]=tf(pp(s.q)*s.bands[i].pFactor);
const open=calc(s).E,initial={...q};let cum=0,maxE=0,maxC=0,maxM=0,maxTOA=0,maxSW=0,maxLW=0,maxLayer=0,maxIncoming=0,fallbackI=0,totalI=0,sign=0;
for(let j=0;j<12;j++){
 const old=calc(s),orb=geometry(s.day+.5,'modern'),inc=sun(s.bands,s.ix,s.c.orbit,s.c.dt),mol=old.P/Object.entries(s.q).reduce((a,[k,v])=>a+v/Q.mol[k],0)/1000,
  frost=s.cols.map(c=>c.m),opening=s.layer.map(t=>Array.from(t));S.step3(s);
 let ASR=0,OLR=0;
 for(let i=0;i<s.N;i++){
  const g=s.bands[i],c=s.cols[i],m=frost[i],f=m/(1+m),eps=.96*(1-f)+c.ei*f;
  const alb=SURF.angularAlbedo({bareAlbedo:c.ab,frostAlbedo:c.ai,frostFraction:f}),dust=cfg.dust,layers=dust.weights.map(w=>({tauVis:dust.vis*w,omega:dust.ssa,g:dust.g}));
  const col=E.prepareColumn({layers,nStreams:8,seedRatio:.004,beamMode:'table'}),geom=SW.prepareGeometry(g,orb.decl);
  let I=0,R=0,absorb=[0,0,0],bad=0;
  // Do not call Q15 adapter in this reconstruction. Use original per-ray
  // weights and normalize ONCE over the full set, including fallback.
  for(const ray of geom){const x=orb.S*ray.mu,ao=alb(ray.mu);let v;
   if(ray.mu<.01){v=SW.dailySW({band:g,declinationRad:orb.decl,Snormal:orb.S,layers,prepared:[{mu:ray.mu,weight:1}],albedo:ao instanceof Function?ao:()=>ao});bad+=ray.weight*x;}
   else v=col.prepareRay(ray.mu)({S:x,...ao});
   I+=ray.weight*v.incoming;R+=ray.weight*v.reflected;absorb[0]+=ray.weight*v.surfaceAbsorbed;v.layerAbsorbed.forEach((v,j)=>absorb[j+1]+=ray.weight*v);
  }
  const factor=I?inc.S[i]/I:0;I*=factor;R*=factor;absorb=absorb.map(v=>v*factor);fallbackI+=g.w*bad*factor;totalI+=g.w*I;
  const lw=LW.prepareFrozenLW(old.pc*g.pFactor,{pressureMbar:old.P*g.pFactor,weights:W,meanMolarMass:mol,dust,cloud:s.c.cloud,epsSurface:eps,opacityTemperatures:opening[i]}).evaluate(c.T[0],Array.from(s.layer[i]));
  ASR+=g.w*(I-R);OLR+=g.w*(lw.upLW.at(-1)-lw.downLW.at(-1));
  maxSW=Math.max(maxSW,Math.abs(I-R-sum(absorb)));maxLW=Math.max(maxLW,Math.abs(lw.netLWsurface+sum(lw.netLWlayers)+lw.olr));maxIncoming=Math.max(maxIncoming,Math.abs(I-inc.S[i]));
  maxLayer=Math.max(maxLayer,...absorb.map((x,j)=>Math.abs(x-s.lastSWAbsorbedBand[i][j])));if(absorb[2]>absorb[1])sign++;
 }
 const after=calc(s),bound=(ASR-OLR)*DAY;cum+=bound;maxE=Math.max(maxE,Math.abs(after.E-old.E-bound));maxC=Math.max(maxC,Math.abs(after.E-open-cum));
 maxTOA=Math.max(maxTOA,Math.abs(ASR-s.lastFlux.absorbed),Math.abs(OLR-s.lastFlux.olr));
 for(const [k,v]of Object.entries(s.q))maxM=Math.max(maxM,Math.abs(v+(k==='co2'?after.ice:0)-initial[k]));
}
console.log(JSON.stringify({reference:'Independent 12-day closed modern finite preexisting CO₂ frost (mass transferred from atmosphere before start); actual Q15 transport, fixed nonuniform optical weights (not observation), opening solar rays recomputed separately from adapter, final LW and heat inventory, no external gas or heat source.',source:{solver:sha(SPath),adapter:sha(APath),energy:sha(EPath)},initialMbarEq:mass0,upperHeatingGreaterCount:sign,maxEnergyJm2:maxE,maxCumulativeJm2:maxC,maxSpeciesMbarEq:maxM,maxIndependentTOAWm2:maxTOA,maxIndependentSWWm2:maxSW,maxIndependentLWWm2:maxLW,maxLayerWm2:maxLayer,maxIncomingWm2:maxIncoming,nearHorizonFraction:fallbackI/totalI,actualFallbackFraction:s.solarInputEnergy?s.solarFallbackEnergy/s.solarInputEnergy:0,pass:sign>0&&maxE<.1&&maxC<1&&maxM<1e-8&&maxTOA<1e-7&&maxSW<1e-7&&maxLW<1e-7&&maxLayer<1e-7&&maxIncoming<1e-7},null,2));
