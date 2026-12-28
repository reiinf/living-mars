// Q12 independent vertical column mass/energy boundary audit. No canonical updates.
// Read actual candidate state, not its reported residual; recompute energy in SI and TOA streams.
import {readFileSync as read,existsSync} from "node:fs";import {createHash} from "node:crypto";
import {resolve,dirname,join} from "node:path";import {fileURLToPath,pathToFileURL} from "node:url";
const here=dirname(fileURLToPath(import.meta.url)),find=xs=>xs.find(existsSync),sha=b=>createHash("sha256").update(b).digest("hex");
const cPath=find([join(here,'../carbon/vertical.mjs'),join(here,'../mars-q12-carbon/vertical.mjs')]),mod=await import(pathToFileURL(cPath)),Q=mod.Q11,
 {G,L,CP,TR,DAY,YEAR,caps,sumQ,sun}=Q,A=4*Math.PI*3389500**2,kk=100/G;
const base=mod.project,mola=read(join(base,'assets/mola-height.bin'));
if(sha(mola)!=='991d406ae23768199d91be16dc2c49b1921428329a4f45ec2bf5418a5a4a8616')throw Error('MOLA hash');
const atmospherePath=join(base,'docs/research/frozen-v8/src/atmosphere.js');
if(sha(read(atmospherePath))!=='5ebd91c6c79080a54dfbd085d9fa399a0e8dbad00fad67f860fb2f785e99d315')throw Error('wrong VIII');
const {openAtmosphere}=await import(pathToFileURL(atmospherePath));
const add=(a,b)=>a+b,sum=x=>x.reduce(add,0),calc=(s)=>{const P=sumQ(s.q);
 let E=0,co2=0,ground=0,air=0,frost=0,latent=0;
 for(let i=0;i<s.N;i++){const b=s.bands[i],c=s.cols[i],w=b.w;
  ground+=w*c.C.reduce((a,v,j)=>a+v*(c.T[j]-TR),0);
  if(s.c.phase)frost+=w*c.m*CP*(c.T[0]-TR);
  latent-=w*c.m*L;co2+=w*c.m/kk;
  air+=w*kk*P*b.pFactor*CP*((s.layer[i][0]+s.layer[i][1])/2-TR);
 }
 E=ground+air+frost+latent;
 return {E,co2,P,ground,air,frost,latent};
};
export function checkCase({label,pressure=6.36,dt=1,phase=true,perturb=false,mode='legacy',days=687}={}){
 const q=openAtmosphere(pressure,pressure*.0013,260).air,cfg={dt,phase,orbit:pressure>10?'world':'modern',...(mode==='legacy'?{}:{legacySW:null}),
 ...(mode==='dust'?{dust:{vis:.2,ir:1.66*.2/2.6,ssa:.93,g:.65,weights:[.5,.5]}}:{}),
 ...(mode==='cloud'?{dust:{vis:.2,ir:1.66*.2/2.6,ssa:.93,g:.65,weights:[.5,.5]},cloud:{vis:.5,ir:.09,ssa:.98,g:.8,weights:[.1,.9]}}:{})};
 let s=mod.init3(mola,q,cfg);
 const opening=calc(s).E,ext={...q};
 let cum=0,heatDelivered=0;
 const r={label,pressure,dt,phase,perturb,mode,days,maxEnergyResidualJm2:0,maxCumulativeResidualJm2:0,maxExternalSensibleResidualJm2:0,maxSpeciesResidualMbarEq:0,maxIndependentTOAResidualWm2:0,maxLayerRadiativeResidualWm2:0,maxIndependentHorizontalResidualWm2:0,maxHorizontalReportedMismatchWm2:0,maxPressureMatchMbarEq:0,negative:false,heatInjectedJm2:0,heatAfterDeclaredWindowJm2:0,maxFrostMbarEq:0};
 for(let j=0;j<days/dt;j++){
  const t=j*dt,dq=perturb&&j===Math.round(10/dt)?1:perturb&&j===Math.round(300/dt)?-.25:0;
  if(dq){const last=calc(s),expected=kk*dq*CP*s.bands.reduce((a,b,i)=>a+b.w*b.pFactor*((s.layer[i][0]+s.layer[i][1])/2-TR),0),dE=mod.replaceAir3(s,{...s.q,co2:s.q.co2+dq});
    ext.co2+=dq;cum+=expected;r.maxExternalSensibleResidualJm2=Math.max(r.maxExternalSensibleResidualJm2,Math.abs(calc(s).E-last.E-expected),Math.abs(dE-expected));}
  const before=calc(s),heat=perturb&&t>=90&&t<92?Math.min(2,(345600-heatDelivered)/(DAY*dt)):0;
  heatDelivered+=heat*DAY*dt;if(t>=92)r.heatAfterDeclaredWindowJm2+=heat*DAY*dt;
  const latent=perturb&&t>=181&&t<182?s.bands.map((b,i)=>i===0?1:i===s.N-1?-s.bands[0].w/b.w:0):null,
   latentNet=latent?s.bands.reduce((a,b,i)=>a+b.w*latent[i],0):0;
  const inc=sun(s.bands,s.ix,s.c.orbit,s.c.dt),frozenF=s.cols.map(col=>col.m/(col.m+1)),
  pBefore=Q.pp(s.q);mod.step3(s,{heatW:heat,latentH2OW_m2:latent});
  // Rebuild radiation from before-step composition/optics and final temperatures.
  // Read only prepared local aerosol inputs from actual boundary; TOA flux from
  // independently checked up/down streams rather than reported lastFlux/residual.
  let ASR=0,OLR=0,dh=0;
  const D=s.c.D0*(before.P/6.36)**s.c.Dpower;
  const dCoeff=x=>D*(1-x*x)/2;
  for(let i=0;i<s.N;i++){
   const b=s.bands[i],c=s.cols[i],tm=s.terms[i],f=frozenF[i],albedo=c.ab*(1-f)+c.ai*f,eps=.96*(1-f)+c.ei*f;
   const opts={...tm.opts,albedo,epsSurface:eps},top=s.c.legacySW!=null?0:inc.S[i],rad=mod.radiativeColumn(c.T[0],Array.from(s.layer[i]),top,pBefore*b.pFactor,opts),
    up=rad.upLW.at(-1),down=rad.downLW.at(-1),abs=top-rad.upSW.at(-1),
    incoming=(s.c.legacySW!=null?inc.S[i]*(1-albedo):abs);
   ASR+=b.w*incoming;OLR+=b.w*(up-down);
   r.maxLayerRadiativeResidualWm2=Math.max(r.maxLayerRadiativeResidualWm2,Math.abs(rad.absorbedSWsurface+sum(rad.absorbedSWlayers)-abs),
    Math.abs(rad.netLWsurface+sum(rad.netLWlayers)+(up-down)));
   const west=i?dCoeff(b.u)/((b.u+b.v-s.bands[i-1].u-s.bands[i-1].v)/2)/b.w:0,east=i+1<s.N?dCoeff(b.v)/((s.bands[i+1].u+s.bands[i+1].v-b.u-b.v)/2)/b.w:0;
   for(let j=0;j<2;j++){const v=s.layer[i][j];dh+=b.w*.5*(west*((s.layer[i-1]?.[j]??v)-v)+east*((s.layer[i+1]?.[j]??v)-v));}
  }
  const after=calc(s),boundary=(ASR+heat+latentNet-OLR)*DAY*dt;cum+=boundary;
  r.maxEnergyResidualJm2=Math.max(r.maxEnergyResidualJm2,Math.abs(after.E-before.E-boundary));
  r.maxCumulativeResidualJm2=Math.max(r.maxCumulativeResidualJm2,Math.abs(after.E-opening-cum));
  r.maxIndependentTOAResidualWm2=Math.max(r.maxIndependentTOAResidualWm2,Math.abs(ASR-s.lastFlux.absorbed),Math.abs(OLR-s.lastFlux.olr));
  r.maxIndependentHorizontalResidualWm2=Math.max(r.maxIndependentHorizontalResidualWm2,Math.abs(dh));
  r.maxHorizontalReportedMismatchWm2=Math.max(r.maxHorizontalReportedMismatchWm2,Math.abs(dh-s.lastFlux.diff));
  r.maxPressureMatchMbarEq=Math.max(r.maxPressureMatchMbarEq,s.maxPressureMatch);
  for(const [k,v]of Object.entries(s.q))r.maxSpeciesResidualMbarEq=Math.max(r.maxSpeciesResidualMbarEq,Math.abs(v+(k==='co2'?after.co2:0)-ext[k]));
  r.maxFrostMbarEq=Math.max(r.maxFrostMbarEq,after.co2);r.negative||=Object.values(s.q).some(x=>x<0)||s.cols.some(c=>c.m<0);
 }
 r.heatInjectedJm2=heatDelivered;
 return r;
}
const independent=(label,...rest)=>checkCase({label,...rest[0]});
if(process.argv[1]&&resolve(process.argv[1])===fileURLToPath(import.meta.url)){
 const tests=[independent('closed-phase',{days:1374}),independent('finite-inlet-and-heat',{perturb:true}),
 independent('dense-dust-closed',{pressure:198,mode:'dust'}),independent('modern-cloud-half',{dt:.5,mode:'cloud',days:687,perturb:true})];
 console.log(JSON.stringify({source:{vertical:sha(read(cPath)),energy:sha(read(find([join(here,'../energy/column.mjs'),join(here,'../mars-q12-energy/column.mjs')]))),dust:sha(read(find([join(here,'../dust/dust.mjs'),join(here,'../mars-q12-dust/dust.mjs')]))),scope:'artificial finite boundary tests, not events in active planet'},tests},null,2));
}

