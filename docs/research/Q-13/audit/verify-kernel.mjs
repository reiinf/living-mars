// Independent Q13 energy/mass boundary audit. Recompute state and radiation
// from primary boundary inputs; do not rely on solver's own closure field.
import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';
const here=path.dirname(fileURLToPath(import.meta.url)),find=xs=>xs.find(fs.existsSync),sha=p=>createHash('sha256').update(fs.readFileSync(p)).digest('hex');
const cPath=find([path.join(here,'../carbon/solver.mjs'),path.join(here,'../mars-q13-carbon/solver.mjs')]),solPath=find([path.join(here,'../solar/solar.mjs'),path.join(here,'../mars-q13-solar/solar.mjs')]),surfPath=find([path.join(here,'../solar/surface.mjs'),path.join(here,'../mars-q13-solar/surface.mjs')]),lwPath=find([path.join(here,'../energy/non-gray.mjs'),path.join(here,'../mars-q13-energy/non-gray.mjs')]);
const source={solver:sha(cPath),solar:sha(solPath),surface:sha(surfPath),spectral:sha(lwPath),opacity:sha(path.join(path.dirname(lwPath),'opacity.json'))};
const load=p=>import(pathToFileURL(p).href),mod=await load(cPath),SW=await load(solPath),SURF=await load(surfPath),LW=await load(lwPath),Q=mod.Q11,{G,L,CP,TR,DAY,YEAR,caps,sumQ,sun,geometry}=Q,kk=100/G,W=[.5,.5],sum=x=>x.reduce((a,b)=>a+b,0);
const molaPath=path.join(mod.project,'assets/mola-height.bin'),atmPath=path.join(mod.project,'docs/research/frozen-v8/src/atmosphere.js');
if(sha(molaPath)!=='991d406ae23768199d91be16dc2c49b1921428329a4f45ec2bf5418a5a4a8616'||sha(atmPath)!=='5ebd91c6c79080a54dfbd085d9fa399a0e8dbad00fad67f860fb2f785e99d315')throw Error('wrong physical reference');
const mola=fs.readFileSync(molaPath),{openAtmosphere}=await load(atmPath);
function calc(s){const P=sumQ(s.q);let ground=0,air=0,frost=0,latent=0,co2=0;
 for(let i=0;i<s.N;i++){const b=s.bands[i],c=s.cols[i],w=b.w;
  ground+=w*c.C.reduce((a,v,j)=>a+v*(c.T[j]-TR),0);
  frost+=w*c.m*CP*(c.T[0]-TR);latent-=w*c.m*L;co2+=w*c.m/kk;
  air+=w*kk*P*b.pFactor*CP*((s.layer[i][0]+s.layer[i][1])/2-TR);
 }
 return {E:ground+air+frost+latent,P,co2,ground,air,frost,latent};
}
function modes(mode,pressure,dt){
 const directional=mode!=='gray',spectral=mode.includes('spectral'),angularSurface=mode.includes('angular');
 return {dt,phase:true,orbit:pressure>10?'world':'modern',legacySW:null,directional,spectral,angularSurface,opticalLag:spectral&&!mode.includes('implicit'),
 dust:{vis:.2,ir:1.66*.2/2.6,ssa:.93,g:.65,weights:[.5,.5]},
 cloud:mode.includes('cloud')?{vis:.1,ir:.018,ssa:.98,g:.8,weights:[.1,.9]}:{vis:0,ir:0,ssa:.99,g:.8,weights:W}};
}
function independentBoundary(s,old,inc,pCO2,orb){
 let ASR=0,OLR=0,dh=0,swres=0,lwres=0,swMin=Infinity,pClamps=0,TClamps=0;
 const D=s.c.D0*(old.P/6.36)**s.c.Dpower,dCoeff=x=>D*(1-x*x)/2;
 for(let i=0;i<s.N;i++){
  const g=s.bands[i],c=s.cols[i],tm=s.terms[i],f=old.frostFrac[i],bare=c.ab,a=bare*(1-f)+c.ai*f,eps=.96*(1-f)+c.ei*f,top=inc.S[i],localPC=pCO2*g.pFactor;
  const dust=tm.opts.dust,cloud=tm.opts.cloud,opts={...tm.opts,albedo:a,epsSurface:eps},rad=mod.radiativeColumn(c.T[0],Array.from(s.layer[i]),s.c.directional?0:top,localPC,opts);
  let swIncoming,swSurface,swLayers,swReflected;
  if(s.c.directional){
   const layers=W.map((_,j)=>{const dv=dust.vis*(dust.weights??W)[j],cv=cloud.vis*(cloud.weights??W)[j],z=dv*(dust.ssa??0)+cv*(cloud.ssa??0);
    return {tauVis:dv+cv,omega:dv+cv?z/(dv+cv):0,g:z?(dv*(dust.ssa??0)*(dust.g??0)+cv*(cloud.ssa??0)*(cloud.g??0))/z:0};});
   const alb=s.c.angularSurface?SURF.angularAlbedo({bareAlbedo:bare,frostAlbedo:c.ai,frostFraction:f}):a;
   const r=SW.dailySW({band:g,declinationRad:orb.decl,Snormal:orb.S,albedo:alb,layers,normalizeTo:top});
   swIncoming=r.incoming;swSurface=r.surfaceAbsorbed;swLayers=r.layerAbsorbed;swReflected=r.reflected;
  }else{swIncoming=top;swSurface=rad.absorbedSWsurface;swLayers=rad.absorbedSWlayers;swReflected=rad.upSW.at(-1);}
  ASR+=g.w*(swIncoming-swReflected);
  swres=Math.max(swres,Math.abs(top-swIncoming),Math.abs(swSurface+sum(swLayers)+swReflected-top));swMin=Math.min(swMin,swSurface,...swLayers,swReflected);
  const spectralOpts={pressureMbar:old.P*g.pFactor,weights:W,dust,cloud,epsSurface:eps,meanMolarMass:old.meanMolarMass,...(s.c.spectralOptions??{})};
  const ir=s.c.spectral?(s.c.opticalLag?LW.prepareFrozenLW(localPC,{...spectralOpts,opacityTemperatures:old.airT[i]}):LW.prepareLW(localPC,spectralOpts)).evaluate(c.T[0],Array.from(s.layer[i])):rad;
  const outgoing=ir.upLW.at(-1)-ir.downLW.at(-1);OLR+=g.w*outgoing;
  lwres=Math.max(lwres,Math.abs(ir.netLWsurface+sum(ir.netLWlayers)+outgoing));
  pClamps+=ir.domain?.pClamped?1:0;TClamps+=ir.domain?.temperatureClamped?1:0;
  const west=i?dCoeff(g.u)/((g.u+g.v-s.bands[i-1].u-s.bands[i-1].v)/2)/g.w:0,east=i+1<s.N?dCoeff(g.v)/((s.bands[i+1].u+s.bands[i+1].v-g.u-g.v)/2)/g.w:0;
  for(let j=0;j<2;j++){const v=s.layer[i][j];dh+=g.w*.5*(west*((s.layer[i-1]?.[j]??v)-v)+east*((s.layer[i+1]?.[j]??v)-v));}
 }
 return {ASR,OLR,dh,swres,lwres,swMin,pClamps,TClamps};
}
function checkCase({label,pressure=6.36,dt=1,mode='gray',days=687,perturb=false}){
 const q=openAtmosphere(pressure,pressure*.0013,260).air,cfg=modes(mode,pressure,dt);
 const s=mod.init3(mola,q,cfg),opening=calc(s).E,ext={...q};let cum=0,Qheat=0;
 const r={label,pressure,dt,mode,days,perturb,energyStep:0,energyCumulative:0,sourceSensible:0,speciesMbarEq:0,TOA:0,SW:0,LW:0,horizontal:0,pressureMatch:0,maxIceMbarEq:0,minSW:Infinity,pClampedColumns:0,TClampedColumns:0,heatInjected:0,heatAfterWindow:0,negative:false};
 for(let j=0;j<days/dt;j++){
  const t=j*dt,dq=perturb&&t===2?1:perturb&&t===8?-.25:0;
  if(dq){const last=calc(s),E=kk*dq*CP*s.bands.reduce((a,b,i)=>a+b.w*b.pFactor*((s.layer[i][0]+s.layer[i][1])/2-TR),0),dE=mod.replaceAir3(s,{...s.q,co2:s.q.co2+dq});
    ext.co2+=dq;cum+=E;r.sourceSensible=Math.max(r.sourceSensible,Math.abs(calc(s).E-last.E-E),Math.abs(dE-E));}
  const before=calc(s);before.frostFrac=s.cols.map(col=>col.m/(col.m+1));before.airT=s.layer.map(t=>Array.from(t));before.meanMolarMass=before.P/Object.entries(s.q).reduce((a,[k,v])=>a+v/Q.mol[k],0)/1000;
  const heat=perturb&&t>=4&&t<6?Math.min(2,(345600-Qheat)/(DAY*dt)):0;Qheat+=heat*DAY*dt;if(t>=6)r.heatAfterWindow+=heat*DAY*dt;
  const latent=perturb&&t>=10&&t<11?s.bands.map((g,i)=>i===0?1:i===s.N-1?-s.bands[0].w/g.w:0):null,
   net=latent?s.bands.reduce((a,g,i)=>a+g.w*latent[i],0):0;
  const inc=sun(s.bands,s.ix,s.c.orbit,s.c.dt),orb=geometry(s.day+.5*s.c.dt,s.c.orbit),pc=Q.pp(s.q);mod.step3(s,{heatW:heat,latentH2OW_m2:latent});
  const f=independentBoundary(s,before,inc,pc,orb),after=calc(s),qB=(f.ASR+heat+net-f.OLR)*DAY*dt;cum+=qB;
  r.energyStep=Math.max(r.energyStep,Math.abs(after.E-before.E-qB));r.energyCumulative=Math.max(r.energyCumulative,Math.abs(after.E-opening-cum));
  r.TOA=Math.max(r.TOA,Math.abs(f.ASR-s.lastFlux.absorbed),Math.abs(f.OLR-s.lastFlux.olr));r.SW=Math.max(r.SW,f.swres);r.LW=Math.max(r.LW,f.lwres);r.horizontal=Math.max(r.horizontal,Math.abs(f.dh),Math.abs(f.dh-s.lastFlux.diff));
  r.minSW=Math.min(r.minSW,f.swMin);r.pClampedColumns+=f.pClamps;r.TClampedColumns+=f.TClamps;
  r.pressureMatch=Math.max(r.pressureMatch,s.maxPressureMatch);r.maxIceMbarEq=Math.max(r.maxIceMbarEq,after.co2);
  for(const [k,v]of Object.entries(s.q))r.speciesMbarEq=Math.max(r.speciesMbarEq,Math.abs(v+(k==='co2'?after.co2:0)-ext[k]));
  r.negative||=Object.values(s.q).some(x=>x<0)||s.cols.some(c=>c.m<0);
 }
 r.heatInjected=Qheat;r.finalPressure=sumQ(s.q);r.arithmeticPass=r.energyStep<.1&&r.energyCumulative<10&&r.sourceSensible<1e-4&&r.speciesMbarEq<1e-8&&r.TOA<1e-7&&r.SW<1e-7&&r.LW<1e-7&&r.horizontal<1e-7&&!r.negative&&r.minSW>=-1e-10&&r.heatAfterWindow===0&&Math.abs(Qheat-(perturb?345600:0))<1e-6;
 return r;
}
const tests=[
 {label:'closed-modern-gray',mode:'gray',days:687},
 {label:'closed-modern-directional',mode:'directional',days:687},
 {label:'synthetic-finite-inlet-heat-latent',mode:'directional-angular-cloud',days:24,dt:.5,perturb:true},
 {label:'closed-modern-spectral',mode:'directional-angular-spectral',days:24},
 {label:'closed-spectral-implicit',mode:'directional-angular-spectral-implicit',days:8},
 {label:'dense-198-closed-spectral',mode:'directional-angular-spectral-cloud',days:24,pressure:198},
 {label:'finite-spectral-inlet-heat-paired-latent',mode:'directional-angular-spectral-cloud',days:16,dt:.5,perturb:true}
];
const selected=process.argv.slice(2).length?tests.filter(x=>process.argv.slice(2).includes(x.label)):tests,results=[];
for(const case0 of selected){const r=checkCase(case0);results.push(r);console.error(case0.label,r.arithmeticPass,r.energyStep,r.speciesMbarEq,r.pClampedColumns);}
const finalSource={solver:sha(cPath),solar:sha(solPath),surface:sha(surfPath),spectral:sha(lwPath),opacity:sha(path.join(path.dirname(lwPath),'opacity.json'))};if(JSON.stringify(source)!==JSON.stringify(finalSource))throw Error('source changed during run');
console.log(JSON.stringify({reference:'Q12 frozen-v8 and Q13 candidate source; short artificial boundary tests, not events in active planet',source,tests:results},null,2));
