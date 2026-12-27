/** Independent tests against the actual candidate local-column entry point. No fit parameters.
 * Set MARS_COLUMN_MODULE to the path to column.mjs, or use adjacent ../mars-daily-multilayer/column.mjs.
 */
import fs from 'node:fs'; import path from 'node:path'; import {fileURLToPath,pathToFileURL} from 'node:url';import assert from 'node:assert/strict';import {harmonicSlab,inventory,balance,LF,LS,SOL,MY} from './physics.mjs';
const here=path.dirname(fileURLToPath(import.meta.url));
const mod=[process.env.MARS_COLUMN_MODULE,path.resolve(here,'../mars-daily-multilayer/column.mjs'),path.resolve(here,'../multilayer/column.mjs')].find(x=>x&&fs.existsSync(x));
if(!mod)throw Error('Set MARS_COLUMN_MODULE to the candidate column.mjs');
const {grid,initial,step,ledger,workspace,snapshot,surfaceK,energy,K}=await import(pathToFileURL(mod).href);
const S={C:950000,water:24,salt:.24,dryMoles:45}; // area=1m²
const fmt=(g,s)=>({layers:Array.from({length:g.n},(_,i)=>({dzM:g.dx[i],capacityJperK:g.C[i],tempC:s.T[i]-K.T0,iceKg:s.m[i]-s.l[i],liquidKg:s.l[i],vaporKg:s.v[i],saltKg:g.salt[i]})),headVaporKg:s.v[g.n]});
const ledgerSI=b=>({absorbedSwJ:b.swAbsJ,absorbedLwJ:b.lwAbsDownJ,emittedLwJ:b.lwUpJ,sensibleIntoJ:b.sensibleJ,bottomIntoJ:b.bottomJ});
const near=(x,y,t,k)=>assert(Number.isFinite(x)&&Math.abs(x-y)<=t,k+': '+x+' vs '+y+' (tol='+t+')');
function fit1(x){const n=x.length;let re=0,im=0;for(let i=0;i<n;i++){const t=2*Math.PI*(i+1)/n;re+=x[i]*Math.cos(t);im-=x[i]*Math.sin(t);}return [2*re/n,2*im/n];}
export function forcedSlab({refine=1,nTime=256,numPeriods=2,site=S,period=SOL}={}){
 const g=grid({...site,water:0,salt:0},{gamma:270,alpha:3.93e-8,refine}),s=initial(g,220),work=workspace(g),b=ledger(g,true);
 const oracle=harmonicSlab({gamma:270,alpha:3.93e-8,D:g.D,period,fluxAmplitude:60,Tmean:220}),dt=period/nTime;
 let left=0;for(let i=0;i<g.n;i++){s.T[i]=oracle.at(0,left,left+g.dx[i]);s.E[i]=g.C[i]*(s.T[i]-K.T0);left+=g.dx[i];}
 const s0=fmt(g,s),v0=inventory(s0);
 let errCell=0,errSurf=0,errCellRms=0,errIntegralJ=0,maxWholeResidualJ=0,N=0;const top=[];
 for(let j=0;j<nTime*numPeriods;j++){
  const t0=j*dt,t1=(j+1)*dt,q=oracle.integral(t0,t1)/dt; // independent exact flux mean, no amplitude/time averaging error
  const f={airK:220,pressurePa:650,sw:0,lw:0,h:0,testNet:q};
  step(g,s,f,dt,b,work);
  const ts=surfaceK(g,s,{...f,testNet:oracle.surfaceFlux(t1)}),reference=oracle.at(t1,0);
  errSurf=Math.max(errSurf,Math.abs(ts-reference));let z=0;
  for(let i=0;i<g.n;i++){const delta=s.T[i]-oracle.at(t1,z,z+g.dx[i]);errCell=Math.max(errCell,Math.abs(delta));errCellRms+=delta**2;N++;z+=g.dx[i];}
  errIntegralJ=Math.max(errIntegralJ,Math.abs(oracle.integral(0,t1)-b.imposedTestJ));
  maxWholeResidualJ=Math.max(maxWholeResidualJ,Math.abs(energy(s)-v0.H-b.imposedTestJ));
  if(j>=(numPeriods-1)*nTime)top.push(ts);
 }
 let perLayerMax=0;for(let i=0;i<g.n;i++){const qin=i===0?b.imposedTestJ:b.heatFaceJ[i-1],out=i===g.n-1?0:b.heatFaceJ[i];
   perLayerMax=Math.max(perLayerMax,Math.abs(s.E[i]-g.C[i]*s0.layers[i].tempC-(qin-out)));}
 const exactHat=oracle.amplitude(0),calcHat=fit1(top);
 return {refine,nCells:g.n,nTime,dt,topDz:g.dx[0],period,maxSkinAbsErrorK:errSurf,maxCellAbsErrorK:errCell,cellRmsErrorK:Math.sqrt(errCellRms/N),maxFluxIntegralErrorJ:errIntegralJ,maxWholeResidualJ,maxLayerResidualJ:perLayerMax,
  skinAmpK:Math.hypot(...calcHat),exactAmpK:Math.hypot(...exactHat),skinPhaseDeg:Math.atan2(calcHat[1],calcHat[0])*180/Math.PI,exactPhaseDeg:Math.atan2(exactHat[1],exactHat[0])*180/Math.PI};
}
// Uses actual heat + vapor + salt solver under a published *synthetic* warm/freeze cycle,
// not fabricated Martian observations. Independently close local E and tracer transfers for each finite volume each step.
export function phaseLedger({refine=1,nTime=256,numSols=4,water=24,salt=.24,permeability=1,constantK=null}={}){
 const g=grid({...S,water,salt},{refine,permeability}),s=initial(g,constantK??248),work=workspace(g);
 let maxWaterErr=0,maxHErr=0,maxLayerHErr=0,maxLayerMErr=0,maxStocksErrKg=0,maxHeadPErr=0,maxPoreVaporToAmbientP=0,minDryAirLeftMol=Infinity,maxPoreVolumeFillFraction=0,
  maxLiquid=0,minLiquid=Infinity,liquidSec=0,minSurface=Infinity,maxSurface=-Infinity,net=0,gross=0,melt=0,freeze=0,evap=0,headOut=0,headIn=0;
 const t_i=inventory(fmt(g,s)),dt=SOL/nTime;
 for(let j=0;j<nTime*numSols;j++){
   const theta=2*Math.PI*((j+.5)/nTime),a=constantK??(243+10*Math.cos(theta)),sw=constantK===null?500*Math.max(0,Math.cos(theta)):0;
   const f={airK:a,pressurePa:9500,h:constantK===null?1.5:0,lw:constantK===null?110:K.sigma*a**4,sw};
   const b=ledger(g,true),before=fmt(g,s),vi=inventory(before),vold=Array.from(s.v);
   step(g,s,f,dt,b,work);const after=fmt(g,s),vo=inventory(after);
   // No negative tracer, area/fraction, or empty-branch NaN. Numerical signs must not silently erase material.
   const closure=balance(before,after,ledgerSI(b));
   maxWaterErr=Math.max(maxWaterErr,Math.abs(closure.waterErrorKg));maxHErr=Math.max(maxHErr,Math.abs(closure.residualJ));
   const Tsurface=surfaceK(g,s,f);minSurface=Math.min(minSurface,Tsurface);maxSurface=Math.max(maxSurface,Tsurface);
   net+=closure.netBoundaryJ;gross+=closure.absThroughputJ;melt+=b.meltKg;freeze+=b.freezeKg;evap+=b.evaporateKg;headOut+=b.headFromPoresKg;headIn+=b.headToPoresKg;
   maxLiquid=Math.max(maxLiquid,vo.liquid);minLiquid=Math.min(minLiquid,vo.liquid);liquidSec+=dt*Number(vo.liquid>=1e-6);
   near(b.imposedTestJ,0,0,'no artificial forcing');near(b.bottomJ,0,0,'insulated');near(b.surfaceNetJ,closure.netBoundaryJ,1e-5,'surface ledger');
   near(vo.liquid-vi.liquid,b.meltKg-b.freezeKg-b.evaporateKg+b.condenseKg,1e-9,'liquid phase routing');
   near(vo.ice-vi.ice,b.freezeKg-b.meltKg+b.depositIceKg-b.sublimateKg,1e-9,'ice phase routing');
   near(vo.vapor-vi.vapor,b.evaporateKg+b.sublimateKg-b.depositIceKg-b.condenseKg,1e-9,'vapor phase routing');
   near(s.v[g.n]-vold[g.n],b.headFromPoresKg-b.headToPoresKg,1e-10,'single head');
   let poreDryMol=0;
   for(let i=0;i<g.n;i++){
    const condV=after.layers[i].iceKg/917+after.layers[i].liquidKg/1000,pvFree=g.dx[i]*g.p.porosity-condV;assert(pvFree>0);
    const pRatio=after.layers[i].vaporKg*K.Rv*s.T[i]/(pvFree*f.pressurePa);assert(Number.isFinite(pRatio)&&pRatio>=0);
    maxPoreVaporToAmbientP=Math.max(maxPoreVaporToAmbientP,pRatio);
    maxPoreVolumeFillFraction=Math.max(maxPoreVolumeFillFraction,condV/(g.dx[i]*g.p.porosity));
    poreDryMol+=f.pressurePa*pvFree/(K.R*s.T[i]);
    const ain=i?b.vaporFaceKg[i-1]:-b.vaporFaceKg[g.n-1],aout=i===g.n-1?0:b.vaporFaceKg[i],
      qin=i?b.heatFaceJ[i-1]:b.surfaceNetJ,qout=i===g.n-1?0:b.heatFaceJ[i],
      il=before.layers[i],ol=after.layers[i],h=l=>l.capacityJperK*l.tempC+LF*l.liquidKg+LS*l.vaporKg,
      m=l=>l.iceKg+l.liquidKg+l.vaporKg, erM=m(ol)-m(il)-(ain-aout),erH=h(ol)-h(il)-(qin-qout)-LS*(ain-aout);
    near(ol.saltKg-il.saltKg,0,0,'nonmobile salt');near((ol.iceKg+ol.liquidKg)-(il.iceKg+il.liquidKg),-b.condToVaporKg[i],1e-9,'phase exchange layer');
    maxLayerMErr=Math.max(maxLayerMErr,Math.abs(erM));maxLayerHErr=Math.max(maxLayerHErr,Math.abs(erH)); 
   }
   const headDryMol=g.site.dryMoles-poreDryMol;assert(headDryMol>0&&headDryMol<=g.site.dryMoles);
   minDryAirLeftMol=Math.min(minDryAirLeftMol,headDryMol);
   maxStocksErrKg=Math.max(maxStocksErrKg,Math.abs(vo.totalKg-t_i.totalKg));maxHeadPErr=Math.max(maxHeadPErr,b.maxEndPressureExcess);
 }
 const final=inventory(fmt(g,s));return {refine,nCells:g.n,nTime,numSols,dt,water,salt,permeability,constantK,minSurface,maxSurface,minLiquid,maxLiquid,liquidAtStepEndHours:liquidSec/3600,melt,freeze,evap,headOut,headIn,endHeadKg:s.v[g.n],maxStockErrorKg:maxStocksErrKg,maxStepMassErrorKg:maxWaterErr,maxStepHeatErrorJ:maxHErr,maxLayerMassErrorKg:maxLayerMErr,maxLayerHeatErrorJ:maxLayerHErr,cumulativeClosureJ:final.H-t_i.H-net,grossJ:gross,maxHeadVaporToAmbientP:maxHeadPErr,maxPoreVaporToAmbientP,maxPoreVolumeFillFraction,minDryAirLeftMol,net,endH:final.H};
}
if(process.argv[1]&&path.resolve(process.argv[1])===fileURLToPath(import.meta.url)){
 console.log(JSON.stringify({drySlab:[1,2,4].map(refine=>forcedSlab({refine,nTime:128*refine})),wetCases:[64,128,256,512].map(nTime=>phaseLedger({nTime})),dryControl:phaseLedger({nTime:128,numSols:1,water:0,salt:0}),closedDiffusion:phaseLedger({nTime:128,numSols:1,permeability:0}),isothermalDry:phaseLedger({nTime:64,numSols:1,water:0,salt:0,constantK:240})},null,2));
}
