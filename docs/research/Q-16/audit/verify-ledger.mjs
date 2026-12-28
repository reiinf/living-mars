// Q16 independent audit of exact Q15 traced full-year energy and mass.
// Recompute storages from primitive opening/closing temperatures, mass,
// pressures and capacities, not reported residuals. Trace is regenerated
// by carbon/replay-ledger.mjs; no large trace copied into research package.
import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';import {gunzipSync} from 'node:zlib';
const here=path.dirname(fileURLToPath(import.meta.url)),find=xs=>xs.filter(Boolean).find(fs.existsSync),sha=b=>createHash('sha256').update(b).digest('hex');
const f=process.env.Q16_LEDGER??find([path.join(here,'../carbon/local-ledger.json.gz'),path.join(here,'../mars-q16-carbon/local-ledger.json.gz')]);
if(!f)throw Error('Missing exact carbon trace, regenerate replay-ledger.mjs');
const raw=f.endsWith('.gz')?gunzipSync(fs.readFileSync(f)):fs.readFileSync(f),r=JSON.parse(raw);
const target='2f8cb7688b69e85943b0b43e0aa532673969bc21de4731e970165ae2e326dc46';
if(sha(raw)!==target)throw Error('trace exact SHA differs: '+sha(raw));
if(r.sourceSeriesSHA!=='3487edbb3cb79a45beabb4d70c19ca62adefeb16d7a908dde56989ea361b17a0'||r.openingSHA!=='329dee0dbe6be4e35dbe63e28202ca0b1de4450dbb51927281af8428c9cfeaa1')throw Error('source mismatch');
const G=3.71,L=590000,DT=86400,CP=735,TR=150,sum=a=>a.reduce((s,v)=>s+v,0),mk=()=>({n:0,weightedM2Day:0,flux:Array(8).fill(0)}),groups={};
const add=(k,w,a)=>{const g=groups[k]??=mk();g.n++;g.weightedM2Day+=w;a.forEach((v,j)=>g.flux[j]+=w*v);};
let maxLocal=0,maxSW=0,maxLW=0,maxStorage=0,maxMass=0,maxContinuity=0,maxGlobal=0,maxDiff=0,maxPhaseSensible=0,maxIncomingExternal=0,maxDailyPressureConsistency=0,cum=0,previous=null;
for(const d of r.daily){
 let globalStorage=0,globalTOA=0,netM=0,netDiff=0,netSensible=0;
 for(let i=0;i<r.bands.length;i++){
  const b=r.bands[i],x=d.bands[i],m0=x.m0,m1=x.m1,dm=m1-m0;
  if(previous){const p=previous.bands[i];maxContinuity=Math.max(maxContinuity,Math.abs(m0-p.m1),Math.abs(x.P0local-p.P1local),...x.oGround.map((v,j)=>Math.abs(v-p.ground[j])),...x.oAir.map((v,j)=>Math.abs(v-p.air[j])));}
  const dg=sum(b.groundC.map((c,j)=>c*(x.ground[j]-x.oGround[j])))/DT;
  const di=CP*(m1*(x.ground[0]-TR)-m0*(x.oGround[0]-TR))/DT;
  const da=x.air.map((v,j)=>CP*100/G*.5*(x.P1local*(v-TR)-x.P0local*(x.oAir[j]-TR))/DT),latent=L*dm/DT;
  const sensible=x.H*(x.ground[0]-x.air[0]),phS=CP*dm*(x.ground[0]-TR)/DT;
  const surf=dg+di-latent-x.sw[0]-x.lw[0]+sensible-x.heat-x.waterLatent-phS;
  const lower=da[0]-(x.sw[1]+x.lw[1]+sensible-x.conv-x.stable+x.diff[0]+x.phaseSensibleAir*.5);
  const upper=da[1]-(x.sw[2]+x.lw[2]+x.conv+x.stable+x.diff[1]+x.phaseSensibleAir*.5);
  maxLocal=Math.max(maxLocal,...[surf,lower,upper].map(Math.abs))*1;
  maxStorage=Math.max(maxStorage,Math.abs(dg-x.dGround),Math.abs(di-x.dIce),Math.abs(da[0]-x.dAir[0]),Math.abs(da[1]-x.dAir[1]),Math.abs(latent-x.latent),Math.abs(phS-x.phaseSensibleSurface));
  maxSW=Math.max(maxSW,Math.abs(x.incoming-x.reflected-sum(x.sw)));maxLW=Math.max(maxLW,Math.abs(sum(x.lw)+x.olr));
  maxIncomingExternal=Math.max(maxIncomingExternal,Math.abs(x.heat),Math.abs(x.waterLatent));maxDailyPressureConsistency=Math.max(maxDailyPressureConsistency,Math.abs(x.P1local/b.pFactor-d.dryP));
  globalStorage+=b.w*(dg+di+sum(da)-latent);globalTOA+=b.w*(x.incoming-x.reflected-x.olr);netM+=b.w*(dm+(x.P1local-x.P0local)*100/G);netDiff+=b.w*sum(x.diff);netSensible+=b.w*(phS+x.phaseSensibleAir);
  if(dm>1e-5&&Math.abs(b.lat)>=50){
   const h=b.lat>0?'N':'S',band=Math.floor(Math.abs(b.lat)/10)*10;
   // For time/area-weighted means over actual active condensation days.
   const a=[latent,x.sw[0],x.lw[0],-sensible,-dg,-di,phS,x.conduction];
   add(h+band+'-'+(band+10),b.w,a);add(h+'50-90',b.w,a);
  }
 }
 const residual=(globalStorage-globalTOA)*DT;maxGlobal=Math.max(maxGlobal,Math.abs(residual));cum+=residual;maxMass=Math.max(maxMass,Math.abs(netM)*G/100);maxDiff=Math.max(maxDiff,Math.abs(netDiff));maxPhaseSensible=Math.max(maxPhaseSensible,Math.abs(netSensible));previous=d;
}
const p0=sum(Object.values(r.openingLastYear.q)),p1=sum(Object.values(r.closing.q));
const annualDrift=r.bands.map((g,i)=>{const a=r.openingLastYear.ground[i],b=r.closing.ground[i],t0=r.openingLastYear.air[i],t1=r.closing.air[i],den=r.daily.length*DT;return {lat:g.lat,w:g.w,soilWm2:sum(g.groundC.map((c,j)=>c*(b.T[j]-a.T[j])))/den,frostEnthalpyWm2:(CP*(b.m*(b.T[0]-TR)-a.m*(a.T[0]-TR))-L*(b.m-a.m))/den,airEnthalpyWm2:CP*100/G*g.pFactor*(p1*sum(t1.map(v=>v-TR))/2-p0*sum(t0.map(v=>v-TR))/2)/den,deepOpeningK:a.T.at(-1),deepClosingK:b.T.at(-1),frostDeltaKgM2:b.m-a.m};});
const driftMean=(a)=>Object.fromEntries(['soilWm2','frostEnthalpyWm2','airEnthalpyWm2'].map(k=>[k,sum(a.map(x=>x[k]*x.w))/sum(a.map(x=>x.w))]));
const annualDriftGroups={global:driftMean(annualDrift)};for(const sign of [-1,1])for(const [lo,hi] of [[50,60],[50,90],[80,90]])annualDriftGroups[(sign<0?'S':'N')+lo+'-'+hi]=driftMean(annualDrift.filter(x=>x.lat*sign>=lo&&x.lat*sign<hi));
const fields=['latentCondensation','surfaceSW','netSurfaceLW','airToSurfaceSensible','releaseGroundStorage','releaseFrostSensibleStorage','phaseSensibleSurface','conductionIntoDepth'];
const out=Object.fromEntries(Object.entries(groups).map(([k,g])=>[k,{n:g.n,globalAreaDayWeight:g.weightedM2Day,meanWm2:Object.fromEntries(fields.map((f,i)=>[f,g.flux[i]/g.weightedM2Day]))}]));
console.log(JSON.stringify({reference:'Q15 exact trace, independent recomputation from state primitive fields, full-day weighted globally closed energy, local fates of SW,LW/sensible/phase. Positive condensation >=1e-5 kg/m²/day only; no extra heat.',traceSHA:sha(raw),sourceSeriesSHA:r.sourceSeriesSHA,openingSHA:r.openingSHA,nDays:r.daily.length,nBands:r.bands.length,maxLocalEnergyJm2PerStep:maxLocal*DT,maxIndependentStorageDifferenceWm2:maxStorage,maxGlobalEnergyJm2PerStep:maxGlobal,cumulativeJm2:cum,maxMassMbarEq:maxMass,maxContinuity,maxSW,maxLW,maxMeridionalGlobalWm2:maxDiff,maxPhaseSensibleGlobalWm2:maxPhaseSensible,maxExternalHeatOrLatentWm2:maxIncomingExternal,maxDailyPressureConsistencyMbar:maxDailyPressureConsistency,condensationBudget:out,annualDrift:{groups:annualDriftGroups,byBand:annualDrift,interpretation:'Finite initial deep heat still redistributes locally; global small TOA imbalance does not imply per-latitude annual equilibrium.'},pass:maxLocal*DT<.1&&maxGlobal<.1&&Math.abs(cum)<1&&maxMass<1e-8&&maxContinuity<1e-7&&maxSW<1e-7&&maxLW<1e-7&&maxDiff<1e-7&&maxPhaseSensible<1e-7&&maxIncomingExternal===0&&maxDailyPressureConsistency<1e-7},null,2));
