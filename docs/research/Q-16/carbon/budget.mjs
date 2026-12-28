import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';import {gunzipSync} from 'node:zlib';
import {project,Q11} from './solver.mjs';
import {sourceSHA} from './mass.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),{canonicalQ}=await import(pathToFileURL(path.join(project,'docs/research/Q-11/carbon/run.mjs')).href);
const {A,G,CP,L,TR,DAY,mol,parts}=Q11;
const R=8.31446261815324;
export const fields=['incoming','reflected','olr','swGround','swLower','swUpper','lwGround','lwLower','lwUpper','surfaceSensibleGroundToAir','convectionLowerToUpper','stableLowerToUpper','horizontalLower','horizontalUpper','phaseSurface','phaseAir','latentCondensation','storageSoilEntire','storageSoilTop','storageSoilBelow','storageCO2Sensible','storageAirLower','storageAirUpper','conductionDownward','heatBoundary','waterLatentBoundary','surfaceNetInput','lowerNetInput','upperNetInput','densityLowerKgM3','densityUpperKgM3','pressurePa','massIceKgM2','groundK','lowerK','upperK','frostDepth500kgM3'];
const Z=()=>({areaDays:0,calendarDays:new Set(),n:0,sums:fields.map(()=>0),condGrossKg:0,sublGrossKg:0,netKg:0,peakLocalMass:0,maxSurfaceResidualWm2:0,maxLowerResidualWm2:0,maxUpperResidualWm2:0});
function add(z,a,w,d,i){
 const {sw,lw,diff,dAir,ground,air,dm,m1,oGround,phaseSensibleSurface,phaseSensibleAir,lat:unused}=a,x=q.bands[i],dt=DAY;
 const storageTop=x.groundC[0]*(ground[0]-oGround[0])/dt,storageBelow=a.dGround-storageTop;
 const surface=sw[0]+lw[0]-a.sensible+phaseSensibleSurface+a.heat+a.waterLatent;
 const lower=sw[1]+lw[1]+a.sensible-a.conv-a.stable+diff[0]+.5*phaseSensibleAir;
 const upper=sw[2]+lw[2]+a.conv+a.stable+diff[1]+.5*phaseSensibleAir;
 const residual0=a.dGround+a.dIce-a.latent-surface,residual1=dAir[0]-lower,residual2=dAir[1]-upper;
 const {b:other}=parts(canonicalQ),global=mixP.get(d.day),mu=global/Object.entries(canonicalQ).reduce((a,[k,v])=>a+(k==='co2'?global-other:v)/mol[k],0)/1000,pPa=a.P1local*100;
 const f=[a.incoming,a.reflected,a.olr,...sw,...lw,a.sensible,a.conv,a.stable,...diff,phaseSensibleSurface,phaseSensibleAir,a.latent,a.dGround,storageTop,storageBelow,a.dIce,...dAir,a.conduction,a.heat,a.waterLatent,surface,lower,upper,.75*pPa*mu/(R*air[0]),.25*pPa*mu/(R*air[1]),pPa,m1,ground[0],air[0],air[1],m1/500];
 if(f.length!==fields.length||f.some(x=>!Number.isFinite(x)))throw Error('budget fields');
 for(let i=0;i<f.length;i++)z.sums[i]+=w*f[i];z.areaDays+=w;z.calendarDays.add(d.day);z.n++;
 z.condGrossKg+=Math.max(dm,0)*w*A;z.sublGrossKg+=Math.max(-dm,0)*w*A;z.netKg+=dm*w*A;
 z.peakLocalMass=Math.max(z.peakLocalMass,m1);
 z.maxSurfaceResidualWm2=Math.max(z.maxSurfaceResidualWm2,Math.abs(residual0));z.maxLowerResidualWm2=Math.max(z.maxLowerResidualWm2,Math.abs(residual1));z.maxUpperResidualWm2=Math.max(z.maxUpperResidualWm2,Math.abs(residual2));
}
const file=process.env.Q16_LOCAL_LEDGER??path.join(here,'local-ledger.json.gz'),raw=gunzipSync(fs.readFileSync(file)),q=JSON.parse(raw);
if(q.sourceSeriesSHA!==sourceSHA)throw Error('wrong Q15 ledger');const mixP=new Map(q.daily.map(d=>[d.day,d.dryP]));
const zones=[{name:'global',fn:g=>true},{name:'north',fn:g=>g.lat>0},{name:'south',fn:g=>g.lat<0},
 ...[1,-1].flatMap(h=>[[0,50],[50,60],[60,75],[75,90],[50,90],[70,80],[80,90]].map(([lo,hi])=>({name:(h===1?'N':'S')+lo+'-'+hi,fn:g=>g.lat*h>lo&&g.lat*h<hi})))];
const result={},unpack=z=>{
 const w=z.areaDays,mean=Object.fromEntries(fields.map((k,i)=>[k,w?z.sums[i]/w:null]));
 const globalEquivalent=Object.fromEntries(fields.map((k,i)=>[k,z.sums[i]/q.daily.length]));
 return{n:z.n,areaDays:w,calendarDays:z.calendarDays.size,coverageAreaTime:w/q.daily.length,mean,globalEquivalent,condGrossE15kg:z.condGrossKg/1e15,sublGrossE15kg:z.sublGrossKg/1e15,netE15kg:z.netKg/1e15,peakLocalMassKgM2:z.peakLocalMass,residualsWm2:[z.maxSurfaceResidualWm2,z.maxLowerResidualWm2,z.maxUpperResidualWm2]};
};
for(const zone of zones){const all=Z(),winter=Z(),frost=Z(),cond=Z(),subl=Z(),seasons=Array.from({length:4},Z),seasonCond=Array.from({length:4},Z);
 for(const d of q.daily)for(let i=0;i<q.bands.length;i++){
  const g=q.bands[i],a=d.bands[i],k=Math.floor(d.ls/90);if(!zone.fn(g))continue;
  add(all,a,g.w,d,i);add(seasons[k],a,g.w,d,i);
  if(a.m1>1e-8||a.m0>1e-8)add(frost,a,g.w,d,i);
  if(a.dm>1e-8){add(cond,a,g.w,d,i);add(seasonCond[k],a,g.w,d,i);}
  if(a.dm< -1e-8)add(subl,a,g.w,d,i);
  if(a.incoming<1e-10)add(winter,a,g.w,d,i);
 }
 result[zone.name]={annual:unpack(all),dark:unpack(winter),frostPresent:unpack(frost),condensing:unpack(cond),sublimating:unpack(subl),seasons:seasons.map(unpack),seasonCond:seasonCond.map(unpack)};
}
const bandAnnual=q.bands.map((g,i)=>{const a=Z(),c=Z(),f=Z(),peak=q.daily.reduce((old,d)=>d.bands[i].m1>old.bands[i].m1?d:old);for(const d of q.daily){const z=d.bands[i];add(a,z,g.w,d,i);if(z.dm>1e-8)add(c,z,g.w,d,i);if(z.m1>1e-8||z.m0>1e-8)add(f,z,g.w,d,i);}return{lat:g.lat,peakLs:peak.ls,peakMkgM2:peak.bands[i].m1,annual:unpack(a),condensing:unpack(c),frostPresent:unpack(f)};});
const e=q.energy,summary={sourceSeriesSHA:q.sourceSeriesSHA,localLedgerSHA:createHash('sha256').update(raw).digest('hex'),openingSHA:q.openingSHA,openingLastYearSHA:q.openingLastYearSHA,method:'Q15 exact daily replay. Each local budget W/m² weighted by spherical latitude area & calendar days; conditional groups only matched cells/steps, one source only. Density ideal-gas diagnostic at model mass-layer centers .75/.25, depth is hypothetical density500 kg/m³, not measured. Ground storage distinguishes surface and deeper; positive condensation latent release, positive sensible ground→air, positive convection lower→upper, positive conduction to deeper soil, positive horizontal/phaseAir convergence. Whole Earth-day time steps.',energy:e,fields,regions:result,bandAnnual};
console.log(JSON.stringify(summary,null,2));
