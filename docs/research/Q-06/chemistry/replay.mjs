import fs from 'node:fs';import path from 'node:path';import {pathToFileURL,fileURLToPath} from 'node:url';
import {advance,begin,elements,fromView,condition} from './mineral-contact.mjs';
export const DAY=86400;
const ids=['valles','hellas','olympus'];
export async function canonical(root=process.env.LIVING_MARS_ROOT??[fileURLToPath(new URL('../../Q-07/living-mars/',import.meta.url)),fileURLToPath(new URL('../living-mars/',import.meta.url)),fileURLToPath(new URL('../../../../',import.meta.url))].find(p=>fs.existsSync(path.join(p,'src/world.js')))){
  const spec=JSON.parse(fs.readFileSync(path.join(root,'data/world.json')));
  const pkg=JSON.parse(fs.readFileSync(path.join(root,'package.json'))),{createWorld,DAY:MS}=await import(pathToFileURL(path.resolve(root,'src/world.js')).href);
  if(spec.chapters[0]?.engine!=='climate-v6'||spec.chapters.length!==1)throw Error('Needs one canonical V6 trajectory');
  const w=createWorld(spec);
  return {version:pkg.version,read:d=>w.sample(w.epoch+d*MS)};
}
const base=()=>({firstWetDay:null,lastWetDay:null,firstRetainedDay:null,lastRetainedDay:null,wetSeconds:0,retainedSeconds:0,unstableWetSeconds:0,maxLiquidKg:0,maxPoreKg:0,
  maxExposedLiquidKg:0,retainedKgDays:0,awMin:Infinity,awMax:0,temperatureMinC:Infinity,temperatureMaxC:-Infinity,
  salinityMin:Infinity,salinityMax:0,retainedPressureMin:Infinity,retainedPressureMax:0,retainedGeochemicalDays:{coldBelow0:0,above0:0,nearEutectic:0},episodes:[]});
function updateStats(s,z,dt,day,min=1e-6,tol=0){
  const wet=z.liquidKg>=min,retained=condition(z,min,true,tol)==='eligible',end=day+dt/(2*DAY),start=day-dt/(2*DAY);
  if(wet){s.firstWetDay??=start;s.lastWetDay=end;s.wetSeconds+=dt;}
  if(wet&&!retained)s.unstableWetSeconds+=dt;
  if(!retained)return;
  s.firstRetainedDay??=start;s.lastRetainedDay=end;s.retainedSeconds+=dt;s.retainedKgDays+=z.liquidKg*dt/DAY;
  s.maxLiquidKg=Math.max(s.maxLiquidKg,z.liquidKg);s.maxPoreKg=Math.max(s.maxPoreKg,z.poreKg);
  s.maxExposedLiquidKg=Math.max(s.maxExposedLiquidKg,z.liquidKg-z.poreKg);
  s.awMin=Math.min(s.awMin,z.waterActivity);s.awMax=Math.max(s.awMax,z.waterActivity);
  const t=z.tempK-273.15;
  s.temperatureMinC=Math.min(s.temperatureMinC,t);s.temperatureMaxC=Math.max(s.temperatureMaxC,t);
  s.salinityMin=Math.min(s.salinityMin,z.saltMassFraction);s.salinityMax=Math.max(s.salinityMax,z.saltMassFraction);
  s.retainedPressureMin=Math.min(s.retainedPressureMin,z.pressureMbar);s.retainedPressureMax=Math.max(s.retainedPressureMax,z.pressureMbar);
  s.retainedGeochemicalDays[t<0?'coldBelow0':'above0']+=dt/DAY;
  if(z.saltMassFraction>=.20)s.retainedGeochemicalDays.nearEutectic+=dt/DAY;
  let e=s.episodes.at(-1);if(!e||Math.abs(e.toDay-start)>1e-8){e={fromDay:start,toDay:end,areaSeconds:0,liquidKgDays:0,maxLiquidKg:0};s.episodes.push(e);}
  e.toDay=end;e.areaSeconds+=dt;e.liquidKgDays+=z.liquidKg*dt/DAY;e.maxLiquidKg=Math.max(e.maxLiquidKg,z.liquidKg);
}
function report(s){
  const result={...s,retainedDays:s.retainedSeconds/DAY,wetDays:s.wetSeconds/DAY,unstableWetDays:s.unstableWetSeconds/DAY,
    episodeCount:s.episodes.length,longestEpisodeDays:Math.max(0,...s.episodes.map(e=>e.toDay-e.fromDay))};
  for(const k of Object.keys(result))if(!Number.isFinite(result[k])&&typeof result[k]==='number')result[k]=null;
  return result;
}
export function replay(ctx,{fromDay=0,toDay=60,stepDays=.25,caseOptions={},siteId=null,dry=false}={}){
  if(!Number.isFinite(toDay)||toDay<fromDay||fromDay<0||toDay>36524||!Number.isFinite(stepDays)||stepDays<=0||stepDays>1)throw RangeError('window');
  const sites=siteId?[siteId]:ids;
  if(!sites.every(id=>ids.includes(id)))throw RangeError('site');
  const cases=Object.keys(caseOptions).length?caseOptions:{reference:{}};
  const acc=Object.fromEntries(sites.map(id=>[id,{contact:base(),contactTolerance:base(),cases:Object.fromEntries(Object.entries(cases).map(([name,c])=>[name,{
    prior:begin(c.opening),ledger:begin(c.opening),unlimitedPotentialMol:0,netExtentMol:0,contactM2Days:0,maxAtomResidualMol:0
  }]))}]));
  // Midpoint quadrature – sampling the public archive. V6 remains day-stepped; no
  // new physical subdaily exposure inferred. Short last interval avoids future samples.
  for(let k=0,t=fromDay;t<toDay-1e-10;k++,t=fromDay+k*stepDays){
    const len=Math.min(stepDays,toDay-t),day=t+len/2,dt=len*DAY,view=ctx.read(day);
    for(const id of sites){
      let z=fromView(view,id);const a=acc[id];if(dry)z={...z,liquidKg:0,waterActivity:null,saltMassFraction:null,stable:false,poreKg:0};
      updateStats(a.contact,z,dt,day);updateStats(a.contactTolerance,z,dt,day,1e-6,.02);
      for(const [name,c] of Object.entries(cases)){
        const q=a.cases[name],r=advance(q.ledger,z,dt,c.params);
        q.ledger=r.state;q.unlimitedPotentialMol+=r.unlimitedPotentialMol;q.netExtentMol+=r.extentMol;q.contactM2Days+=r.exposureM2Seconds/DAY;
        q.maxAtomResidualMol=Math.max(q.maxAtomResidualMol,...Object.values(r.atomResidualMol).map(Math.abs));
      }
    }
  }
  return {fromDay,toDay,stepDays,sites:Object.fromEntries(sites.map(id=>{const a=acc[id];return [id,{contact:report(a.contact),contactTolerance0p02C:report(a.contactTolerance),
    cases:Object.fromEntries(Object.entries(a.cases).map(([name,q])=>{const b=elements(q.prior),e=elements(q.ledger);
      return [name,{...q,ironReleasedMg:q.ledger.releasedFeII*55845,initialVsFinalResidualMol:Math.max(...Object.keys(b).map(k=>Math.abs(b[k]-e[k])))}];}))}]}))};
}
