// Q07 scenario runner: model/solar clock, three independent 1-m² columns, physical not observation seconds.
import {readFileSync,existsSync} from 'node:fs';import {resolve,dirname} from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';
import {K,grid,initial,step,ledger,workspace,snapshot,surfaceK,energy,mass,check,directionForcing} from './column.mjs';
let here=dirname(fileURLToPath(import.meta.url)),roots=[process.env.LIVING_MARS_ROOT,resolve(here,'../living-mars')];for(let q=here;q!==dirname(q);q=dirname(q))roots.push(q);
const root=roots.find(x=>x&&existsSync(resolve(x,'src/world.js')));if(!root)throw Error('Set LIVING_MARS_ROOT. Expected canonical 0.9.14.');
const inc=p=>import(pathToFileURL(resolve(root,p)));const {createWorld,SITES,DAY}=await inc('src/world.js'),{HYDROLOGY_SITES}=await inc('src/hydrology.js'),{solarAt,sunlight,localSolarTime}=await inc('src/solar.js');
const filename=resolve(root,'data/world.json'),raw=readFileSync(filename),spec=JSON.parse(raw);
if(createHash('sha256').update(raw).digest('hex')!=='1cad455b119becc2c87efea0e1c6e6f51398da487bc1db9261bc5f7f8a0de348')throw Error('Unverified climate file');
export const REV='bf19a5f1f9c0196c3b535d6d8b2c6bd1af25f6da';
export const ids=SITES.map(x=>x.id);
export function reference(siteId,end,noImpact=false){
 const index=ids.indexOf(siteId);if(index<0)throw RangeError('site');const geo=SITES[index],b=HYDROLOGY_SITES[siteId];
 const ss=structuredClone(spec);if(noImpact){ss.chapters[0].heat=0;ss.chapters[0].volatiles=0;}
 const world=createWorld(ss),frames=Array.from({length:Math.ceil(end)+1},(_,day)=>{
  const o=world.sample(world.epoch+day*DAY),a=o.atmosphere.diagnostics,col=o.hydrology.sites[index];
  return {day,airK:col.diagnostics.localTempC+K.T0,pressurePa:100*col.diagnostics.localPressureMbar,pco2Pa:100*col.diagnostics.localPressureMbar*a.species.co2.partialMbar/o.pressure,molarMassG:a.meanMolarMass,T:col.groundTempC+K.T0,water:col.ice+col.vapor+col.liquid,liquid:col.liquid,ice:col.ice,vapor:col.vapor,geoHeatLeft:o.geology.heat};
 });
 const site={C:b.heatCapacityMJ*1e6,water:b.iceKgM2,salt:b.saltKgM2,dryMoles:b.dryGasMolM2};
 return {siteId,noImpact,index,geo,site,world,frames};
}
export function forced(ref,g,t){
 const age=t/K.day,d=Math.min(Math.floor(age),ref.frames.length-2),f=age-d,a=ref.frames[d],b=ref.frames[d+1];
 const sun=solarAt(ref.world.epoch,ref.world.epoch+t*1000),mu=sunlight(ref.geo.lat,ref.geo.lon,sun),hour=localSolarTime(ref.geo.lon,sun);
 const mix=k=>a[k]+(b[k]-a[k])*f,airK=mix('airK')+g.p.airSwingK*Math.cos((hour-g.p.airPeakHour)*Math.PI/12);
 // Keep same diurnal and seasonal phase as public map. Circular orbit is one
 // stated simplification, not a reconstruction of actual Earth-calendar weather.
 return {...directionForcing(g,{toa:586.2*Math.max(0,mu),airK,pressurePa:mix('pressurePa'),molarMassG:mix('molarMassG')}),pco2Pa:mix('pco2Pa'),mu,hour};
}
const r=x=>Math.round(x*1e9)/1e9, sum=a=>a.reduce((a,b)=>a+b,0);
function report(g,s,temperatureK){const a=snapshot(g,s);return {skinK:temperatureK,...a,depthBarycentreM:s.m.reduce((v,m,i)=>v+m*g.mid[i],0)/sum(s.m),
 maxPoreFillFraction:Math.max(...s.m.map((m,i)=>(m-s.l[i])/917/g.phiV[i]+s.l[i]/1000/g.phiV[i]))};}
const stats=()=>({steps:0,hoursLiquid:0,hoursLiquidUnderIllumination:0,hoursSupersaturatedLiquid:0,liquidPeakKg:0,liquidMinKg:Infinity,wettestDepthM:null,surfaceMinK:Infinity,surfaceMaxK:-Infinity,
 firstLiquidEndAge:null,lastLiquidEndAge:null,skinFrostRiskHours:0,firstCO2FrostRisk:null,domainUnknownHours:0,minCO2MarginK:Infinity,maxVaporDryPartialRatio:0,peakPoreFill:0,boundary:null});
function co2Frost(pPa){if(!(pPa>0))return null;const t=3182.48/(27.9546-Math.log(pPa));if(t>=125&&t<155)return t;
 const hi=3.494+1301.679/(6.81228-Math.log10(pPa/1e5));return hi>=154.26&&hi<=195.89?hi:null;}
export function run({ref,dt=450,options={},end=60,observeAge=null,fullLayers=true,observations=[],initOverride=null}){
 if(!Number.isInteger(86400/dt)||end<1||end>ref.frames.length-1||!Number.isInteger(end))throw Error('time grid');
 const g=grid(ref.site,options),s=initOverride?initOverride(g):initial(g,ref.frames[0].T),w=workspace(g);
 const windows=Object.fromEntries([[0,end],[0,Math.min(1,end)],[0,Math.min(30,end)],[0,Math.min(687,end)],[44,45],[57,58],[1585,Math.min(2272,end)],[end-1,end]].filter(([a,b])=>b>a&&b<=end).map(([a,b])=>[a+'-'+b,{begin:a,end:b,...stats(),flux:ledger(g,true)}]));
 const checkpoints={},want=new Set([0,1,7,30,44,45,57,58,65,68,100,365,687,1585,end]);
 const H0=energy(s),M0=mass(s);let maxWaterResidual=0,maxStepResidualJ=0,maxPhaseResidual=0,net=0,headNet=0,interfaceMaxResidual=0,energyCumulativeMaxJ=0,obs=observeAge===null?null:Math.floor(observeAge*K.day/dt),select=null;
 const capture=(where,force)=>{const a=report(g,s,surfaceK(g,s,force));if(!fullLayers)a.layers=a.layers.map(l=>[l.fromM,l.toM,l.temperatureK,l.brineWaterKgM2]);checkpoints[where]=a;};
 capture('0',forced(ref,g,0));
 const N=end*K.day/dt,traceTimes=new Set(observations.map(age=>Math.floor(age*K.day/dt)));
 for(let j=0;j<N;j++){
  const t=j*dt,f=forced(ref,g,t+dt*.5),Hprev=energy(s),Lprev=sum(s.l),vprev=sum(s.v);
  const oldHead=s.v[g.n],b=ledger(g,true);step(g,s,f,dt,b,w);check(s,g);
  const H=energy(s),M=mass(s),L=sum(s.l),v=sum(s.v),age=(t+dt)/K.day,skin=surfaceK(g,s,f);
  const ext=b.swAbsJ+b.lwAbsDownJ-b.lwUpJ+b.sensibleJ+b.bottomJ;net+=ext;
  maxStepResidualJ=Math.max(maxStepResidualJ,Math.abs((H-Hprev)-ext));maxWaterResidual=Math.max(maxWaterResidual,Math.abs(M-M0));
  maxPhaseResidual=Math.max(maxPhaseResidual,Math.abs((L-Lprev)-(b.meltKg-b.freezeKg-b.evaporateKg+b.condenseKg)),Math.abs((v-vprev)-(b.evaporateKg+b.sublimateKg-b.depositIceKg-b.condenseKg)));
  interfaceMaxResidual=Math.max(interfaceMaxResidual,Math.abs((s.v[g.n]-oldHead)-(b.headFromPoresKg-b.headToPoresKg)));energyCumulativeMaxJ=Math.max(energyCumulativeMaxJ,Math.abs((H-H0)-net));
  headNet+=b.headFromPoresKg-b.headToPoresKg;
  let unstable=false,deep=null,fill=0;
  for(let i=0;i<g.n;i++){const li=s.l[i],ice=s.m[i]-li;fill=Math.max(fill,(li/1000+ice/917)/g.phiV[i]);if(li>1e-6){deep=g.mid[i];const tf=K.T0-21.1/.233*Math.min(.233,g.salt[i]/(li+g.salt[i]));
    const ps=611.657*Math.exp(K.LV/K.Rv*(1/273.16-1/s.T[i])-K.LF/K.Rv*(1/tf-1/K.T0));unstable ||= ps>f.pressurePa;}}
  const fp=co2Frost(f.pco2Pa),frostRisk=fp!==null&&skin<fp,margin=fp===null?Infinity:skin-fp;
  for(const a of Object.values(windows)){if(t<a.begin*K.day||t>=a.end*K.day)continue;a.steps++;a.hoursLiquid+=L>=1e-6?dt/3600:0;a.hoursLiquidUnderIllumination+=L>=1e-6&&f.mu>0?dt/3600:0;a.hoursSupersaturatedLiquid+=unstable?dt/3600:0;
   a.liquidPeakKg=Math.max(a.liquidPeakKg,L);a.liquidMinKg=Math.min(a.liquidMinKg,L);if(deep!==null)a.wettestDepthM=Math.max(a.wettestDepthM??0,deep);
   a.surfaceMinK=Math.min(a.surfaceMinK,skin);a.surfaceMaxK=Math.max(a.surfaceMaxK,skin);if(L>=1e-6){a.firstLiquidEndAge??=age;a.lastLiquidEndAge=age;}
   if(frostRisk){a.skinFrostRiskHours+=dt/3600;a.firstCO2FrostRisk??=age;}if(fp===null)a.domainUnknownHours+=dt/3600;a.minCO2MarginK=Math.min(a.minCO2MarginK,margin);
   a.maxVaporDryPartialRatio=Math.max(a.maxVaporDryPartialRatio,b.maxEndPressureExcess);a.peakPoreFill=Math.max(a.peakPoreFill,fill);
   for(const key of Object.keys(b)){const x=b[key];if(typeof x==='number'){if(key==='maxEndPressureExcess'||key==='maxPoreVaporDryRatio')a.flux[key]=Math.max(a.flux[key],x);else a.flux[key]+=x;}
    else for(let i=0;i<x.length;i++)a.flux[key][i]+=x[i];}
  }
  if(want.has(age)||traceTimes.has(j+1))capture(String(age),f);
  if(j+1===obs){select={modelAge:age,requestedModelAge:observeAge,localSolarTimeH:f.hour,pressurePa:f.pressurePa,airK:f.airK,...report(g,s,skin)};
   if(!fullLayers)delete select.layers;}
 }
 for(const a of Object.values(windows)){for(const k of ['heatFaceJ','vaporFaceKg','condToVaporKg'])a.flux[k]=Array.from(a.flux[k]);
   a.canonicalEnd=ref.frames[a.end];a.canonicalBegin=ref.frames[a.begin];}
 return {site:ref.siteId,offlineNotWorld:true,noImpact:ref.noImpact,dt,depthM:g.D,layerCount:g.n,geometry:g.p,checkpoints,selected:select,windows,
  audit:{closureMassEndKg:mass(s)-M0,maxWaterResidualKg:maxWaterResidual,maxAbsoluteEnthalpyResidualPerStepJ:maxStepResidualJ,
   cumulativeClosureJ:(energy(s)-H0)-net,maxCumulativeEnthalpyResidualJ:energyCumulativeMaxJ,maxPhaseFlowResidualKg:maxPhaseResidual,
   maxHeadFaceResidualKg:interfaceMaxResidual,headClosureKg:s.v[g.n]-headNet,netExternalJ:net,initialColumnJ:H0,finalColumnJ:energy(s)}};
}
