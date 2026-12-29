// Pinned and deterministic; optional performance timing is separate.
import fs from 'node:fs';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
import {createWorld,SITES,DAY} from '../../frozen-v8/src/world.js';
import {createObservationClock} from '../../frozen-v8/src/observation-clock.js';
import {HYDROLOGY_SITES,stepHydrologyTimed} from '../../../../src/hydrology.js';
import {openingColumn} from '../../../../src/hydroclimate.js';
import {stepHydrologyCoupled} from '../../../../src/hydrology-coupled.js';
import {createCoupledWaterReplay} from '../../../../src/hydrology-coupled-replay.js';
import {fileURLToPath} from 'node:url';
const ASOF='2026-12-29T00:19:00.000Z',SEC=86400,LIQ=1e-6,WET=.025,KEYS=['ice','liquid','vapor','groundTempC'],FKEYS=['melt','freeze','evaporation','sublimation','deposition','condensation'];
const spec=JSON.parse(fs.readFileSync(new URL('../../frozen-v8/data/world.json',import.meta.url)));
const policy=JSON.parse(fs.readFileSync(new URL('../../frozen-v8/data/observation-clock.json',import.meta.url)));
const epoch=Date.parse(spec.epoch),clock=createObservationClock(epoch,policy);
const modelNow=clock.modelAtUtc(Date.parse(ASOF)),age=(modelNow-epoch)/DAY,ageDay=Math.floor(age),secsInDay=(age-ageDay)*SEC;
const D=Object.fromEntries(SITES.map(s=>[s.id,HYDROLOGY_SITES[s.id]]));
const sum=s=>s.ice+s.liquid+s.vapor;
const H=(p,s)=>p.heatCapacityMJ*s.groundTempC+.334*s.liquid+2.834*s.vapor;
const stable=1500,cap=36525,maxErr=(a,b)=>Math.max(a,Math.abs(b));
const close=(a,b,tol,msg)=>assert.ok(Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=tol,msg+' '+a+' ≠ '+b);
const modes=[
 ['old24',86400,stepHydrologyTimed,cap],['old3',10800,stepHydrologyTimed,stable],
 ['old45m',2700,stepHydrologyTimed,stable],['old5m',300,stepHydrologyTimed,stable],['old2p5m',150,stepHydrologyTimed,stable],
 ['q23day',86400,stepHydrologyCoupled,cap],['q23_6h',21600,stepHydrologyCoupled,stable],['q23_3h',10800,stepHydrologyCoupled,stable],
];
const baseline='old2p5m',nowStages=[...new Set([42,46,70,88,ageDay,ageDay+1,99,102,136,250,687,1250,stable,cap])].sort((a,b)=>a-b);
const state=s=>Object.fromEntries(KEYS.map(k=>[k,s[k]]));const zeroObj=()=>Object.fromEntries(FKEYS.map(k=>[k,0]));
const emptyMetric=()=>Object.fromEntries(['liquid','vapor','groundTempC'].map(k=>[k,{max:0,age:0,sum:0}]));
function audit(a,b,p,G,start){
 const s=b.state,X=b.diagnostics,f=b.flows;
 const dq=s.liquid-a.liquid,di=s.ice-a.ice,dv=s.vapor-a.vapor;
 assert.ok(Object.values(s).every(Number.isFinite)&&s.groundTempC>-273.15&&s.liquid>=0&&s.ice>=0&&s.vapor>=0);
 G.maxMass=maxErr(G.maxMass,sum(s)-sum(start));
 G.maxStepEnergy=maxErr(G.maxStepEnergy,H(p,s)-H(p,a)-X.boundaryHeatMJ);G.heat+=X.boundaryHeatMJ;
 G.maxIntegratedEnergy=maxErr(G.maxIntegratedEnergy,H(p,s)-H(p,start)-G.heat);
 G.maxFlow=Math.max(G.maxFlow,Math.abs(dq-f.melt+f.freeze+f.evaporation-f.condensation),Math.abs(di+f.melt-f.freeze+f.sublimation-f.deposition),Math.abs(dv-f.evaporation-f.sublimation+f.deposition+f.condensation));
 G.maxLatent=maxErr(G.maxLatent,.334*(f.melt-f.freeze)+2.5*(f.evaporation-f.condensation)+2.834*(f.sublimation-f.deposition)-X.latentHeatMJ);
 assert.equal(X.saltTotal,p.saltKgM2);assert.ok(X.saltDissolved>=0&&X.saltDissolved<=p.saltKgM2);
 for(const k of FKEYS){assert.ok(Number.isFinite(f[k])&&f[k]>=0);G.flows[k]+=f[k];}
}
const touch=(r,key,on,day)=>{if(on){r['first'+key]??=day;r['last'+key]=day;}};
const setup=()=>({firstLiquid:null,lastLiquid:null,firstExposed:null,lastExposed:null,firstWet:null,lastWet:null,maxLiquid:0,maxLiquidAge:0,states:{},flows:zeroObj(),maxMass:0,maxStepEnergy:0,maxIntegratedEnergy:0,maxLatent:0,maxFlow:0,heat:0});
function metric(M,s,truth,day){for(const k of Object.keys(M)){const d=Math.abs(s[k]-truth[k]);if(d>M[k].max){M[k].max=d;M[k].age=day;}M[k].sum+=d;}}
export function run(){
 const w=createWorld(spec),init=w.sample(epoch),starts=SITES.map((g,i)=>state(openingColumn({...init.sites[i],complexity:0},g,0,init.temp)));
 const S={},logs={},M={},MN={},now={},hash=createHash('sha256');let frozenNow;
 const thresholdMasks=Object.fromEntries(['old24','old2p5m'].map(k=>[k,Object.fromEntries(SITES.map(g=>[g.id,Object.fromEntries(['liquid','exposed','wet'].map(t=>[t,{count:0,firstFew:[]}]))]))]));
 for(const [id] of modes){S[id]=starts.map(s=>({...s}));logs[id]=Object.fromEntries(SITES.map(g=>[g.id,setup()]));M[id]=Object.fromEntries(SITES.map(g=>[g.id,emptyMetric()]));MN[id]=Object.fromEntries(SITES.map(g=>[g.id,emptyMetric()]));now[id]={};}
 for(let day=0;day<cap;day++){
  const snap=w.sample(epoch+day*DAY);assert.ok(snap.sites.every(s=>s.life===0&&!s.settled));
  const fc=snap.daily.regions.map(r=>[r.localTemp,r.localPressureMbar]);hash.update(JSON.stringify([day,fc]));
  for(const [id,dt,step,limit] of modes){
   if(day>=limit)continue;
   for(let j=0;j<3;j++){
    const site=SITES[j].id,p=D[site],E={siteId:site,liquidus:'bodnar-1993',localTempC:fc[j][0],pressureMbar:fc[j][1]},G=logs[id][site];
    let a=S[id][j],last;
    if(id==='old24'){for(const k of KEYS)close(a[k],snap.hydrology.sites[j][k],1e-8,'24h separate ledger != frozen VIII');}
    for(let t=0;t<SEC;t+=dt){
     if(day===ageDay&&t<=secsInDay&&secsInDay<t+dt){
      const frac=secsInDay-t,partial=frac===0?a:step(a,E,frac).state;
      now[id][site]=state(partial);
     }
     last=step(a,E,dt);audit(a,last,p,G,starts[j]);a=last.state;
    }
    S[id][j]=a;const d=day+1;
    touch(G,'Liquid',a.liquid>=LIQ,d);touch(G,'Exposed',Math.max(0,a.liquid-p.poreRetentionKgM2)>LIQ,d);touch(G,'Wet',last.coverage>=WET,d);
    if(a.liquid>G.maxLiquid){G.maxLiquid=a.liquid;G.maxLiquidAge=d;}if(nowStages.includes(d))G.states[d]=state(a);
   }
  }
  for(const id of ['old24','old2p5m'])if(id==='old24'||day<stable)for(let j=0;j<3;j++){
   const site=SITES[j].id,p=D[site],v=S[id][j].liquid,q=S.q23day[j].liquid;
   const flags=l=>[l>=LIQ,Math.max(0,l-p.poreRetentionKgM2)>LIQ,Math.min(p.maxWetFraction,Math.max(0,l-p.poreRetentionKgM2)/p.filmDepthKgM2)>=WET];
   const F=flags(v),G=flags(q);
   ['liquid','exposed','wet'].forEach((t,k)=>{if(F[k]!==G[k]){const n=thresholdMasks[id][site][t];n.count++;if(n.firstFew.length<10)n.firstFew.push({day:day+1,source:F[k],candidate:G[k]});}});
  }
  if(day<stable)for(const [id] of modes)for(let j=0;j<3;j++){metric(M[id][SITES[j].id],S[id][j],S[baseline][j],day+1);if(day<ageDay)metric(MN[id][SITES[j].id],S[id][j],S[baseline][j],day+1);}
  if(day===ageDay){const a=w.sample(modelNow);frozenNow={temp:a.temp,pressure:a.pressure,oxygenMbar:a.oxygenMbar,geology:a.geology,sites:Object.fromEntries(SITES.map((g,i)=>[g.id,state(a.hydrology.sites[i])]))};}
 }
 const closeNow=createCoupledWaterReplay(spec).sampleAge(age);for(const g of SITES)for(const k of KEYS)close(closeNow.sites[g.id][k],now.q23day[g.id][k],1e-9,'public scientific sample API disagrees');
 const maxResidual=Math.max(...Object.values(logs).flatMap(L=>Object.values(L).flatMap(g=>[g.maxMass,g.maxStepEnergy,g.maxIntegratedEnergy,g.maxFlow,g.maxLatent])));
 assert.ok(maxResidual<1e-8,'failed mass/energy/flow gates');
 const criterion=Object.fromEntries(SITES.map(g=>{const site=g.id,o=M.old24[site],f=M.q23day[site],limit=Math.max(.005,.25*o.liquid.max);
 return [site,{limitKg:limit,achievedKg:f.liquid.max,pass:f.liquid.max<=limit,comparedAgainst:baseline,
 sameFirstLiquid:logs.q23day[site].firstLiquid===logs.old24[site].firstLiquid,sameFirstExposed:logs.q23day[site].firstExposed===logs.old24[site].firstExposed,sameFirstWet:logs.q23day[site].firstWet===logs.old24[site].firstWet,
 sameLastLiquid:logs.q23day[site].lastLiquid===logs.old24[site].lastLiquid,sameLastExposed:logs.q23day[site].lastExposed===logs.old24[site].lastExposed,sameLastWet:logs.q23day[site].lastWet===logs.old24[site].lastWet}];}));
 return {schema:1,baselineHead:'ff725005378f0ff706721caa04878fb2e076ef10',asOfUtc:ASOF,ageModelEarthDays:age,fullRefinedWindow:stable,dayCandidateTail:cap,heldDailyForcingSHA256:hash.digest('hex'),dailyThresholdDifferencesFromQ23:thresholdMasks,modeHorizons:Object.fromEntries(modes.map(([id,,_,lim])=>[id,lim])),maxResidual,criterion,nowPartialBySolver:now,oldPublishedNowLinearInterpolation:frozenNow,errorsToOld2p5minAtDailyEndpoints:M,errorsThroughLastCompletedAsOfDay:MN,sitesByMethod:logs};
}
if(process.argv[1]===fileURLToPath(import.meta.url))process.stdout.write(JSON.stringify(run(),null,2)+'\n');
