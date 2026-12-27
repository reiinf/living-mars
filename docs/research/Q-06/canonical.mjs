/** Independent baseline for the actual public 0.9.13 entry. Full daily water
 * ledgers are read at their *opening* age, and checked against the next endpoint.
 * Every number is normalized to the exact declared footprint = 1 m²/site.
 */
import fs from 'node:fs';
import {resolve,dirname} from 'node:path';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
const home=dirname(fileURLToPath(import.meta.url)),root=resolve(process.argv[2]??(fs.existsSync(resolve(home,'../Q-07/living-mars/src/world.js'))?resolve(home,'../Q-07/living-mars'):null)??(fs.existsSync(resolve(home,'../living-mars/src/world.js'))?resolve(home,'../living-mars'):resolve(home,'../../..')));
const utc=process.argv[3]??'2026-12-27T05:10:00Z';
const read=f=>fs.readFileSync(resolve(root,f),'utf8'),mod=f=>import(pathToFileURL(resolve(root,'src',f)).href);
const hash=x=>createHash('sha256').update(x).digest('hex');
const spec=JSON.parse(read('data/world.json')),clockSpec=JSON.parse(read('data/observation-clock.json'));
const {createWorld,DAY,SITES}=await mod('world.js'),{createObservationClock}=await mod('observation-clock.js'),{HYDROLOGY_SITES}=await mod('hydrology.js'),
 {solarAt,estimateTemperature}=await mod('solar.js'),{regionWeather}=await mod('observation.js'),
 {createIntervalObserver}=await mod('observation-window.js'),{compareObservations}=await mod('comparison.js');
assert.equal(spec.chapters[0].engine,'climate-v6');assert.equal(spec.chapters[0].fromDay,0);assert.equal(clockSpec.initialRate,30);
const w=createWorld(spec),c=createObservationClock(w.epoch,clockSpec),sample=d=>w.sample(w.epoch+d*DAY);
const close=(a,b,tol,msg)=>assert(Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=tol,msg+' '+a+' vs '+b);
const profiles=SITES.map(s=>HYDROLOGY_SITES[s.id]),H=(h,i)=>1e6*profiles[i].heatCapacityMJ*h.groundTempC+334000*h.liquid+2834000*h.vapor;
const readState=(s,ms)=>({age:s.age,dayLabel:s.day+1,utc:new Date(c.firstUtc(ms)).toISOString(),meanC:s.temp,pressureMbar:s.pressure,pCO2Mbar:s.atmosphere.diagnostics.species.co2.partialMbar,
 gasRemainingMbarEq:s.geology.gas,heatRemainingDegreeEq:s.geology.heat,sites:s.hydrology.sites.map((h,i)=>{
  const d=h.diagnostics,g=SITES[i],sun=solarAt(w.epoch,ms),t=estimateTemperature(s,g.lat,g.lon,sun),display=regionWeather(s,i,'temperature',sun);
  assert.equal(display.surfaceC,t.temperature);assert.equal(display.temperature,d.localTempC);
  return {id:g.id,iceKg:h.ice,liquidWaterKg:h.liquid,vaporKg:h.vapor,poreRetainedKg:d.poreRetainedKgM2,exposedLiquidKg:d.exposedLiquidKgM2,coverage:h.coverage,
    saltKg:d.saltTotal,dissolvedSaltKg:d.saltDissolved,aw:d.waterActivity,liquidusC:d.meltPointC,canRetain:d.bulkCanRetainLiquid,
    TmapC:t.temperature,TmediumC:d.localTempC,TgroundC:h.groundTempC,groundEnthalpyJ:H(h,i),localPressureMbar:d.localPressureMbar,waterPartialMbar:d.vaporPartialMbar,
    phase:t.phase,localSolarHours:t.localTime,openingLiquidEndpoints:h.readiness.liquidEndpoints};
 }),journal:s.notes.map(x=>({day:x.day,key:x.key}))});
const init=sample(0),ledgers=SITES.map((s,i)=>({
 id:s.id,areaM2:1,profile:profiles[i],openingH_J:H(init.hydrology.sites[i],i),lastH_J:null,
 maxStockResidualKg:0,maxStepResidualKg:0,maxStepResidualJ:0,maxLatentResidualJ:0,cumulativeBoundaryInJ:0,cumulativeBoundaryOutJ:0,
 cumulativeBoundaryNetJ:0,cumulativeBoundaryClosureJ:0,grossPhaseKg:{melt:0,freeze:0,sublimation:0,evaporation:0,deposition:0,condensation:0},
 firstLiquid:null,lastLiquid:null,firstExposed:null,lastExposed:null,firstWet:null,lastWet:null,maxLiquid:{kg:-1},maxCoverage:{fraction:-1}
}));
const pick=new Set([0,43,44,45,47,65,68,88,179,365,687,1585,3652,36525]),checkpoints=[],floor=1e-6;
const record=(o,key,value,d,criterion)=>{if(criterion(value)){o['first'+key]??=d;o['last'+key]=d;}};
const checkStocks=(state,d,{endpoint})=>{
 for(const [i,h] of state.hydrology.sites.entries()){
  const x=ledgers[i];assert([h.ice,h.liquid,h.vapor].every(n=>Number.isFinite(n)&&n>=0));
  const m=h.ice+h.liquid+h.vapor;
  x.maxStockResidualKg=Math.max(x.maxStockResidualKg,Math.abs(m-x.profile.iceKgM2));
  close(m,x.profile.iceKgM2,1e-9,'finite H2O at age '+d+' '+x.id);
  close(h.diagnostics.saltTotal,x.profile.saltKgM2,1e-12,'finite salt');
  close(h.diagnostics.poreRetainedKgM2+h.diagnostics.exposedLiquidKgM2,h.liquid,1e-12,'pore+exposed');
  assert(!state.sites[i].life&&!state.sites[i].settled&&state.geochemistry.sites[i].seedEnabled===false&&state.geochemistry.sites[i].ready===null);
  if(endpoint){
   record(x,'Liquid',h.liquid,d,v=>v>=floor);record(x,'Exposed',h.diagnostics.exposedLiquidKgM2,d,v=>v>=floor);
   record(x,'Wet',h.coverage,d,v=>v>=.025);
   if(h.liquid>x.maxLiquid.kg)x.maxLiquid={kg:h.liquid,age:d};
   if(h.coverage>x.maxCoverage.fraction)x.maxCoverage={fraction:h.coverage,age:d};
  }
 }
 assert(state.notes.every(n=>n.day<=d),'future journal');
};
let opening=init;
for(let d=0;d<=36525;d++){
 const curr=d===0?opening:sample(d);checkStocks(curr,d,{endpoint:true});
 if(d>0){
  for(const [i,h] of opening.hydrology.sites.entries()){
   const end=curr.hydrology.sites[i],x=ledgers[i],f=h.flows,E=h.energy;
   const dI=f.freeze+f.deposition-f.melt-f.sublimation,dL=f.melt+f.condensation-f.freeze-f.evaporation,
     dV=f.sublimation+f.evaporation-f.deposition-f.condensation;
   const predicted=[h.ice+dI,h.liquid+dL,h.vapor+dV],actual=[end.ice,end.liquid,end.vapor];
   predicted.forEach((v,j)=>{x.maxStepResidualKg=Math.max(x.maxStepResidualKg,Math.abs(v-actual[j]));close(v,actual[j],1e-9,'phase flow to closing age '+d);});
   const latent=334000*dL+2834000*dV,
     residual=H(end,i)-H(h,i)-1e6*E.boundaryHeatMJ;
   x.maxStepResidualJ=Math.max(x.maxStepResidualJ,Math.abs(residual));
   x.maxLatentResidualJ=Math.max(x.maxLatentResidualJ,Math.abs(latent-1e6*E.latentHeatMJ));
   close(residual,0,1e-5,'physical phase+ground enthalpy');close(latent,E.latentHeatMJ*1e6,1e-5,'independent flow latent closure');
   x.cumulativeBoundaryInJ+=Math.max(0,E.boundaryHeatMJ*1e6);x.cumulativeBoundaryOutJ+=Math.max(0,-E.boundaryHeatMJ*1e6);x.cumulativeBoundaryNetJ+=E.boundaryHeatMJ*1e6;
   for(const k of Object.keys(x.grossPhaseKg)){assert(f[k]>=0);x.grossPhaseKg[k]+=f[k];}
   x.lastH_J=H(end,i);
  }
  if(d<=181||pick.has(d)){
   const mid=sample(d-.25);checkStocks(mid,d-.25,{endpoint:false});
   for(const [i,h] of mid.hydrology.sites.entries()){
    const a=opening.hydrology.sites[i],b=curr.hydrology.sites[i];
    for(const k of ['ice','liquid','vapor','groundTempC'])close(h[k],a[k]+.75*(b[k]-a[k]),1e-9,'fractional V6 interpolation');
    close(H(h,i)-H(a,i),.75*a.energy.boundaryHeatMJ*1e6,1e-5,'fractional enthalpy only proportional, not entire future ledger');
    assert.deepEqual(h.energy,a.energy); // explicitly full d-1->d, NOT elapsed energy
   }
  }
 }
 if(pick.has(d))checkpoints.push(readState(curr,w.epoch+d*DAY));
 opening=curr;
}
const timings=d=>d==null?null:{age:d,utc:new Date(c.firstUtc(w.epoch+d*DAY)).toISOString()};
for(const x of ledgers){
 for(const key of ['firstLiquid','lastLiquid','firstExposed','lastExposed','firstWet','lastWet'])x[key]=timings(x[key]);
 x.cumulativeBoundaryClosureJ=x.lastH_J-x.openingH_J-x.cumulativeBoundaryNetJ;
 close(x.cumulativeBoundaryClosureJ,0,.001,'cumulative net heat (not gross in-out roundoff)');
}
const now=Date.parse(utc);assert(Number.isFinite(now)&&utc.endsWith('Z'));const ms=c.modelAtUtc(now);
const obs=w.sample(ms),live=readState(obs,ms),fresh=createWorld(spec);
assert.deepEqual(obs,fresh.sample(ms));assert.deepEqual(sample(43.125),fresh.sample(w.epoch+43.125*DAY));
const interval=createIntervalObserver(w,c),int=interval(ms,now,{detail:true,live:true});assert.deepEqual(int,interval(ms,now,{detail:true,live:false}));
const ab=compareObservations(w.sample(int.start),c.asOfUtc(int.start),obs,c.asOfUtc(ms),1);
close(ab.core.find(k=>k.id==='pressure').delta,int.global.pressure,1e-12,'A/B interval matches selected P');
const liquid44=sample(44).hydrology.sites[1].liquid,firstInterpolatedAge=43+floor/liquid44;
assert(!sample(firstInterpolatedAge).notes.some(n=>n.key==='column-liquid-1'));
const area=4*Math.PI*3389500**2,openingKg=profiles.reduce((sum,p)=>sum+p.iceKgM2,0),kgPerMbarEq=100*area/3.71;
console.log(JSON.stringify({version:JSON.parse(read('package.json')).version,configSha256:hash(read('data/world.json')),clockSha256:hash(read('data/observation-clock.json')),
 openingKg,areaM2:area,kgPerMbarEq,threePatchesAsGlobalMbarEq:openingKg/kgPerMbarEq,utc,live,
 firstInterpolatedTrace:{age:firstInterpolatedAge,utc:new Date(c.firstUtc(w.epoch+firstInterpolatedAge*DAY)).toISOString(),method:'linear archival interpolation, not a resolved physical crossing or journal event'},
 interval:{startAge:(int.start-w.epoch)/DAY,endAge:(int.end-w.epoch)/DAY,modelDays:int.modelMs/DAY,realHours:int.realMs/3600000},
 endpointsChecked:36526,ledgers,checkpoints},null,2));
