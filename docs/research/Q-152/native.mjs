import {advance,sealedCapacity} from '../Q-26/solver/infiltration.mjs';
import {warmFluid,pureVaporPa} from '../Q-26/solver/fluid.mjs';
import readline from 'node:readline';
const rl=readline.createInterface({input:process.stdin,crlfDelay:Infinity});
for await (const l of rl) {
 try {
 const xs=JSON.parse(l);const out=xs.map(x=>{
  const {T,area,pond,water,pore,pressure,k,Pc,dt,mode}=x;
  if(water===0)return {reason:'no-liquid-donor',dm:0,front:pore/(area*.25*1000),pore,gate:null,staticLimitKg:0};
  const f=warmFluid(T-273.15,0);
  if(!f)return {reason:'fluid-temperature-domain',dm:0,front:pore/(area*.25*1000),pore,gate:null,staticLimitKg:0};
  // Keep the existing Q80 bulk geometry density 1000 exactly; only use the
  // Q26 pure water viscosity interpolation, not variable density in pore ledgers.
  const p={areaM2:area,pondAreaM2:pond,depthM:.1,deltaTheta:.25,viscosityPaS:f.viscosityPaS,densityKgM3:1000,ambientPa:pressure,permeabilityM2:k,gravityMS2:3.71,capillaryPa:Pc,vaporPa:pureVaporPa(T-273.15),allowUnsupportedTension:false,connected:mode!=='off'};
  const s={frontM:pore/(area*.25*1000),receiverWaterKg:pore,donorWaterKg:water};
  if(mode==='sealed'){
   const v=area*.25*.1-pore/1000;const r=sealedCapacity(s,p,v);
   return {reason:'sealed-static-only',dm:0,front:s.frontM,pore,gate:r.gate,staticLimitKg:1000*r.maxSolutionM3,staticPressurePa:r.gasPressureAtLimitPa,staticPressureResidualPa:r.pressureResidualPa??null,viscosity:f.viscosityPaS};
  }
  const r=advance(s,p,dt);
  return {reason:r.reason,dm:r.transferredWaterKg,front:r.frontM,pore:r.receiverWaterKg,gate:r.gate,staticLimitKg:0,viscosity:f.viscosityPaS,usedSeconds:r.usedSeconds,headBeforeM:r.headBeforeM,headAfterM:r.headAfterM};
 }); console.log(JSON.stringify({ok:true,out}));
 }catch(e){console.log(JSON.stringify({ok:false,error:String(e)}))}
}
