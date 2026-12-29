// Q23 research entry point. No imports from this file into published world/UI/cache.
import {createWorld,DAY,SITES} from './world.js';
import {openingColumn} from './hydroclimate.js';
import {stepHydrologyCoupled} from './hydrology-coupled.js';
const SECONDS=86400;
export function createCoupledWaterReplay(worldSpec,{stepSeconds=SECONDS}={}){
 if(worldSpec?.chapters?.length!==1||worldSpec.chapters[0].engine!=='climate-v8'||worldSpec.chapters[0].fromDay!==0)
   throw RangeError('Q23 requires one VIII epoch from genesis; no mixed-history migration');
 if(!Number.isInteger(stepSeconds)||stepSeconds<900||stepSeconds>SECONDS||SECONDS%stepSeconds!==0)
   throw RangeError('Q23 step must divide an Earth day and be ≥900 s');
 const weather=createWorld(worldSpec),epoch=weather.epoch;
 const start=SITES.map(g=>{const x=openingColumn({water:0,life:0,complexity:0,settled:false},g,0,worldSpec.genesis.temperatureC);return {ice:x.ice,liquid:x.liquid,vapor:x.vapor,groundTempC:x.groundTempC};});
 const frames=[start];
 function advance(day,old,elapsed){
   if(elapsed===0)return old;
   const f=weather.sample(epoch+day*DAY).daily.regions;
   return SITES.map((g,i)=>{
     const E={siteId:g.id,liquidus:'bodnar-1993',localTempC:f[i].localTemp,pressureMbar:f[i].localPressureMbar};
     let s=old[i];
     for(let t=0;t<elapsed;t+=stepSeconds)s=stepHydrologyCoupled(s,E,Math.min(stepSeconds,elapsed-t)).state;
     return s;
   });
 }
 return Object.freeze({sampleAge(age){
   if(!Number.isFinite(age)||age<0||age>36525)throw RangeError('Q23 age outside [0,36525] model Earth days');
   const d=Math.floor(age);
   while(frames.length<=d){const k=frames.length-1;frames.push(advance(k,frames[k],SECONDS));}
   // Do not interpolate a liquid age from a precomputed end-of-day state or expose a future event.
   // As in Q21, prescribed atmospheric forcing is the canonical daily endpoint, held constant.
   const s=advance(d,frames[d],(age-d)*SECONDS);
   return {scope:'experimental-only-q23',age,stepSeconds,boundary:'held-daily-viii',sites:Object.fromEntries(SITES.map((g,i)=>[g.id,{...s[i]}]))};
 }});
}
