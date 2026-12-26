// Diagnostic replay, deliberately outside createWorld. It consumes saved v1
// forcing and never supplies an opening state to a later simulation step.
import {SITES} from './world.js';
import {localWaterStep,observeWater} from './hydroclimate.js';

/** Only the first, dry, one-day v1 -> phase-accounting transition is supported.
 * Never silently reconstruct wet historical sites or invent their water mass.
 * No assumed gas mixture: omitting meanMolarMass selects the documented CO2
 * scale-height approximation (R = 188.9 J/(kg·K)) at every early timestamp.
 */
export function createWaterReplay(world,spec){
 const next=spec?.chapters?.[1];
 if(spec?.chapters?.[0]?.engine!=='climate-v1'||next?.fromDay!==1||!['climate-v4','climate-v5'].includes(next.engine))return null;
 const a=world.sample(world.epoch),d=a.daily;
 if(a.day!==0||a.hydrology||d.engine!=='climate-v1'||!SITES.every((_,i)=>a.sites[i].water===0&&a.sites[i].life===0&&!a.sites[i].settled&&d.regions[i].waterAfter===0&&d.regions[i].lifePp===0))return null;
 const columns=SITES.map((g,i)=>localWaterStep({...a.sites[i],complexity:0},g,0,a.temp,d.tempAfter,d.pressureAfter));
 if(columns.some((x,i)=>x.local!==d.regions[i].localTemp||x.column.liquid!==0||x.water!==0||x.life!==0))return null;
 const rule=next.engine==='climate-v4'?'IV':'V';
 return Object.freeze({rule,
  // This is the endpoint of the hypothetical step, not a second canonical record at V.
  endVapor:i=>columns[i]?.column.vapor,
  column(s,i){
   if(!columns[i]||s?.hydrology||s?.daily?.engine!=='climate-v1'||s.day!==0||!(s.age>=0&&s.age<1))return null;
   // Same interpolation as the live hydrology instrument, at the exact
   // selected fraction and actual archived instantaneous global T and P.
   return observeWater(columns[i],SITES[i],s.age,0,s.temp,s.pressure);
  }
 });
}
