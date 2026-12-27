// Independently reads actual world snapshots, not solver diagnostics for end mass or heat.
// node docs/research/Q-08/nacl-v7-check.mjs [36525] — model Earth days, not sols.
import assert from 'node:assert/strict';import fs from 'node:fs';import path from 'node:path';import {fileURLToPath} from 'node:url';
import {createWorld,DAY,SITES} from '../../../src/world.js';import {HYDROLOGY_SITES} from '../../../src/hydrology.js';import {createObservationClock} from '../../../src/observation-clock.js';
const read=n=>JSON.parse(fs.readFileSync(new URL('../../../data/'+n,import.meta.url)));
export function audit(days=36525){
 if(!Number.isInteger(days)||days<1||days>36525)throw RangeError('1…36525 Earth-days');
 const spec6=JSON.parse(fs.readFileSync(new URL('./v6-world.json',import.meta.url))),spec7=read('world-v7-candidate.json');assert.equal(spec6.chapters[0].engine,'climate-v6');assert.equal(spec7.chapters[0].engine,'climate-v7');
 const a=createWorld(spec6),b=createWorld(spec7);assert.equal(a.epoch,b.epoch);
 const clock=createObservationClock(a.epoch,read('observation-clock.json'));
 const modelMs=i=>a.epoch+i*DAY,event=(age,frame)=>({age,fullFrame:frame,UTC:new Date(clock.firstUtc(modelMs(age))).toISOString()});
 const energies=Array(3).fill(0),start=Array(3).fill(0),pools=[8,24,2],salt=[.12,.24,.025],previous={VII:null,VI:null},ev={VI:[{},{},{}],VII:[{},{},{}]},max={waterKg:0,saltKg:0,perStepHeatJ:0,cumulativeHeatJ:0,TdifferenceK:0,pressureDifferenceMbar:0,pO2differenceMbar:0,absGlobalCO2deltaMbar:0};let final=null;
 const energy=(s,p)=>p.heatCapacityMJ*s.groundTempC+.334*s.liquid+2.834*s.vapor;
 for(let d=0;d<=days;d++){
  const six=a.sample(modelMs(d)),seven=b.sample(modelMs(d));const gas=s=>s.atmosphere.diagnostics.species.co2.partialMbar;
  for(const [k,v] of [['TdifferenceK',seven.temp-six.temp],['pressureDifferenceMbar',seven.pressure-six.pressure],['pO2differenceMbar',seven.oxygenMbar-six.oxygenMbar],['absGlobalCO2deltaMbar',gas(seven)-gas(six)]])max[k]=Math.max(max[k],Math.abs(v));
  for(let i=0;i<3;i++){const c=seven.hydrology.sites[i],p=HYDROLOGY_SITES[SITES[i].id],ch=seven.geochemistry.sites[i],E=energy(c,p);
   assert([c.ice,c.liquid,c.vapor,ch.saltTotalKgM2,ch.undissolvedSaltKgM2,ch.dissolvedSaltKgM2].every(v=>Number.isFinite(v)&&v>=0));
   assert(Number.isFinite(E));assert(seven.sites[i].life===0&&ch.redoxAvailable===null);
   max.waterKg=Math.max(max.waterKg,Math.abs(c.ice+c.liquid+c.vapor-pools[i]));max.saltKg=Math.max(max.saltKg,Math.abs(ch.dissolvedSaltKgM2+ch.undissolvedSaltKgM2-salt[i]));
   if(d===0)start[i]=E;else{
    const before=previous.VII.hydrology.sites[i],Tbound=c.diagnostics.localTempC;
    // Compute signed heat independently from endpoint forcing and OLD state.
    const Q=p.heatCapacityMJ*(Tbound-before.groundTempC)*(-Math.expm1(-p.conductanceWPerK*.0864/p.heatCapacityMJ));energies[i]+=Q;
    max.perStepHeatJ=Math.max(max.perStepHeatJ,Math.abs(E-energy(before,p)-Q)*1e6);
    max.cumulativeHeatJ=Math.max(max.cumulativeHeatJ,Math.abs(E-start[i]-energies[i])*1e6);
   }
   for(const [name,s] of [['VI',six],['VII',seven]]){
    const was=previous[name]?.hydrology.sites[i].liquid;if(was===undefined)continue;const now=s.hydrology.sites[i].liquid,reg=ev[name][i];
    for(const [m,threshold] of Object.entries({oneMgLiquid:1e-6,oneMgOutside:p.poreRetentionKgM2+1e-6,twoAndHalfPercent:p.poreRetentionKgM2+.025*p.filmDepthKgM2}))
     if(!reg[m]&&was<threshold&&now>=threshold)reg[m]=event(d-1+(threshold-was)/(now-was),d);
   }
  }
  previous.VII=seven;previous.VI=six;
  if(d===days)final={tempC:seven.temp,pressureMbar:seven.pressure,pO2Mbar:seven.oxygenMbar,gasClosure:seven.atmosphere.diagnostics.totals,
   waters:seven.hydrology.sites.map(({ice,liquid,vapor})=>({ice,liquid,vapor}))};
 }
 assert(max.waterKg<1e-9&&max.saltKg<1e-12&&max.perStepHeatJ<2e-6&&max.cumulativeHeatJ<.001);
 return {scope:'noncanonical integrated V7 and V6 comparison; epoch, seed, gas/heat stocks, public V6 and time unchanged',days,max,events:ev,final};
}
if(process.argv[1]&&path.resolve(process.argv[1])===fileURLToPath(import.meta.url))console.log(JSON.stringify(audit(process.argv[2]?+process.argv[2]:36525),null,2));
