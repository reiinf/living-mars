// Offline counterfactual only. Never loaded by the site; no live events or writes.
// Usage from project root: node scripts/clock-scenarios.mjs
import {readFileSync} from 'node:fs';
import {createWorld,DAY} from '../src/world.js';
import {createObservationClock} from '../src/observation-clock.js';
const at=f=>JSON.parse(readFileSync(new URL('../data/'+f,import.meta.url)));
const w=createWorld(JSON.parse(readFileSync(new URL('../tests/pre-energy-world.json',import.meta.url)))),base=at('observation-clock.json'),epoch=w.epoch;
const utc=d=>new Date(d).toISOString();
const rows=[];
for(const rate of [1,3,7,10,20,30,50]){
 const c=createObservationClock(epoch,{...base,initialRate:rate,changes:[]});
 const s=w.sample(c.modelAtUtc(epoch+7*DAY)),h=s.hydrology.sites[1];
 rows.push({rate,modelDays:s.age,tC:+s.temp.toFixed(3),pMbar:+s.pressure.toFixed(3),
   'Hellas kg/m² liquid':+h.liquid.toFixed(3),'wet % of column':+(100*h.coverage).toFixed(3),
   'real days to liquid record':+(44/rate).toFixed(3),'real days to wet record':+(68/rate).toFixed(3)});
}
console.log('Frozen climate-v5 forecast: seven Earth days after epoch, not an observation or an event promise.');console.table(rows);
const current=createObservationClock(epoch,base),long=w.sample(epoch+1800*DAY);
for(const n of long.notes)console.log(n.key,'age',n.day,'UI day',n.day+1,utc(current.firstUtc(epoch+n.day*DAY)));
