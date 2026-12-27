// Laboratory only; no browser imports, network, writes, wall clock or new world events.
// Run: node docs/research/V-04-visible-progress.mjs [age-at-switch, default 1]
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';
import {createWorld,DAY,SITES} from '../../src/world.js';
import {LIQUID_REPORT_FLOOR} from '../../src/hydroclimate.js';

const file = new URL('../../tests/pre-energy-world.json', import.meta.url);
const endAge=1825; // finite design audit; absence after/before this window is not proven
const round=(x,places=5)=>+x.toFixed(places);
const thresholds={
  vapor1mg:    c=>c.vapor>=1e-6,
  liquid1mg:   c=>c.liquid>=LIQUID_REPORT_FLOOR,
  exposed1mg:  c=>c.diagnostics.exposedLiquidKgM2>=1e-6,
  wet2pt5pct:  c=>c.coverage>=.025,
};
const finite=(x)=>Number.isFinite(x)&&x>=0;

export function probe(spec,anchor=1) {
  assert.ok(finite(anchor)&&anchor<=endAge-300,'anchor must leave room for all 30-day tests');
  const w=createWorld(spec), at=age=>w.sample(w.epoch+age*DAY);
  const start=at(anchor), openingDay=spec.chapters.find(c=>['climate-v4','climate-v5'].includes(c.engine))?.fromDay;
  assert.ok(Number.isInteger(openingDay)&&openingDay<=endAge,'requires a canonical hydrology chapter');
  const columnsAt=(s)=>s.hydrology?.sites??null;
  const opening=columnsAt(at(openingDay)).map(c=>c.ice+c.liquid+c.vapor);
  const speeds=[1,7,10], horizons=[7,30]; const comparisons=[];
  for(const days of horizons) for(const speed of speeds) {
    // All multipliers query the SAME canonical samples. No rescaling of rates/energy transfers.
    const age=anchor+days*speed, s=at(age);
    comparisons.push({wallDays:days,speed,modelAgeDays:age,meanTempC:round(s.temp),pressureMbar:round(s.pressure),
      sites:columnsAt(s)?.map((c,i)=>({id:SITES[i].id,iceKgM2:round(c.ice),vaporGm2:round(c.vapor*1000),
        allLiquidKgM2:round(c.liquid),inPoresKgM2:round(c.diagnostics.poreRetainedKgM2),
        exposedKgM2:round(c.diagnostics.exposedLiquidKgM2),wetPctOfSquareMeter:round(c.coverage*100)}))??null});
  }
  const metrics=SITES.map(({id})=>({id,first:{},last:{},maxLiquidKgM2:0,maxExposedKgM2:0}));
  let maxMassBalanceError=0;
  for(let d=openingDay;d<=endAge;d++){
    const s=at(d);
    assert.ok(s.notes.every(n=>n.day<=d),'future journal entry leaked into sampled past');
    columnsAt(s).forEach((c,i)=>{
      const m=metrics[i],e=c.diagnostics;
      const err=Math.abs(c.ice+c.liquid+c.vapor-opening[i]);
      maxMassBalanceError=Math.max(maxMassBalanceError,err);
      assert.ok([c.ice,c.liquid,c.vapor,c.coverage,e.poreRetainedKgM2,e.exposedLiquidKgM2].every(finite));
      assert.ok(c.coverage<=1 && Math.abs(e.poreRetainedKgM2+e.exposedLiquidKgM2-c.liquid)<1e-10);
      assert.ok(!(c.coverage>0&&e.exposedLiquidKgM2<=0),'pore water became a surface patch');
      m.maxLiquidKgM2=Math.max(m.maxLiquidKgM2,c.liquid);m.maxExposedKgM2=Math.max(m.maxExposedKgM2,e.exposedLiquidKgM2);
      for(const [key,passes] of Object.entries(thresholds))if(passes(c)){m.first[key]??=d;m.last[key]=d;}
    });
  }
  assert.ok(maxMassBalanceError<1e-9,'local inventory drifted');
  // Scanning the future must not change anything inside a historical snapshot.
  assert.deepEqual(at(anchor),start);
  // Independent incremental replay: seven 10-day samples vs ten 7-day samples.
  // This checks cadence independence of the earth-day solver, not a production clock.
  function replay(steps,jump) {
    const independent=createWorld(spec);
    let s=independent.sample(independent.epoch+anchor*DAY);
    for(let i=1;i<=steps;i++) s=independent.sample(independent.epoch+(anchor+i*jump)*DAY);
    return s;
  }
  assert.deepEqual(replay(7,10),replay(10,7));
  const canonicalHour=columnsAt(at(openingDay+1/24));
  const canonicalFirstEnd=columnsAt(at(openingDay+1));
  const firstCanonicalVapor=SITES.map(({id},i)=>({id,
    mgM2AfterHour:canonicalHour[i].vapor*1e6,gM2AfterDay:canonicalFirstEnd[i].vapor*1000,
    liquidKgM2AfterDay:canonicalFirstEnd[i].liquid
  }));
  const final=at(endAge),endOfWindow={meanTempC:final.temp,pressureMbar:final.pressure,
    remainingHeatDegreeEq:final.geology?.heat,remainingGasMbarEq:final.geology?.gas,
    liquidKgM2:columnsAt(final).map(x=>x.liquid)};
  return {kind:'QA scenario; not a new world, timetable or forecast for real Mars',
    worldId:spec.worldId,seed:spec.seed,openingDay,anchor,endAge,
    thresholds:'first/last full daily endpoints only; 1 mg/m² display threshold; coverage of one modeled m²',
    comparisons,metrics,firstCanonicalVapor,endOfWindow,maxMassBalanceError};
}
if(process.argv[1] && pathToFileURL(process.argv[1]).href===import.meta.url){
  console.log(JSON.stringify(probe(JSON.parse(readFileSync(file,'utf8')),Number(process.argv[2]??1)),null,2));
}
