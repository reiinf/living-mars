import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync as fs} from 'node:fs';
import {createWorld,DAY,SITES} from '../src/world.js';
import {openAtmosphere,ATMOSPHERE_SPECIES,stepAtmosphere} from '../src/atmosphere.js';
import {v6Escape} from '../src/species-escape.js';
import {HYDROLOGY_SITES,initialHydrology} from '../src/hydrology.js';
import {createObservationClock} from '../src/observation-clock.js';
import {createIntervalObserver} from '../src/observation-window.js';
import {createKnownJournal,journalForSnapshot} from '../src/journal-navigation.js';
import {compareObservations} from '../src/comparison.js';
import {scenarioPreview,ESTIMATE_AVAILABLE_FROM} from '../src/laboratory.js';
import {energyDiagnostic} from '../src/energy.js';
import {createWaterReplay} from '../src/water-replay.js';
import {waterBases} from '../src/water-basis.js';
const read=p=>JSON.parse(fs(new URL(p,import.meta.url)));
// Pinned historical VI integration, preserved alongside the live VII assertions.
const spec=read('../docs/research/Q-08/v6-world.json'),legacy=read('./pre-energy-world.json'),clockSpec=read('../data/observation-clock.json');
const actual=createWorld(spec),epoch=actual.epoch,c=createObservationClock(epoch,clockSpec),time=d=>epoch+d*DAY,at=(w,d)=>w.sample(time(d));
const near=(x,y,tol=1e-10)=>assert(Math.abs(x-y)<=tol,`${x} != ${y} within ${tol}`),keys=Object.keys(ATMOSPHERE_SPECIES);
test('explicit recalibration preserves canonical genesis and starts every inventory with no historical transfers',()=>{
 assert.deepEqual({...spec,chapters:legacy.chapters,historyRevision:undefined},{...legacy,historyRevision:undefined});
 assert.deepEqual(spec.chapters,[{...legacy.chapters.at(-1),id:'selective-escape',engine:'climate-v6',fromDay:0}]);
 assert.equal(spec.historyRevision,'resolved-genesis-v1');
 assert.equal(clockSpec.initialRate,30);assert.deepEqual(clockSpec.changes,[]);
 const s=at(actual,0),old=at(createWorld(legacy),0),a=s.atmosphere;
 for(const k of ['temp','pressure','oxygenMbar','oxygenPct','geology','stage','wet','living','sites','notes'])assert.deepEqual(s[k],old[k]);
 assert.equal(a.fromDay,0);assert.equal(s.hydrology.fromDay,0);assert.equal(a.escapeMethod.fromDay,0);
 assert.deepEqual(a.state,openAtmosphere(6.36,s.oxygenMbar,260));
 assert.equal(a.diagnostics.totals.bound,0);assert.equal(a.diagnostics.totals.escaped,0);near(a.diagnostics.totals.total,266.36);near(a.diagnostics.species.o2.weightMbarEq,.006083294,1e-9);
 SITES.forEach((g,i)=>{const h=s.hydrology.sites[i],local=-63+g.warmth+3*Math.sin(g.lat*.024),mass=initialHydrology(g.id,undefined,local);
  for(const k of ['ice','liquid','vapor','groundTempC'])assert.equal(h[k],mass[k]);
  assert.equal(h.diagnostics.saltTotal,HYDROLOGY_SITES[g.id].saltKgM2);assert.equal(h.readiness.liquidEndpoints,0);assert.equal(s.geochemistry.sites[i].ready,null);
 });
 assert.equal(waterBases(spec).hellas.fromDay,0);assert.equal(waterBases(spec).hellas.ice,24);
 assert.deepEqual(actual.sample(epoch-1000),s);assert.equal(createWaterReplay(actual,spec),null);
});
test('day 0 is an actual coupled step; no hidden early migration, no new impulse or allocation',()=>{
 const a=at(actual,0),b=at(actual,1),mid=at(actual,.375),m=a.atmosphere;
 const step=stepAtmosphere(m.state,{tempC:a.temp,weather:a.daily.weather,volatiles:1,initialGasMbarEq:260,oxygenOxidationFraction:.015,escapeOperator:v6Escape,compensateEscape:true});
 assert.deepEqual(b.atmosphere.state,step.state);assert.deepEqual(m.flows,step.flows);
 for(const r of ['air','deep','bound','escaped'])for(const k of keys)near(mid.atmosphere.state[r][k],m.state[r][k]+.375*(step.state[r][k]-m.state[r][k]),1e-12);
 assert(b.atmosphere.state.bound.o2>0);assert.equal(b.atmosphere.state.escaped.o2,0);
 assert(b.atmosphere.diagnostics.totals.escaped>0);assert(b.hydrology.sites[1].vapor>0);
 near(b.pressure-a.pressure,a.daily.volatiles-a.daily.pressureLoss);
 near(b.temp-a.temp,a.daily.heat+a.daily.greenhouse+a.daily.cooling);
 assert.equal(energyDiagnostic(a).model.greenhouseBasis,'co2-partial-pressure');assert.equal(scenarioPreview(a,{utcMs:ESTIMATE_AVAILABLE_FROM}),null);
 for(const x of [a,mid,b]){assert.equal(x.daily.engine,'climate-v6');assert.equal(x.atmosphere.fromDay,0);assert.equal(x.hydrology.fromDay,0);assert.equal(x.living,0);}
});
test('from genesis every A/B instrument has same method and rolling 24-hour accounting has no old branch',()=>{
 const read=createIntervalObserver(actual,c),pas=at(actual,0);assert.equal(read(epoch,epoch).gas,undefined);
 for(const age of [.01,.75,1,1.001,2.4,28.75,30,31.25,36525]){
  const t=time(age),x=at(actual,age),r=read(t,c.firstUtc(t)),a=actual.sample(r.start);
  assert.equal(r.early,null);assert.equal(r.gas.from,r.start);assert.equal(r.water.from,r.start);
  assert.equal(r.gas.escapeParts.uniform.modelMs,0);near(r.gas.escapeParts.selective.modelMs,r.modelMs,1e-3);
  assert(r.gas.escaped>0&&r.gas.escaped<1e-8);assert.equal(r.gas.oxygenEscaped,0);
  near(r.global.pressure,r.gas.supplied-r.gas.bound-r.gas.escaped,1e-10);
  near(r.global.temp,r.heat.source+r.heat.greenhouse+r.heat.relaxation);
  near(r.gas.escaped,x.atmosphere.diagnostics.totals.escaped-a.atmosphere.diagnostics.totals.escaped,1e-18);
  const comp=compareObservations(pas,epoch,x,c.asOfUtc(t));assert.equal(comp.airA,comp.airB);assert.equal(comp.waterA,comp.waterB);
  assert([...comp.gas,...comp.core,...comp.water].every(row=>row.status==='comparable'));
 }
});
test('physical events derive from completed states; recalculation is one method note anchored at origin, not a future cutover',()=>{
 const far=at(actual,36525),log=createKnownJournal(actual);
 assert.deepEqual(log(epoch-1),[]);
 assert.deepEqual(log(epoch).map(({key,kind})=>[key,kind]),[['genesis','world'],['method-resolved-genesis','method']]);
 const notes=journalForSnapshot(far,epoch,time(40));
 assert(!notes.some(n=>n.key==='method-selective-escape'||n.key==='method-species-ledger'||n.key==='column-liquid-1'));
 assert.equal(notes.filter(n=>n.kind==='method').length,1);
 for(const key of ['pressure7','warm60','column-liquid-0','column-liquid-1','column-liquid-2','wet-0','wet-1','deep-heat-empty']){
  const n=far.notes.find(x=>x.key===key);assert(n,key);assert(!log(time(n.day)-1).some(x=>x.key===key));assert(log(time(n.day)).some(x=>x.key===key));
 }
 assert(!far.notes.some(x=>x.key==='deep-gas-empty'));assert.equal(far.geology.heat,0);assert(far.geology.gas>68);
 assert.equal(far.living,0);assert.equal(far.daily.oxygenSource,0);
});
test('independent long-horizon checkpoints, observer order and phase thresholds agree with recalculated trajectory',()=>{
 const expected=[[42,51.769047,-37.922796],[365,167.881038,-7.824699],[3652,197.999706,-60.110640],[36525,198,-60.110633]];
 const other=createWorld(spec);
 for(const [d,P,T] of expected){let s=at(actual,d);near(s.pressure,P,1e-5);near(s.temp,T,1e-5);assert.deepEqual(s,at(other,d));}
 const far=at(other,36525);near(far.geology.gas,68.353917,1e-5);
 for(const [i,d] of [47,44,179].entries())assert.equal(far.notes.find(n=>n.key==='column-liquid-'+i).day,d);
 assert.equal(far.notes.find(n=>n.key==='wet-0').day,88);assert.equal(far.notes.find(n=>n.key==='wet-1').day,68);assert(!far.notes.some(n=>n.key==='wet-2'));
 for(const d of [0,.0001,.99,1,42.375,365,1000.27,1289,1585])assert.deepEqual(at(actual,d),at(other,d));
});
