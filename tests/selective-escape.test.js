import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync as fs} from 'node:fs';
import {DAY,createWorld} from '../src/world.js';
import {compareObservations} from '../src/comparison.js';
import {createObservationClock} from '../src/observation-clock.js';
import {createIntervalObserver} from '../src/observation-window.js';
import {journalForSnapshot} from '../src/journal-navigation.js';
import {energyDiagnostic} from '../src/energy.js';
import {openAtmosphere,stepAtmosphere,ATMOSPHERE_SPECIES} from '../src/atmosphere.js';
import {selectEscapeBoundary,checkEscapeBoundary} from '../scripts/escape-release.mjs';
import {v6Escape,V6_ESCAPE_METHOD} from '../src/species-escape.js';
const read=p=>JSON.parse(fs(new URL(p,import.meta.url)));
const original=read('./pre-energy-world.json'),policy=read('../data/observation-clock.json');
const epoch=Date.parse(original.epoch),clock=createObservationClock(epoch,policy),keys=Object.keys(ATMOSPHERE_SPECIES),sum=x=>Object.values(x).reduce((s,n)=>s+n,0);
const add=(B,base=original)=>({...base,chapters:[...base.chapters,{...base.chapters.at(-1),id:'selective-escape',engine:'climate-v6',fromDay:B}]});
const B=42; // hypothetical transition retained as a frozen control, never active
const spec=add(B),ms=t=>epoch+t*DAY,at=(w,t)=>w.sample(ms(t)),close=(a,b,tol=1e-10)=>assert.ok(Math.abs(a-b)<=tol,`${a} vs ${b}; abs tolerance ${tol}`);
const physical=s=>({world:[s.day,s.age,s.temp,s.pressure,s.oxygenMbar,s.oxygenPct,s.stage,s.wet,s.living,s.geology,s.sites,s.notes],gas:[s.atmosphere.state,s.atmosphere.diagnostics,s.atmosphere.fromDay],water:[s.hydrology.fromDay,s.hydrology.sites.map(({flows,energy,...stock})=>stock)],geochemistry:s.geochemistry});
test('before unelapsed cut every old sample field is bit-identical, including after future reads and the last model millisecond',()=>{
 const old=createWorld(original),w=createWorld(spec);
 at(w,B+100);at(old,B+100);
 for(let d=0;d<B;d++)for(const f of [0,.001,.5,.75,1-1/DAY])assert.deepEqual(at(w,d+f),at(old,d+f));
 const a=at(old,B),b=at(w,B);assert.deepEqual(physical(a),physical(b));assert.equal(b.daily.engine,'climate-v6');
 assert.equal(a.daily.engine,'climate-v5');assert.equal(b.atmosphere.escapeMethod.id,V6_ESCAPE_METHOD);
 assert.equal(energyDiagnostic(b).model.greenhouseBasis,'co2-partial-pressure');assert(b.atmosphere.diagnostics.totals.escaped>0);assert(b.atmosphere.diagnostics.totals.bound>0);
 assert(b.atmosphere.fromDay<B&&b.hydrology.fromDay<B);
 close(a.daily.volatiles,b.daily.volatiles,0);assert.deepEqual(a.atmosphere.flows.degassed,b.atmosphere.flows.degassed);
 assert.deepEqual(a.atmosphere.flows.bound,b.atmosphere.flows.bound);assert.equal(a.daily.heat,b.daily.heat);assert.equal(a.daily.cooling,b.daily.cooling);
});
test('historical transfer operators remain bit-identical when uniform policy is supplied; invalid transfer rejected',()=>{
 const a=openAtmosphere(35,.008,200),p={tempC:-40,weather:.92,volatiles:1,initialGasMbarEq:260},step=stepAtmosphere(a,p);
 const injected=stepAtmosphere(a,{...p,escapeOperator:air=>({removed:Object.fromEntries(keys.map(k=>[k,air[k]*.00045])),diagnostics:{}})});
 const {escapeDiagnosis,...legacy}=injected;assert.deepEqual(legacy,step);
 for(const wrong of [null,{}, {removed:{}},{removed:{...a.air,other:-1}}, {removed:{...a.air,ar:NaN}}, {removed:{...a.air,ar:1e6}}])
  assert.throws(()=>stepAtmosphere(a,{...p,escapeOperator:()=>wrong}));
 const inert=stepAtmosphere(a,{...p,escapeOperator:air=>v6Escape(air,{rateMultiplier:0})});
 assert.equal(inert.escapedMbarEq,0);assert.deepEqual(inert.state.escaped,a.escaped);
});
test('selective masses and actual stocks conserve; no phantom molecular O₂ escaping, no change to uptake law, heat empties independently of gas',()=>{
 const w=createWorld(spec),initial=at(w,1).atmosphere.state,boundary=at(w,B);
 const reservoirs=['air','deep','bound','escaped'];
 for(const t of [B,B+.5,B+1,B+10,365,1723,3652,36525]){
  const a=at(w,t),m=a.atmosphere,prev=at(w,B-1);
  assert(m.diagnostics.totals.deep>0&&m.diagnostics.totals.air>0);
  assert.equal(m.flows.escaped.o2,0);assert.equal(m.flows.escaped.other,0);assert.equal(m.state.escaped.o2,boundary.atmosphere.state.escaped.o2);
  assert.equal(a.daily.oxygenSource,0);assert.equal(a.living,0);
  for(const k of keys)close(reservoirs.reduce((n,r)=>n+m.state[r][k],0),reservoirs.reduce((n,r)=>n+initial[r][k],0),3e-8);
  assert(m.escapeMethod.diagnostics.actualKgS>0&&m.escapeMethod.diagnostics.actualKgS<1);
  close(sum(m.flows.escaped),a.daily.pressureEscape,1e-25);
  for(const x of a.hydrology.sites)assert.equal(x.readiness.ready,null);
  for(let i=0;i<3;i++){const h=a.hydrology.sites[i],before=prev.hydrology.sites[i];close(h.ice+h.liquid+h.vapor,before.ice+before.liquid+before.vapor,1e-8);}
  if(t===Math.floor(t)&&t<36525){const c=at(w,t+1);close(c.pressure-a.pressure,a.daily.volatiles-a.daily.pressureLoss,1e-10);close(c.temp-a.temp,a.daily.heat+a.daily.cooling+a.daily.greenhouse);}
 }
 const far=at(w,36525);assert.equal(far.geology.heat,0);assert(far.geology.gas>1);assert(far.notes.some(n=>n.key==='deep-heat-empty'));
 assert(!far.notes.some(n=>n.key==='deep-gas-empty'));assert(far.pressure<198.00001);
});
test('journal method announced at cut only; A/B same units and cross-24h attribution does not rewrite preceding transfers',()=>{
 const w=createWorld(spec),old=createWorld(original),interval=createIntervalObserver(w,clock),legacy=createIntervalObserver(old,clock);
 const early=at(w,B-1),cut=at(w,B),cost=at(w,B+1),far=at(w,B+30),oldView=journalForSnapshot(cost,epoch,ms(B)-1);
 assert(!oldView.some(n=>n.key==='method-selective-escape'));const j=journalForSnapshot(cut,epoch,ms(B));
 assert.deepEqual(j.filter(n=>n.key==='method-selective-escape').map(n=>n.kind),['method']);
 assert.deepEqual(cut.notes,at(old,B).notes);
 const comp=compareObservations(early,clock.asOfUtc(ms(B-1)),cost,clock.asOfUtc(ms(B+1)));
 assert.notEqual(comp.airA,comp.airB);assert(comp.gas.every(x=>x.status==='comparable'));assert(comp.water.every(x=>x.status==='comparable'));
 assert(comp.core.every(x=>x.status==='comparable'));
 const run=(r,d)=>r(ms(d),clock.firstUtc(ms(d)));
 assert.deepEqual(run(interval,B),run(legacy,B));const mixed=run(interval,B+1);
 assert.equal(mixed.gas.escapeParts.selective.modelMs,DAY);assert.equal(mixed.gas.escapeParts.uniform.modelMs,29*DAY);
 close(mixed.gas.escapeParts.selective.escaped,cut.daily.pressureEscape,1e-24);
 close(mixed.gas.escaped,mixed.gas.escapeParts.selective.escaped+mixed.gas.escapeParts.uniform.escaped,1e-15);
 close(mixed.gas.escaped,cost.atmosphere.diagnostics.totals.escaped-at(w,B-29).atmosphere.diagnostics.totals.escaped);
 const pure=run(interval,B+30);assert.equal(pure.gas.escapeParts.uniform.modelMs,0);assert.equal(pure.gas.oxygenEscaped,0);
 close(pure.gas.escaped,30*far.daily.pressureEscape,1e-23);assert(pure.gas.escaped>0&&pure.gas.escaped<1e-8);
});
test('select nearest still-unelapsed model day plus deployment margin, disallow stale or non-species revisions',()=>{
 const c=clock,t=clock.firstUtc(ms(30));assert.equal(selectEscapeBoundary(c,t,0).fromDay,31);
 assert.equal(selectEscapeBoundary(c,t-1,0).fromDay,30);assert.equal(selectEscapeBoundary(c,t-1,300000).fromDay,31);
 assert.throws(()=>selectEscapeBoundary(c,t,-1));const s=add(31);assert.equal(checkEscapeBoundary(s,c,t,180000,original).fromDay,31);
 assert.throws(()=>checkEscapeBoundary(s,c,c.firstUtc(ms(31)),0,original));assert.throws(()=>checkEscapeBoundary(s,c,c.firstUtc(ms(31))-1,1,original));
 assert.throws(()=>checkEscapeBoundary({...s,epoch:'2026-01-01T00:00:00.000Z'},c,t,0,original));
 assert.throws(()=>createWorld({...s,chapters:[s.chapters[0],s.chapters.at(-1)]}));assert.throws(()=>createWorld(add(32,s)));
 assert.throws(()=>createWorld({...s,chapters:[...s.chapters.slice(0,-1),{...s.chapters.at(-1),heat:2}]}));
});

test('compensated tiny VI transfers survive 10,000 source-free days relative to per-channel flux, including nonempty legacy ledgers',()=>{
 const old=openAtmosphere(160,.05,0),n=10000;
 for(const k of keys)old.escaped[k]=k==='other'?0:7;
 let state=old,escapeCarry;const nominal=v6Escape(old.air).removed;
 const opts={weather:1,volatiles:0,initialGasMbarEq:260,oxygenOxidationFraction:0,escapeOperator:v6Escape,compensateEscape:true};
 for(let i=0;i<n;i++){const r=stepAtmosphere(state,{...opts,escapeCarry});state=r.state;escapeCarry=r.escapeCarry;}
 for(const k of keys){
  const ideal=nominal[k]*n,airLoss=old.air[k]-state.air[k],escaped=state.escaped[k]-old.escaped[k];
  close(airLoss,ideal,Number.EPSILON*Math.max(1,old.air[k]));close(escaped,ideal,Number.EPSILON*Math.max(1,state.escaped[k]));
  if(ideal>0){assert(Math.abs(airLoss/ideal-1)<1e-5);assert(Math.abs(escaped/ideal-1)<1e-5);}
 }
 assert.throws(()=>stepAtmosphere(old,{...opts,escapeCarry:{air:{}}}),/округления/);
});
