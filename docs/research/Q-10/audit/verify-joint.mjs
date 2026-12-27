// Validate a concrete integrated opt-in checkout against physics computed separately
// in run.mjs. Uses NO publishing action. Call: node verify-joint.mjs DIR [UTC].
import assert from 'node:assert/strict';import fs from 'node:fs';import path from 'node:path';import {pathToFileURL} from 'node:url';
import {KG_MBAR,composition} from './audit.mjs';
import {root as base,createWorld as frozenWorld,spec as frozenSpec,DAY} from './replay.mjs';
const dir=path.resolve(process.argv[2]||base),utc=process.argv[3]||'2026-12-27T23:10:00.000Z';
const read=n=>JSON.parse(fs.readFileSync(path.join(dir,n)));const imp=n=>import(pathToFileURL(path.join(dir,'src/'+n+'.js')));
const {createWorld,SITES}=await imp('world'),{createObservationClock}=await imp('observation-clock'),{HYDROLOGY_SITES}=await imp('hydrology');
const spec=read('data/world-v8-candidate.json'),old=frozenWorld(frozenSpec),world=createWorld(spec),clk=createObservationClock(world.epoch,read('data/observation-clock.json'));
assert.equal(spec.chapters[0].engine,'climate-v8');assert.equal(spec.historyRevision,'co2-dry-reference-genesis-v1');
for(const k of ['epoch','genesis','geology','seed','worldId'])assert.deepEqual(spec[k],frozenSpec[k]);
assert.equal(spec.chapters.length,1);const t=clk.modelAtUtc(Date.parse(utc));
function frame(w){const s=w.sample(t);return {age:s.age,tempC:s.temp,pMbar:s.pressure,pO2Mbar:s.oxygenMbar,co2Mbar:s.atmosphere.diagnostics.species.co2.partialMbar,
 qO2MbarEq:s.atmosphere.state.air.o2,boundO2Q:s.atmosphere.state.bound.o2,heatLeft:s.geology.heat,deepQ:s.geology.gas,escapedDryQ:s.atmosphere.diagnostics.totals.escaped,
 water:s.hydrology.sites.map((x,i)=>({site:SITES[i].id,ice:x.ice,liquid:x.liquid,poreCapacity:HYDROLOGY_SITES[SITES[i].id].poreRetentionKgM2,
  liquidOutsidePores:Math.max(0,x.liquid-HYDROLOGY_SITES[SITES[i].id].poreRetentionKgM2),openCoverage:x.coverage,vapor:x.vapor})),notes:s.notes.map(x=>[x.day,x.key])};}
const genuine=frozenWorld(frozenSpec),asOf={utc,old:frame(genuine),candidate:frame(world)};
const rows=JSON.parse(fs.readFileSync(new URL('./results.json',import.meta.url))).branches.find(b=>b.name==='combined-narrow-VIII').rows,expected=new Map(rows.map(x=>[x.age,x]));
const keyErr={pMbar:0,tempC:0,pO2:0,liquidKgM2:0,deepQ:0},initial=world.sample(world.epoch),q0=initial.atmosphere.state.air.o2;
const energy=(col,p)=>p.heatCapacityMJ*col.groundTempC+.334*col.liquid+2.834*col.vapor,sites=initial.hydrology.sites;
const energy0=sites.map((col,i)=>energy(col,HYDROLOGY_SITES[SITES[i].id])),energyIn=[0,0,0],firstOneMgOutside=Array(3).fill(null),firstOpen=Array(3).fill(null);
let prev=initial,oxygenRetained=q0,closure=0,localEnergyErrorJ=0,maxLogO2Difference=0;
for(let d=0;d<=36525;d++){const s=world.sample(world.epoch+d*DAY),q=s.atmosphere.state.air.o2;
 maxLogO2Difference=Math.max(maxLogO2Difference,Math.abs(Math.log(q)-Math.log(q0)-d*Math.log1p(-.015)));
 const air=s.atmosphere.state;assert.equal(air.deep.o2,0);assert.equal(air.escaped.o2,0);
 closure=Math.max(closure,Math.abs(q+air.bound.o2-oxygenRetained));
 for(let i=0;i<3;i++){const p=HYDROLOGY_SITES[SITES[i].id],col=s.hydrology.sites[i],before=prev.hydrology.sites[i];
  if(d){const G=p.heatCapacityMJ*(col.diagnostics.localTempC-before.groundTempC)*(-Math.expm1(-p.conductanceWPerK*.0864/p.heatCapacityMJ));energyIn[i]+=G;
    localEnergyErrorJ=Math.max(localEnergyErrorJ,Math.abs(energy(col,p)-energy0[i]-energyIn[i])*1e6);
    if(firstOneMgOutside[i]===null&&col.liquid>=p.poreRetentionKgM2+1e-6)firstOneMgOutside[i]=d;
    if(firstOpen[i]===null&&col.coverage>=.025)firstOpen[i]=d;
  }
 }
 if(expected.has(d)){const r=expected.get(d),err={pMbar:s.pressure-r.pMbar,tempC:s.temp-r.tempC,pO2:s.oxygenMbar-r.pO2,deepQ:s.geology.gas-r.deepQ,
 liquidKgM2:Math.max(...s.hydrology.sites.map((c,i)=>Math.abs(c.liquid-r.liquidKgM2[i])))};
  for(const [k,v] of Object.entries(err))keyErr[k]=Math.max(keyErr[k],Math.abs(v));}
 prev=s;
}
assert(Object.values(keyErr).every(x=>x<1e-9));assert(closure<1e-12&&maxLogO2Difference<1e-9&&localEnergyErrorJ<.001);
assert.deepEqual(frame(world),asOf.candidate);assert(asOf.candidate.notes.every(n=>n[0]<=Math.floor(asOf.candidate.age)));
console.log(JSON.stringify({reference:'c501226e / combined physical opt-in fixture',asOf,
 maxAbsoluteErrorVsIndependentReplayAtSavedDays:keyErr,maxO2LedgerResidualMbarEq:closure,maxAnalyticO2LogResidual:maxLogO2Difference,
 maxCumulativeLocalEnergyResidualJPerM2:localEnergyErrorJ,checkingEveryModelDay:36526,
 futureNotInHistoryAtSelectedInstant:true,standOnlyForecastNotLive:[{firstOneMgOutsideFullDay:firstOneMgOutside,
 firstOpenArea25PerMilleFullDay:firstOpen}],initialAirOxygenKg:q0*KG_MBAR},null,2));
