import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {scenarioPreview} from '../src/laboratory.js';
import {createWorld,DAY,SITES} from '../src/world.js';
import {diagnoseAtmosphere,openAtmosphere} from '../src/atmosphere.js';
import {HYDROLOGY_SITES} from '../src/hydrology.js';
const worldSpec=JSON.parse(fs.readFileSync(new URL('../data/world.json',import.meta.url)));
const near=(actual,expected)=>assert(Math.abs(actual-expected)<1e-10,`${actual} != ${expected}`);
test('current opening-day scenario preview is read-only, conserves known pressure and oxygen, and has no invented future ledger',()=>{
 const world=createWorld(worldSpec);
 for(const age of [.01,.37,.98]){
  const s=world.sample(world.epoch+age*DAY),copy=structuredClone(s);
  assert.equal(s.atmosphere,undefined);assert.equal(s.hydrology,undefined);
  const p=scenarioPreview(s,{mode:'live'});assert(p);
  assert.deepEqual(Object.keys(p),['species','meanMolarMass','columns']);
  const gases=diagnoseAtmosphere(openAtmosphere(s.pressure,s.oxygenMbar,s.geology.gas)).species;
  assert.deepEqual(p.species,gases);near(Object.values(gases).reduce((a,b)=>a+b.partialMbar,0),s.pressure);near(gases.o2.partialMbar,s.oxygenMbar);
  near(Object.values(gases).reduce((a,b)=>a+b.moleFraction,0),1);
  for(const geo of SITES)assert.equal(p.columns[geo.id],HYDROLOGY_SITES[geo.id]);
  assert.equal(s.living,0);assert.equal(s.wet,0);
  assert.equal(scenarioPreview(s,{mode:'archive'}),null);assert.deepEqual(s,copy);
 }
 assert.equal(scenarioPreview(world.sample(world.epoch+DAY),{mode:'live'}),null);
 assert.equal(scenarioPreview(world.sample(world.epoch+5*DAY),{mode:'live'}),null);
 assert.equal(scenarioPreview(world.sample(world.epoch),{mode:'archive'}),null);
});
