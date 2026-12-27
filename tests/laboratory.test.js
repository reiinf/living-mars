import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {scenarioPreview,ESTIMATE_AVAILABLE_FROM} from '../src/laboratory.js';
import {createWorld,DAY,SITES} from '../src/world.js';
import {diagnoseAtmosphere,openAtmosphere} from '../src/atmosphere.js';
import {HYDROLOGY_SITES} from '../src/hydrology.js';
const worldSpec=JSON.parse(fs.readFileSync(new URL('./pre-energy-world.json',import.meta.url)));
const near=(actual,expected)=>assert(Math.abs(actual-expected)<1e-10,`${actual} != ${expected}`);
test('opening-day estimate availability follows the introduction timestamp, not live/archive mode',()=>{
 const world=createWorld(worldSpec),boundary=Date.parse('2026-12-26T04:42:17.000Z');
 assert.equal(ESTIMATE_AVAILABLE_FROM,boundary);
 assert(boundary>world.epoch&&boundary<world.epoch+DAY);
 for(const [ms,available] of [[world.epoch,false],[boundary-1,false],[boundary,true],[boundary+1,true],[world.epoch+DAY-1,true],[world.epoch+DAY,false],[world.epoch+DAY+1,false]]){
  const s=world.sample(ms),live=scenarioPreview(s,{ms,mode:'live'}),archive=scenarioPreview(s,{ms,mode:'archive'}),playing=scenarioPreview(s,{ms,mode:'archive',playing:true});
  assert.equal(Boolean(live),available,`timestamp ${new Date(ms).toISOString()}`);
  assert.deepEqual(archive,live);assert.deepEqual(playing,live);
 }
 assert.equal(scenarioPreview(world.sample(boundary),{mode:'live'}),null);
});
test('the time-based opening-day scenario estimate is read-only, conserves known pressure and oxygen, and has no invented future ledger',()=>{
 const world=createWorld(worldSpec);
 for(const ms of [ESTIMATE_AVAILABLE_FROM,ESTIMATE_AVAILABLE_FROM+10_000,world.epoch+.98*DAY]){
  const s=world.sample(ms),copy=structuredClone(s);
  assert.equal(s.atmosphere,undefined);assert.equal(s.hydrology,undefined);
  const p=scenarioPreview(s,{ms,mode:'live'});assert(p);
  assert.deepEqual(Object.keys(p),['species','meanMolarMass','columns']);
  const gases=diagnoseAtmosphere(openAtmosphere(s.pressure,s.oxygenMbar,s.geology.gas)).species;
  assert.deepEqual(p.species,gases);near(Object.values(gases).reduce((a,b)=>a+b.partialMbar,0),s.pressure);near(gases.o2.partialMbar,s.oxygenMbar);
  near(Object.values(gases).reduce((a,b)=>a+b.moleFraction,0),1);
  for(const geo of SITES)assert.equal(p.columns[geo.id],HYDROLOGY_SITES[geo.id]);
  assert.equal(s.living,0);assert.equal(s.wet,0);
  assert.deepEqual(scenarioPreview(s,{ms,mode:'archive'}),p);assert.deepEqual(s,copy);
 }
 for(const ms of [world.epoch+DAY,world.epoch+5*DAY,world.epoch])assert.equal(scenarioPreview(world.sample(ms),{ms,mode:'live'}),null);
});
