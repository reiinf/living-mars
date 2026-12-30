import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {createWorld, SITES} from '../../../src/world.js';
import {createObservationClock} from '../../../src/observation-clock.js';
import {heightAt} from '../../../src/elevation.js';
const get=p=>readFileSync(new URL('../../../'+p,import.meta.url));
const w=get('data/world.json'), c=get('data/observation-clock.json'),b=get('assets/mola-height.bin');
const model=createWorld(JSON.parse(w)), clock=createObservationClock(model.epoch,JSON.parse(c));
const utc='2026-12-30T17:32:00.000Z';
const s=model.sample(clock.modelAtUtc(Date.parse(utc)));
const sha=x=>createHash('sha256').update(x).digest('hex');
console.log(JSON.stringify({scope:'IX model diagnostic not observed Mars',utc,age:s.age,tempC:s.temp,pressurePa:s.pressure*100,
  dryMeanMolarMass:s.atmosphere.diagnostics.meanMolarMass,
  drySpecies:s.atmosphere.diagnostics.species,
  sites:s.hydrology.sites.map((v,i)=>({id:SITES[i].id,lat:SITES[i].lat,lon:SITES[i].lon,modelGroundC:v.groundTempC,
      modelLocalAirC:v.diagnostics.localTempC,modelLocalAirPa:v.diagnostics.localPressureMbar*100,
      coarseBilinearHeightM:heightAt(b,SITES[i].lat,SITES[i].lon)})),
  worldSha256:sha(w),clockSha256:sha(c),molaSha256:sha(b)},null,2));
