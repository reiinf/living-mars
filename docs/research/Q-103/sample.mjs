import {readFileSync, writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {createWorld,SITES} from '../../../src/world.js';
import {ATMOSPHERE_SPECIES} from '../../../src/atmosphere.js';
import {createObservationClock} from '../../../src/observation-clock.js';
import {heightAt} from '../../../src/elevation.js';
const get=p=>readFileSync(new URL('../../../'+p,import.meta.url));
const sha=x=>createHash('sha256').update(x).digest('hex');
const w=get('data/world.json'),c=get('data/observation-clock.json'),b=get('assets/mola-height.bin');
const model=createWorld(JSON.parse(w)),clock=createObservationClock(model.epoch,JSON.parse(c));
const utc='2026-12-31T00:23:09.000Z';
const req=[0,50,100,154,155,74.25,137.125].map(age=>({age,ms:model.epoch+age*86400000,type:([74.25,137.125].includes(age)?'heldout':'main')}));
req.push({ms:clock.modelAtUtc(Date.parse('2026-12-30T17:32:00.000Z')),type:'Q59 anchor'},{ms:clock.modelAtUtc(Date.parse(utc)),type:'user observation time'});
const snaps=req.map(r=>{
 const s=model.sample(r.ms);return {
 type:r.type,age:s.age,utc:new Date(clock.firstUtc(r.ms)).toISOString(),tempC:s.temp,pressurePa:s.pressure*100,
 oxygenPct:s.oxygenPct,wetMean:s.wet,lifeMean:s.living,
 dryMeanMolarMass:s.atmosphere.diagnostics.meanMolarMass,drySpecies:s.atmosphere.diagnostics.species,
 dryReservoirTotals:s.atmosphere.diagnostics.totals,
 sites:s.hydrology.sites.map((v,i)=>({id:SITES[i].id,lat:SITES[i].lat,lon:SITES[i].lon,modelGroundC:v.groundTempC,
  modelLocalAirC:v.diagnostics.localTempC,modelLocalAirPa:v.diagnostics.localPressureMbar*100,
  coverage:v.diagnostics.coverage,exposedLiquidKgM2:v.diagnostics.exposedLiquidKgM2,poreRetainedKgM2:v.diagnostics.poreRetainedKgM2,
  siteWater:s.sites[i].water,coarseBilinearHeightM:heightAt(b,SITES[i].lat,SITES[i].lon)
 }))};
});
writeFileSync(new URL('snapshots.json',import.meta.url),JSON.stringify({scope:'canonical IX read-only actual diagnostics, not observation of Mars',inputSha:{'data/world.json':sha(w),'data/observation-clock.json':sha(c),'assets/mola-height.bin':sha(b)},epochUTC:new Date(model.epoch).toISOString(),speciesMolarMass:ATMOSPHERE_SPECIES,snapshots:snaps},null,2)+'\n');
for(const s of snaps)console.log(s.type,s.age,s.tempC,s.pressurePa,s.oxygenPct,s.wetMean,s.sites.map(x=>[x.coverage,x.siteWater]));
