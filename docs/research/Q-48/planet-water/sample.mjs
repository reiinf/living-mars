import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {createWorld} from '../../../../src/world.js';
import {createObservationClock} from '../../../../src/observation-clock.js';
const get=p=>readFileSync(new URL('../../../../data/'+p,import.meta.url));
const w=get('world.json'), c=get('observation-clock.json');
const model=createWorld(JSON.parse(w)), clock=createObservationClock(model.epoch,JSON.parse(c));
const utc='2026-12-30T15:22:00.000Z';
const s=model.sample(clock.modelAtUtc(Date.parse(utc)));
const sha=x=>createHash('sha256').update(x).digest('hex');
console.log(JSON.stringify({scope:'canonical IX diagnostic, no global water ledger',utc,age:s.age,tempC:s.temp,pressurePa:s.pressure*100,
  geography:s.hydrology.sites.map(x=>({groundTempC:x.groundTempC,localPressurePa:100*x.diagnostics.localPressureMbar,waterLiquidKgM2:x.liquid})),
  keys:Object.keys(s), atmosphere:s.atmosphere,worldSha256:sha(w),clockSha256:sha(c)},null,2));
