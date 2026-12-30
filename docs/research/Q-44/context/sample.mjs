// Q44 reproducible reference from the already observed IX history only.
// This is an exact model snapshot, not an observational dataset for real Mars.
import { readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { createWorld, SITES } from '../../../../src/world.js';
import { createObservationClock } from '../../../../src/observation-clock.js';
const load=p=>readFileSync(new URL('../../../../data/'+p,import.meta.url));
const w=load('world.json'), clock=load('observation-clock.json');
const model=createWorld(JSON.parse(w)), time=createObservationClock(model.epoch,JSON.parse(clock));
const utc='2026-12-30T13:53:00.000Z';
const s=model.sample(time.modelAtUtc(Date.parse(utc)));
const salt=(v)=>v.liquid>0?v.diagnostics.saltDissolved/(v.liquid+v.diagnostics.saltDissolved):null;
const sha=x=>createHash('sha256').update(x).digest('hex');
const rows=s.hydrology.sites.map((v,i)=>({
 siteId:SITES[i].id,localAirTempC:v.diagnostics.localTempC,groundTempC:v.groundTempC,
 airPressurePa:100*v.diagnostics.localPressureMbar,waterIceKgM2:v.ice,waterLiquidKgM2:v.liquid,waterVaporKgM2:v.vapor,
 liquidOutsidePoreBookKgM2:v.diagnostics.exposedLiquidKgM2,liquidInPoreBookKgM2:v.diagnostics.poreRetainedKgM2,
 saltTotalKgM2:v.diagnostics.saltTotal,saltDissolvedKgM2:v.diagnostics.saltDissolved,
 bulkLiquidSaltMassFraction:salt(v),waterActivity:v.diagnostics.waterActivity,
 waterInitialResidualKgM2:v.ice+v.liquid+v.vapor-[8,24,2][i],
 porePartitionResidualKgM2:v.diagnostics.exposedLiquidKgM2+v.diagnostics.poreRetainedKgM2-v.liquid
}));
for (const v of rows) {
 if(Math.abs(v.waterInitialResidualKgM2)>1e-10||Math.abs(v.porePartitionResidualKgM2)>1e-10)throw Error('IX water ledger');
}
console.log(JSON.stringify({scope:'canonical-fictional-IX-at-observed-utc-only-not-real-mars-measurement',head:'b92282dbd95aeb00ba32cce290387ae6970f76e0',
 worldSha256:sha(w),clockSha256:sha(clock),utc,modelAgeDays:s.age,globalAirPressurePa:s.pressure*100,
 globalTempC:s.temp,genesisAirPressurePa:JSON.parse(w).genesis.pressureMbar*100,rows},null,2));
