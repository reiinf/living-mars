// The only canonical data path: public IX createWorld.sample and real user-age clock.
import {readFileSync} from 'node:fs'; import {createHash} from 'node:crypto';
import {createWorld,SITES,DAY} from '../../../src/world.js';
import {HYDROLOGY_SITES} from '../../../src/hydrology.js';
import {ATMOSPHERE_SPECIES} from '../../../src/atmosphere.js';
import {createObservationClock} from '../../../src/observation-clock.js';
import {parseIceContext, iceContextAt} from '../../../src/ice-context.js';
const read=p=>readFileSync(new URL('../../../'+p,import.meta.url));
const sha=x=>createHash('sha256').update(x).digest('hex');
const world=read('data/world.json'),clock=read('data/observation-clock.json'),ice=read('assets/ice-context/index.json');
const spec=JSON.parse(world), m=createWorld(spec), c=createObservationClock(m.epoch,JSON.parse(clock)), iceData=parseIceContext(JSON.parse(ice));
if(spec.historyRevision!=='coupled-water-genesis-v1'||spec.chapters.length!==1||spec.chapters[0].engine!=='climate-v9')throw Error('canonical IX required');
const utc='2026-12-31T00:23:09.000Z'; const ageMs=c.modelAtUtc(Date.parse(utc));
// No samples after this observed time of the report; old ages held out in verify.
const snapshots=[...([0,47,50,100,150,155,158].map(x=>[m.epoch+x*DAY,null])),[ageMs,utc]].map(([ms,observedUTC])=>{
 const s=m.sample(ms);
 return {age:s.age,observedUTC,globalTempC:s.temp,globalDryPressurePa:s.pressure*100,oxygenVolPercent:s.oxygenPct,wetDiagnosticFraction:s.wet,atmosphericStateWeightMbarEq:s.atmosphere.state,geology:s.geology,sites:s.hydrology.sites.map((v,i)=>{
  const a=SITES[i],p=HYDROLOGY_SITES[a.id],d=v.diagnostics;
  return {id:a.id,lat:a.lat,lon:a.lon,scenarioSupportM2:1,profile:p,initialWaterKgM2:p.iceKgM2,iceKgM2:v.ice,liquidKgM2:v.liquid,vaporKgM2:v.vapor,exposedLiquidKgM2:d.exposedLiquidKgM2,poreRetainedKgM2:d.poreRetainedKgM2,coverageFraction:v.coverage,groundTempC:v.groundTempC,localPressurePa:d.localPressureMbar*100,altitudeM:d.altitudeM,waterResidualKgM2:v.ice+v.liquid+v.vapor-p.iceKgM2};
 })};
});
const sites=SITES.map(({id,lat,lon})=>({id,lat,lon,context:iceContextAt(iceData,lat,lon)}));
console.log(JSON.stringify({scope:'canonical-local-diagnostic-and-observation-context-not-spatial-water',worldId:spec.worldId,historyRevision:spec.historyRevision,epoch:spec.epoch,seed:spec.seed,worldSHA:sha(world),clockSHA:sha(clock),iceContextSHA:sha(ice),drySpecies:Object.keys(ATMOSPHERE_SPECIES),snapshots,sites},null,2));
