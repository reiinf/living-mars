import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {createHash} from 'node:crypto';
import {createWorld,DAY,SITES} from '../src/world.js';
import {createWorld as frozenWorld} from '../docs/research/frozen-v8/src/world.js';
import {createCoupledWaterReplay} from '../src/hydrology-coupled-replay.js';
import {createCheckpointWorld,validateManifest,sha256} from '../src/checkpoint-cache.js';
import {createObservationClock} from '../src/observation-clock.js';
import {CHECKPOINT_ENGINE_PATHS,mathFingerprintInput} from '../src/checkpoint-schema.js';
import {stepHydrologyCoupled} from '../src/hydrology-coupled.js';
import {waterBases} from '../src/water-basis.js';
import {journalForSnapshot} from '../src/journal-navigation.js';
const get=p=>fs.readFileSync(new URL('../'+p,import.meta.url));
const json=p=>JSON.parse(get(p)),oldSpec=json('docs/research/frozen-v8/data/world.json'),spec=json('data/world.json'),clockBytes=get('data/observation-clock.json'),worldBytes=get('data/world.json'),policy=JSON.parse(clockBytes);
const make=()=>createWorld(spec),at=(w,d)=>w.sample(w.epoch+d*DAY),stock=s=>Object.fromEntries(['ice','liquid','vapor','groundTempC'].map(k=>[k,s[k]]));
const flags=s=>s.sites.flatMap((site,i)=>[site.column.liquid>=1e-6,site.column.liquid>[1,2.2,.5][i]+1e-6,site.water>=.025]);
function assertPinned(){
 const pins=json('docs/research/frozen-v8/sha256.json');for(const [p,h] of Object.entries(pins))assert.equal(createHash('sha256').update(get('docs/research/frozen-v8/'+p)).digest('hex'),h,p);
 assert.equal(createHash('sha256').update(clockBytes).digest('hex'),'07aea0821d8b6139958e6fa62deff66f263791e605c64c9cf761634e522f5c2f');
}
test('IX is a single explicit history revision, same world genesis, epoch, clock and scenario stocks',()=>{
 assertPinned();assert.equal(spec.historyRevision,'coupled-water-genesis-v1');assert.equal(spec.chapters.length,1);assert.equal(spec.chapters[0].engine,'climate-v9');assert.equal(spec.chapters[0].fromDay,0);
 for(const p of ['worldId','schema','epoch','seed','genesis','geology'])assert.deepEqual(spec[p],oldSpec[p]);
 for(const p of ['heat','volatiles','fromDay'])assert.equal(spec.chapters[0][p],oldSpec.chapters[0][p]);
 const w=make();assert.deepEqual(w.checkpoint(0).frame,frozenWorld(oldSpec).checkpoint?.(0)?.frame??createWorld(oldSpec).checkpoint(0).frame);
 assert.deepEqual(Object.values(waterBases(spec)).map(x=>[x.rule,x.ice,x.total,x.fromDay]),[['IX',8,8,0],['IX',24,24,0],['IX',2,2,0]]);
 for(const fake of [{...spec,historyRevision:oldSpec.historyRevision},{...spec,historyRevision:undefined},{...oldSpec,chapters:[oldSpec.chapters[0],{...spec.chapters[0],fromDay:10}]}])assert.throws(()=>createWorld(fake));
 assert.throws(()=>createWorld(spec,{experimentalHydrologyStepSeconds:10800}));
});
test('all 36526 complete frames compare the two revisions: same dry atmosphere, heat, water stocks and every daily liquid/exposed/wet flag',()=>{
 const a=make(),b=createWorld(oldSpec),sums=[8,24,2],Cs=[.6,.95,.4],old=frozenWorld(oldSpec);
 for(let d=0;d<=36525;d++){
  const x=a.checkpoint(d),y=b.checkpoint(d);
  for(const k of ['day','temp','pressure','oxygenMbar','geology','gasState','escapeCarry','stage'])assert.deepEqual(x.frame[k],y.frame[k],d+': '+k);
  assert.deepEqual(x.notes,y.notes);assert.deepEqual(flags(x.frame),flags(y.frame));
  x.frame.sites.forEach((s,i)=>{const h=s.column;assert(Math.abs(h.ice+h.liquid+h.vapor-sums[i])<1e-8);assert(h.ice>=0&&h.liquid>=0&&h.vapor>=0);assert.equal(s.life,0);assert.equal(s.complexity,0);assert.equal(s.settled,false);});
  if(d%137===0||d===36525){const z=at(a,d);assert.deepEqual(at(b,d),at(old,d));
   z.hydrology.sites.forEach((h,i)=>{const e=h.energy;assert(Math.abs(e.sensibleHeatMJ+e.latentHeatMJ-e.boundaryHeatMJ)<1e-8);assert.equal(h.readiness.ready,null);});
  }
 }
 assert(a.checkpoint(36525).frame.sites.every(s=>s.column.liquid===0));
});
test('fractional IX is actual partial Q23 at the same held daily forcing, with stable A/B and no future records',()=>{
 const a=make(),b=createWorld(oldSpec),c=createCoupledWaterReplay(oldSpec);const ages=[0,.0001,.75,41.9999,42,66.9999,67,70.125,98.762171875,102.195,1423.5,36525];
 const saved=ages.slice().reverse().map(d=>at(a,d));
 for(let d of ages){
  const n=at(a,d),o=at(b,d),r=c.sampleAge(n.age);
  for(const k of ['temp','pressure','oxygenMbar','oxygenPct','atmosphere','geology','age'])assert.deepEqual(n[k],o[k]);
  n.hydrology.sites.forEach((h,i)=>{
    const g=SITES[i],f=n.age-n.day,x=n.daily.regions[i],opening=a.checkpoint(n.day).frame.sites[i].column;
    const z=f===0?stock(opening):stepHydrologyCoupled(opening,{siteId:g.id,liquidus:'bodnar-1993',localTempC:x.localTemp,pressureMbar:x.localPressureMbar},f*86400).state;
    for(const k of Object.keys(z)){assert(Math.abs(z[k]-h[k])<1e-9);assert(Math.abs(z[k]-r.sites[g.id][k])<1e-9);}
    assert.equal(h.numericalBoundary.temperatureC,x.localTemp);assert.equal(h.numericalBoundary.pressureMbar,x.localPressureMbar);
    assert.equal(h.numericalBoundary.elapsedSeconds,f*86400);assert.equal(h.readiness.liquidEndpoints,opening.liquidEndpoints);
  });
  assert(n.notes.every(j=>j.day<=n.day));assert(journalForSnapshot(n,a.epoch,a.epoch+d*DAY).every(j=>j.day<=n.day));
  assert.deepEqual(n,saved[ages.length-1-ages.indexOf(d)]);
 }
});
test('release-only IX pin binds exact source closure; old VIII raw and index are not IX, including matching genesis',async()=>{
 const ix=make(),old=createWorld(oldSpec),p=json('data/checkpoints/index.json'),prev=json('docs/research/Q-23/viii-checkpoint-pin/index.json'),c=createObservationClock(ix.epoch,policy),now=c.firstUtc(ix.epoch+256*DAY);
 const world=await sha256(worldBytes),clock=await sha256(clockBytes);
 assert.equal(p.lastCompletedDay,0);assert.equal(p.generatedUtc,spec.epoch);assert.equal(p.worldSha256,world);assert.equal(p.clockSha256,clock);assert.equal(p.engineFiles.find(x=>x[0]==='src/hydrology-coupled.js')[1],await sha256(get('src/hydrology-coupled.js')));
 for(const [f,h] of p.engineFiles)assert.equal(h,await sha256(get(f)));
 for(const s of prev.shards){const bytes=get('docs/research/Q-23/viii-checkpoint-pin/'+s.href);assert.equal(s.sha256,await sha256(bytes));const b=JSON.parse(bytes);assert.deepEqual(createWorld(oldSpec,{checkpoint:b}).checkpoint(b.day),b);assert.throws(()=>createWorld(spec,{checkpoint:b}));}
 assert.throws(()=>validateManifest(prev,c,now,{world,clock}));validateManifest(p,c,now,{world,clock});
 const requests=[];const viewer=await createCheckpointWorld({spec,worldBytes,clockPolicy:policy,clockBytes,now:()=>now,fetcher:async url=>{
   requests.push(url.pathname);assert(url.pathname.endsWith('index.json'));return new Response(JSON.stringify(prev));
 }});
 await viewer.prepare([[ix.epoch+200*DAY,ix.epoch+200*DAY]]);
 assert.equal(viewer.cacheStats.mode,'local');assert.equal(viewer.cacheStats.fetches,0);assert.equal(requests.length,1);
 assert.deepEqual(viewer.sample(ix.epoch+200.0*DAY),at(ix,200));assert.throws(()=>viewer.sample(ix.epoch+257*DAY));
 for(let d of [0,42,69,128,256,1024,36525]){
   const cp=ix.checkpoint(d),restore=createWorld(spec,{checkpoint:cp});for(let f of d===36525?[0]:[0,.01,.77])assert.deepEqual(at(ix,d+f),at(restore,d+f));
   assert.throws(()=>createWorld(oldSpec,{checkpoint:cp}));
 }
});
