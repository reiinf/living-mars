// Independent release acceptance. Historical digests were captured from the published 0.5.0
// engine (commit 472ee531ddd050d2d420d147d2fd16bafffaf0fa), not from the candidate.
// Sort object keys so transparent refactors don't fail this test; retain numeric/array values.
import test from 'node:test';
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {createWorld,DAY} from '../src/world.js';
import {HYDROLOGY_SITES} from '../src/hydrology.js';
const spec=JSON.parse(readFileSync(new URL('../data/world.json',import.meta.url)));
// Pin the fourth rule, not arbitrary future chapters the project may later decide to add.
const candidate={...spec,chapters:spec.chapters.slice(0,4)};
const epoch=Date.parse('2026-12-25T17:18:24.945Z');
function canonical(o){return Array.isArray(o)?o.map(canonical):o&&typeof o==='object'?
 Object.fromEntries(Object.keys(o).sort().map(k=>[k,canonical(o[k])])):o;}
const digest=o=>createHash('sha256').update(JSON.stringify(canonical(o))).digest('hex');
const at=(w,day)=>w.sample(epoch+day*DAY);
const near=(a,b,tol=1e-8)=>assert(Math.abs(a-b)<=tol,`expected ${a} ≈ ${b} (±${tol})`);
const golden=[
 [0,'8439ff2e782546e34c738e41b4dd40b67a7655b4b1d988cf0dfe10d8464cfe13'],
 [1,'4c67e3a91995a006a6615f82f470e435688d23be69a1fd8fb75514a28fdc90e4'],
 [21600000,'a3fedcc98bc51b0f2325e004df5e50915f17306d55b01ef8dce053b62afd24fe'],
 [86399999,'08f30c08df45842dd5ae6d6f4e12ad7a29e718ff222526d8e17d8181b86039b3'],
 [86400000,'719d482ecb5282fd685138e25af8e0aa98d5fbede2beec6719d726a086a8d4cb'],
 [113952960,'7af3e0abd7a09ae859efe1c25c10eae9ad19547e376d0b9b57a18c8534550baa'],
 [172799999,'bba27e62470774555179afcf6f49bc3ed909f0400859dc9a91a013d5272830fd'],
 [172800000,'d5741a811bee227c9b4ed022bc115614e77024cb7b707abbebabd53ca98e9f8d'],
 [172800007,'bd856090f4bef539794253fae77af83bbbde118d599ebf6caeefc04cecec8a89'],
 [229333248,'c755c1c01fda49402fe0d3bf7dd2fee24ccb935925356ac871a806cca3063e9e'],
 [259199999,'ca1201ed322df6d5eb15fbae9470fa3f3e1ca48184e0962ddf65e5e517999ddd']
];
// Origin: complete 0.6.0 observation digests, captured before any v5 code was introduced.
// Includes every historical daily flow, hydrology intensive value and journal event.
const goldenWaterChapter=[
 [259200000,'6ac7b847b37c91882f427c3a0654acdbe18e46033513387e8224d967fc24ac00'],
 [259200001,'ee241a6860a451c2fe8ba3dd31f0d6e32bff26b00e18cd5f244feb95b9aa3265'],
 [259200005,'4ae8b021ecb4d2bd80895fa9cd71d56eb8b72e4df61e065b115d21a5512b65c3'],
 [269913600,'a266e3e90b8fea133c026ba840da718e6a43f57249fdcc46de2fffb84f0de4e9'],
 [302400000,'ba08d4579cee34693ffa740a9463a85f8aff1887643ac357f87292ef05eb57b5'],
 [345513600,'dc3af1cb12a52438751b3ad50bb3760e91f9e60e5bbf1924513cda6f3ad4ac71'],
 [345599999,'7561a83913db695e99eb5f91da8e662369210aa3381c2c953f35b8c2fc7d84b0']
];
test('adding atmospheric species does not change any earlier water-column sample',()=>{
 const next={...spec,chapters:spec.chapters.slice(0,5)}, w=createWorld(next);
 // This assertion prevents the test accidentally exercising a pre-v5 fixture forever.
 assert.deepEqual(next.chapters.map(({fromDay,engine})=>[fromDay,engine]).at(-1),[4,'climate-v5']);
 at(w,1000);
 for(const [ms,hash] of [...golden,...goldenWaterChapter]){
  const s=w.sample(epoch+ms);assert.equal(digest(s),hash,`historical 0.6.0 sample drift at +${ms} ms`);
  assert(!('atmosphere' in s)&&!('geochemistry' in s),'new data cannot be invented for archived previous models');
 }
 const s=at(w,4);assert(s.atmosphere&&s.hydrology,'new ledger starts on day 4');
 // Tiny floating point differences are acceptable when preserving scalar values via a
 // conversion to a new representation. No measurable discontinuity is permitted.
 near(s.temp,-59.98969340968514,1e-12);near(s.pressure,11.50902692259176,1e-12);
 near(s.oxygenMbar,0.007894383251856383,1e-12);
 near(s.geology.gas,254.84082549508614,1e-12);near(s.geology.heat,596.9389616959837,1e-12);
 const boundaryHydro=s.hydrology.sites.map(({ice,liquid,vapor,groundTempC,coverage,readiness})=>({ice,liquid,vapor,groundTempC,coverage,readiness}));
 // H₂O stocks and temperature must not be re-initialized. Chemistry gates may have
 // new named hypotheses from day 4, so compare established inventory and stage only.
 const expected=[[7.998879609741673,0,.001120390258327589,-42.26325261875763],
  [23.99890776081754,0,.0010922391824592437,-40.31510881589898],[1.9998077771393827,0,.00019222286061726122,-70.15238865023629]];
 boundaryHydro.forEach((h,i)=>{for(const [j,key] of ['ice','liquid','vapor','groundTempC'].entries())near(h[key],expected[i][j],1e-12);assert.equal(h.coverage,0);assert.equal(h.readiness.ready,null);});
 assert.equal(s.stage,0);assert.equal(s.living,0);assert.equal(s.wet,0);
 assert.deepEqual(s.notes,at(createWorld(candidate),4).notes);
});
test('all 0.5.0 observations survive the new physics, even 1 ms before boundaries and after a future read',()=>{
 assert.equal(spec.worldId,'mars-01');assert.equal(spec.seed,241225);assert.equal(Date.parse(spec.epoch),epoch);
 assert.deepEqual(candidate.chapters.map(({fromDay,engine})=>[fromDay,engine]),[[0,'climate-v1'],[1,'climate-v2'],[2,'climate-v3'],[3,'climate-v4']]);
 const w=createWorld(candidate);at(w,120); // Populate future frames before rewinding: notes must not leak.
 for(const [ms,hash] of golden){const snapshot=w.sample(epoch+ms);assert.equal(digest(snapshot),hash,`historic drift at +${ms} ms`);assert(!('hydrology' in snapshot));}
 const {daily,hydrology,...point}=at(w,3);
 assert.equal(daily.engine,'climate-v4');assert(hydrology,'new ledger starts on day 3');
 // Only compare fields that previously existed at the migration instant.
 const keys=['day','age','temp','pressure','sites','stage','oxygenMbar','oxygenPct','geology','wet','living','notes'];
 assert.equal(digest(Object.fromEntries(keys.map(k=>[k,point[k]]))),'6b45273bc52d731a609c1754f6f30421e3f739d20a388ccd739c9636fbfec221','the new chapter must not move any already attained quantity');
});
test('phase mass, no premature life, and historical replay survive a thousand elapsed days in any observer order',()=>{
 const w=createWorld(candidate),controls=createWorld(candidate),first=at(w,3);
 const total=x=>x.ice+x.liquid+x.vapor,original=first.hydrology.sites.map(total);
 // No salt mass is counted as water; check each local column, not just cancellation in the global sum.
 const order=[1000,7.25,3,63.5,4,27.75,3.99999,600.125,477.8,25,1000];
 const chronological=new Map([...new Set(order)].sort((a,b)=>a-b).map(d=>[d,digest(at(controls,d))]));
 for(const d of order){
  const s=at(w,d);assert.equal(digest(s),chronological.get(d),`observer order changed day ${d}`);
  assert(s.notes.every(n=>n.day<=Math.floor(d)),'archive contains future events');
  assert.equal(s.living,0,'in this sterile 4-chapter scenario, water or elapsed time alone cannot seed organisms');
  assert.equal(s.daily.oxygenSource,0);assert(!s.sites.some(r=>r.settled));
  assert(s.temp>-273.15&&s.pressure>0&&s.oxygenMbar>=0&&s.oxygenMbar<=s.pressure);
  assert.equal(s.hydrology.sites.length,3);s.hydrology.sites.forEach((v,i)=>{
   assert([v.ice,v.liquid,v.vapor].every(n=>Number.isFinite(n)&&n>=0));near(total(v),original[i]);
   assert.equal(v.readiness.ready,null);assert.equal(v.readiness.replicatorObserved,false);
  });
 }
 // Interpolation must preserve masses at subday instants, not invent jumps or laboratory measurements.
 for(const d of [3,20,90,600]){const a=at(w,d),b=at(w,d+1),mid=at(w,d+.25);
  for(const [i,v] of mid.hydrology.sites.entries())for(const k of ['ice','liquid','vapor'])near(v[k],a.hydrology.sites[i][k]+.25*(b.hydrology.sites[i][k]-a.hydrology.sites[i][k]));
 }
});

// Stocks and their phase properties must describe *the same instant*. Daily flux/energy can
// legitimately describe the whole step; tomorrow's dissolved salt is not a present stock.
test('no pore water, dissolved salt or defined water activity before any liquid is actually present',()=>{
 const w=createWorld(candidate);let checkedDry=0,checkedWet=0,checkedTransition=0;
 for(let d=3;d<165;d++)for(const f of [0,.001,.395,.999]){
  const s=at(w,d+f);
  for(const h of s.hydrology.sites){const x=h.diagnostics;
   assert(x.poreRetainedKgM2>=0&&x.exposedLiquidKgM2>=0);
   assert(x.poreRetainedKgM2+x.exposedLiquidKgM2<=h.liquid+1e-10,'displayed phase partitions exceed displayed liquid mass');
   assert(x.saltDissolved>=0&&x.saltDissolved<=x.saltTotal+1e-12);
   if(h.liquid===0){assert.equal(x.waterActivity,null,'no solvent activity for a phase absent at the selected instant');assert.equal(x.saltDissolved,0);checkedDry++;}
   else{assert(x.waterActivity>0&&x.waterActivity<=1);checkedWet++;}
   if(f===0&&h.liquid===0&&h.flows.melt>0)checkedTransition++;
  }
 }
 assert(checkedDry>0&&checkedWet>0&&checkedTransition>0,'freeze/melt edge case must actually be exercised');
});

test('wet-area percentages reflect exposed liquid at the observed time, not an interpolation of yesterday/tomorrow',()=>{
 const w=createWorld(candidate),ids=['valles','hellas','olympus'];let wetFrames=0,allPore=0;
 // Includes the day 105.3 Hellas regression; don't prescribe how much ice must melt
 // that day, only that the area's display agrees with the actual exposed reservoir.
 for(let d=3;d<165;d++)for(const f of [0,.001,.3,.695,.999]){
  const s=at(w,d+f);const independently=s.hydrology.sites.map((h,i)=>{
   const def=HYDROLOGY_SITES[ids[i]],x=h.diagnostics;
   const expected=Math.min(def.maxWetFraction,x.exposedLiquidKgM2/def.filmDepthKgM2);
   near(s.sites[i].water,expected,1e-12); if(expected>0)wetFrames++;else if(h.liquid>1e-6)allPore++;
   return expected;
  });near(s.wet,independently.reduce((a,b)=>a+b,0)/3,1e-12);
  assert.equal(s.stage,independently.some(x=>x>=.025)?1:0,'present stage label contradicts observed wet terrain');
 }assert(wetFrames>0&&allPore>0,'tests must cover present liquid with and without wet terrain');
});
