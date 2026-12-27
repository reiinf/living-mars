// M-03: read-only observation study of published V5. No Date.now(), imports into the site,
// policy writes, extra physical events, visits-triggered ticks or persisted world snapshots.
// node docs/research/M-03-pacing-study.mjs [ISO UTC of a hypothetical prospective switch]
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';
import {createWorld, DAY, SITES} from '../../src/world.js';
import {LIQUID_REPORT_FLOOR} from '../../src/hydroclimate.js';
import {HYDROLOGY_SITES} from '../../src/hydrology.js';
import {createObservationClock, MAX_MODEL_AGE_MS} from '../../src/observation-clock.js';

const read = path => JSON.parse(readFileSync(new URL(path, import.meta.url), 'utf8'));
const LAST = MAX_MODEL_AGE_MS / DAY;
const RATES = [7,20,30,50,100,200];
const DEFAULT_JOIN = '2026-12-27T00:15:02.000Z';
const EARLIER_QUESTION = '2026-12-26T21:16:33.000Z';
const WET = 0.025; // same regional reporting rule as world.js, not positive exposed mass
const round = (x,n=4) => +x.toFixed(n);
const minmax = a => [Math.min(...a),Math.max(...a)];
const mean = a => a.reduce((x,y)=>x+y,0)/a.length;
const tAge = (w, age) => w.sample(w.epoch+age*DAY);
const metrics = [
  {key:'temperatureC', unit:'°C',get:s=>s.temp},
  {key:'pressureMbar',unit:'mbar',get:s=>s.pressure},
  ...SITES.flatMap(({id},i)=>[
    {key:`${id}.liquid`,unit:'kg/m²',th:LIQUID_REPORT_FLOOR,get:s=>s.hydrology.sites[i].liquid},
    {key:`${id}.wet`,unit:'fraction of modeled m²',th:WET,get:s=>s.hydrology.sites[i].coverage},
  ])
];

// A narrow QA trace of CLOSED daily endpoints only. No `daily`/`flows` values:
// at integer age d those fields describe the not-yet-completed step d -> d+1.
function extract(spec){
  const w=createWorld(spec), first=spec.chapters.find(c=>c.engine==='climate-v5').fromDay;
  assert.equal(first,1,'pinned V5 archive baseline changed: revisit M-03');
  const series=new Map(metrics.map(m=>[m.key,new Float64Array(LAST+1)]));
  const init=tAge(w,first), inventories=init.hydrology.sites.map(c=>c.ice+c.liquid+c.vapor);
  let massError=0, firstExposed=Array(SITES.length).fill(null), maxLife=0;
  for(let d=first;d<=LAST;d++){
    const s=tAge(w,d);
    assert.equal(s.day,d); assert.ok(s.notes.every(n=>n.day<=d));
    for(const m of metrics){const v=m.get(s);assert.ok(Number.isFinite(v));series.get(m.key)[d]=v;}
    s.hydrology.sites.forEach((c,i)=>{
      const {poreRetainedKgM2:pore,exposedLiquidKgM2:outside}=c.diagnostics;
      massError=Math.max(massError,Math.abs(c.ice+c.liquid+c.vapor-inventories[i]));
      assert.ok([c.liquid,c.ice,c.vapor,outside,pore,c.coverage].every(x=>Number.isFinite(x)&&x>=0));
      assert.ok(c.coverage<=1 && Math.abs(pore+outside-c.liquid)<1e-10 && !(c.coverage>0&&outside===0));
      if(outside>=1e-6&&firstExposed[i]===null) firstExposed[i]=d;
    });
    maxLife=Math.max(maxLife,...s.sites.map(r=>r.life));
  }
  assert.ok(massError<1e-9); assert.equal(maxLife,0);
  assert.deepEqual(tAge(w,first),init,'long forward scan altered a historical frame');
  return {w,first,series,massError,firstExposed,maxLife};
}

// [first,last] means these DAILY records are positive, not that phase changes happened
// at exactly 00:00. Adjacent integer points count once; an open run at LAST is censored.
function intervals(trace,m){
  const a=trace.series.get(m.key); const windows=[]; let current;
  for(let d=trace.first;d<=LAST;d++){
    if(a[d]<m.th){ current=null; continue; }
    if(!current){ current={key:m.key,first:d,last:d,peakDay:d,peak:a[d]}; windows.push(current); }
    else{current.last=d;if(a[d]>current.peak){current.peak=a[d];current.peakDay=d;}}
  }
  return windows.map(x=>({...x,count:x.last-x.first+1,censored:x.last===LAST}));
}

// A visitor sees the latest CLOSED endpoint at a regular cadence, not a notification.
// Exact enumeration: a continuous uniform visit phase gives `stride` equal-width bins
// because the cadence is an integer number of model days. All windows have equal weight;
// windows for different metrics may overlap in the same site/time (not independent events).
export function score(windows,stride){
  assert.ok(Number.isSafeInteger(stride)&&stride>0);
  const counts=Array.from({length:stride},(_,p)=>windows.filter(w=>p+stride*Math.ceil((w.first-p)/stride)<=w.last).length);
  const expected=windows.reduce((v,w)=>v+Math.min(1,(w.last-w.first+1)/stride),0);
  assert.ok(Math.abs(expected-mean(counts))<1e-10,'phase enumeration disagrees with duration identity');
  return {min:minmax(counts)[0],mean:round(expected),max:minmax(counts)[1]};
}

// Sensitivity check for the actual interpolated instrument rather than just the daily
// archive. V5 linearly interpolates stock L; wet=clamp((L-retention)/film,0,maximum).
// Thus each boundary crossing is linear in L, even when daily coverage clips to zero/one.
function displayWindows(trace,windows){
  return windows.map(({key,first,last})=>{
    const [site,field]=key.split('.'),p=HYDROLOGY_SITES[site],i=SITES.findIndex(s=>s.id===site);
    assert.ok(p.maxWetFraction>=WET && first>trace.first && last<LAST,'bracket all windows or mark censoring');
    const floor=field==='liquid'?LIQUID_REPORT_FLOOR:p.poreRetentionKgM2+WET*p.filmDepthKgM2;
    const a=trace.series.get(`${site}.liquid`);
    const cross=d=>d+(floor-a[d])/(a[d+1]-a[d]);
    const begin=cross(first-1),end=cross(last);
    assert.ok(begin>=first-1 && begin<=first && end>=last && end<=last+1 && end>begin);
    // Compare the inferred boundary to the engine on both sides. Midpoints avoid
    // rounding a fractional day onto the exact boundary when the floor is tiny.
    for(const [u,v,expected] of [[first-1,begin,false],[begin,first,true],[last,end,true],[end,last+1,false]]){
      if(v-u<1e-8)continue;
      const c=tAge(trace.w,(u+v)/2).hydrology.sites[i];
      assert.equal(field==='liquid'?c.liquid>=LIQUID_REPORT_FLOOR:c.coverage>=WET,expected);
    }
    return {begin,end};
  });
}
function displayScore(windows,stride){
  // Number of windows caught is piecewise constant between phase boundaries.
  const edges=[...new Set([0,stride,...windows.flatMap(w=>[w.begin%stride,w.end%stride])])].sort((a,b)=>a-b);
  let integral=0;const counts=[];
  for(let i=1;i<edges.length;i++){
    const p=(edges[i-1]+edges[i])/2;
    const count=windows.filter(w=>p+stride*Math.ceil((w.begin-p)/stride)<w.end).length;
    counts.push(count);integral+=(edges[i]-edges[i-1])*count;
  }
  const closedForm=windows.reduce((sum,w)=>sum+Math.min(1,(w.end-w.begin)/stride),0);
  assert.ok(Math.abs(integral/stride-closedForm)<1e-9,'continuous phase weighting failed');
  return {min:minmax(counts)[0],mean:round(closedForm),max:minmax(counts)[1]};
}

// Prototype of "since your last visit": extrema over a CLOSED inclusive range and
// threshold crossings in (from,through]. If either time is fractional, do not inspect
// the unfinished next endpoint. Only reads the piece of trace actually elapsed.
export function digest(trace,from,through){
  assert.ok(Number.isFinite(from)&&Number.isFinite(through)&&through>=from && from>=trace.first && through<=LAST);
  const a=Math.floor(from),b=Math.floor(through), changes=[], extremes={};
  for(const m of metrics){
    const v=trace.series.get(m.key);let minDay=a,maxDay=a;
    for(let d=a+1;d<=b;d++){
      if(v[d]<v[minDay])minDay=d;
      if(v[d]>v[maxDay])maxDay=d;
      if(m.th!==undefined && (v[d]>=m.th)!==(v[d-1]>=m.th))changes.push({day:d,key:m.key,way:v[d]>=m.th?'entered':'left'});
    }
    extremes[m.key]={min:v[minDay],minDay,max:v[maxDay],maxDay,unit:m.unit};
  }
  changes.sort((u,v)=>u.day-v.day || (u.key<v.key?-1:u.key>v.key?1:0));
  return {first:a,last:b,changes,extremes};
}

// A different partition must recover exactly the same transitions and extrema,
// including tie-breaking (first occurrence), even when both endpoint states look dry.
function checkJournal(trace,reference,joinAge,stride){
  const changes=[],extremes={}; let a=trace.first,b=joinAge;
  for(;;){
    const j=digest(trace,a,b); changes.push(...j.changes);
    for(const [key,e] of Object.entries(j.extremes)){
      const prior=extremes[key];if(!prior){extremes[key]={...e};continue;}
      if(e.min<prior.min){prior.min=e.min;prior.minDay=e.minDay;}
      if(e.max>prior.max){prior.max=e.max;prior.maxDay=e.maxDay;}
    }
    if(b===LAST)break;
    a=b;b=Math.min(LAST,b+stride);
  }
  assert.deepEqual(changes,reference.changes);assert.deepEqual(extremes,reference.extremes);
  return changes.filter(e=>e.way==='entered').length;
}

// Verify future-only join using the REAL clock implementation for every eligible rate.
// >64 is deliberately offline arithmetic only; do not smuggle an invalid live policy in.
function checkClock(w,policy,base,iso,rate){
  const utc=Date.parse(iso),age=(base.modelAtUtc(utc)-w.epoch)/DAY;
  const candidate={...policy,changes:[...policy.changes,{utc:iso,rate}]};
  if(rate>64){assert.throws(()=>createObservationClock(w.epoch,candidate),/темпа/);return false;}
  const c=createObservationClock(w.epoch,candidate);
  for(const t of [w.epoch,w.epoch+1,Math.floor((utc+w.epoch)/2),utc-1,utc])assert.equal(c.modelAtUtc(t),base.modelAtUtc(t));
  for(const d of [0,.5,1,7,30]){
    const t=utc+d*DAY,model=c.modelAtUtc(t),expected=Math.min(w.epoch+MAX_MODEL_AGE_MS,base.modelAtUtc(utc)+d*rate*DAY);
    assert.equal(model,expected);
  }
  for(const modelDay of [age+1,44,68,179,LAST]){
    const target=Math.min(w.epoch+MAX_MODEL_AGE_MS,Math.round(w.epoch+modelDay*DAY));
    const firstUtc=c.firstUtc(target);
    assert.ok(c.modelAtUtc(firstUtc)>=target && c.modelAtUtc(firstUtc-1)<target,'UTC rounding boundary');
  }
  return true;
}

export function study(iso=DEFAULT_JOIN){
  const spec=read('../../data/world.json'),policy=read('../../data/observation-clock.json');
  assert.ok(Number.isFinite(Date.parse(iso))&&new Date(Date.parse(iso)).toISOString()===iso,'supply exact ISO UTC');
  assert.ok(policy.initialRate===7&&policy.changes.length===0,'baseline clock changed: use the tagged 0.9.8 sources');
  const trace=extract(spec),{w,first}=trace,base=createObservationClock(w.epoch,policy),ageAt=t=>(base.modelAtUtc(Date.parse(t))-w.epoch)/DAY;
  const anchorAge=ageAt(iso);
  assert.ok(anchorAge>=first&&anchorAge<LAST,'choose a switch within the V5 horizon');
  const windows=metrics.filter(m=>m.th!==undefined).flatMap(m=>intervals(trace,m));
  const all=digest(trace,first,LAST), liquidWindows=windows.filter(v=>v.key.endsWith('.liquid'));
  const wetWindows=windows.filter(v=>v.key.endsWith('.wet')),olympus=windows.filter(v=>v.key==='olympus.liquid');
  const displayed=displayWindows(trace,windows);
  const firstLiquid=Math.min(...liquidWindows.map(w=>w.first)),firstWet=Math.min(...wetWindows.map(w=>w.first));
  const lastLiquid=Math.max(...liquidWindows.map(w=>w.last));
  // Pinned observations (not schedules). Fail visibly rather than reuse old numbers on a changed model.
  assert.deepEqual([liquidWindows.length,wetWindows.length,firstLiquid,firstWet,lastLiquid],[12,6,44,68,1288]);
  assert.deepEqual(olympus.map(x=>x.count),[27,38,41,35,29,21,13]);
  assert.equal(all.changes.length,windows.length*2);assert.ok(windows.every(x=>!x.censored));
  const pastOnlyExample=digest(trace,450.9,500.9),incomplete=digest(trace,450,451.9999);
  // A bounded view throws on ANY future access. The next observed thaw is not
  // accessible yet; unknown future values are not represented by zeros.
  const clipped={first:trace.first,series:new Map([...trace.series].map(([key,v])=>[key,new Proxy(v,{
    get(target,n){assert.ok(typeof n==='string' && Number.isInteger(+n) && +n<=451,'journal peeked at a future stock');return target[n];}
  })]))};
  assert.deepEqual(digest(clipped,450,451.9999),incomplete);
  assert.ok(!incomplete.changes.some(v=>v.key==='olympus.liquid'));
  assert.equal(trace.series.get('olympus.liquid')[450],0);assert.equal(trace.series.get('olympus.liquid')[500],0);
  assert.deepEqual(pastOnlyExample.changes.filter(x=>x.key==='olympus.liquid').map(x=>[x.day,x.way]),[[452,'entered'],[465,'left']]);
  const rates=RATES.map(rate=>{
    const allowed=checkClock(w,policy,base,iso,rate),daysUntil=(d)=>d<anchorAge?null:round((d-anchorAge)/rate,5);
    // Fixed benchmark case; the phase table is an audit of the ENTIRE water episode,
    // not a promise of future new windows relative to arbitrary optional anchors.
    return {rate,allowed,windowVisibilityIfDaily:score(windows,rate),interpolatedDisplayIfDaily:displayScore(displayed,rate),olympusIfDaily:score(olympus,rate),
      ifEveryOtherDay:score(windows,rate*2),ifWeekly:score(windows,rate*7),
      withJournal:checkJournal(trace,all,anchorAge,rate),visualSeasonWallDays:round(687/rate,3),
      shortestOlympusWindowWallHours:round(24*Math.min(...olympus.map(x=>x.count))/rate,3),
      wallDaysFromJoin:{firstLiquid:daysUntil(firstLiquid),firstExposedAbove1mg:daysUntil(Math.min(...trace.firstExposed.filter(x=>x!==null))),firstWet:daysUntil(firstWet),firstOlympusLiquid:daysUntil(olympus[0].first),
        lastLiquidEndpoint:daysUntil(lastLiquid),noLiquidAboveFloorFrom:daysUntil(lastLiquid+1),horizon:daysUntil(LAST)},
      atVisits:[1,7,30].map(wallDays=>{const age=Math.min(LAST,anchorAge+wallDays*rate),s=tAge(w,age);return {wallDays,age:round(age),tempC:round(s.temp),pressureMbar:round(s.pressure),liquidKgM2:s.hydrology.sites.map(c=>round(c.liquid,6))};})};
  });
  assert.deepEqual(rates.map(r=>r.windowVisibilityIfDaily.mean),[18,16.45,14.5333,10.8,7.4,5.7]);
  assert.deepEqual(rates.map(r=>r.withJournal),[18,18,18,18,18,18]);
  return {kind:'Read-only V5 scenario audit; closed-day thresholds and extrema, not real Mars or a scripted future.',
    seed:spec.seed,clock:policy.id,utcAnchor:iso,anchorAge:round(anchorAge,9),earlierAnchor:EARLIER_QUESTION,earlierAnchorAge:round(ageAt(EARLIER_QUESTION),9),
    firstAge:first,lastAge:LAST,maxMassErrorKgM2:trace.massError,firstExposedAbove1mg:Object.fromEntries(SITES.map((s,i)=>[s.id,trace.firstExposed[i]])),maxLife:trace.maxLife,
    windowTotal:windows.length,windows:windows.map(x=>({...x,peak:round(x.peak,8)})),
    transitions:all.changes.length,temperatureRange:all.extremes.temperatureC,pressureRange:all.extremes.pressureMbar,
    journalExample:{lastClosedA:pastOnlyExample.first,lastClosedB:pastOnlyExample.last,
      olympusLiquid:pastOnlyExample.extremes['olympus.liquid'],changes:pastOnlyExample.changes.filter(x=>x.key==='olympus.liquid')},rates};
}
if(process.argv[1] && pathToFileURL(process.argv[1]).href===import.meta.url){
  console.log(JSON.stringify(study(process.argv[2]??DEFAULT_JOIN),null,2));
}
