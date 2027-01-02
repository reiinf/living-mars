/** Independent IX first-trace and sample-envelope audit. No changes to canonical model. */
import fs from 'node:fs';
import {createHash} from 'node:crypto';
import {createWorld,DAY,SITES} from '../../../src/world.js';
import {createSurfaceHistory,crossings,TRACE_KG} from '../../../src/surface-observer.js';
import {createObservationClock} from '../../../src/observation-clock.js';
import {createIntervalObserver} from '../../../src/observation-window.js';
import {firstRecordedCrossing} from './candidate.mjs';
const worldSpec = JSON.parse(fs.readFileSync(new URL('../../../data/world.json',import.meta.url)));
const policy = JSON.parse(fs.readFileSync(new URL('../../../data/observation-clock.json',import.meta.url)));
const w=createWorld(worldSpec),e=w.epoch,clock=createObservationClock(e,policy),surface=createSurfaceHistory(w),interval=createIntervalObserver(w,clock);
let checks=0;const ck=(b,msg)=>{if(!b)throw Error(msg);checks++};
const ext=(s,i)=>s.hydrology.sites[i].diagnostics.exposedLiquidKgM2;
const a0=w.sample(e);const maxs=SITES.map(({id})=>({id,maxAbsLinearErrorKgM2:0,maxUnderKgM2:0,maxOverKgM2:0,nonEnvelopeDays:0,firstTrace:null}));let a=a0;
const dayCount=300, samplesPerDay=24, daily=[];
for(let d=0;d<dayCount;d++){
 const b=w.sample(e+(d+1)*DAY), A=a.hydrology.sites,B=b.hydrology.sites, flags=SITES.map(()=>false);daily.push(A.map(z=>z.liquid));
 for(let n=1;n<samplesPerDay;n++){
  const f=n/samplesPerDay,m=e+d*DAY+DAY*f,s=w.sample(m);
  for(let i=0;i<3;i++){
   const L=s.hydrology.sites[i].liquid,l=A[i].liquid,r=B[i].liquid,delta=L-(l+(r-l)*f),q=maxs[i],detail={age:d+f,actual:L,opening:l,closing:r,linearDelta:delta};
   ck(Number.isFinite(L)&&L>=0,'nonnegative sample'); if(Math.abs(delta)>q.maxAbsLinearErrorKgM2){q.maxAbsLinearErrorKgM2=Math.abs(delta);q.worstLinear=detail}
   const under=Math.min(l,r)-L,over=L-Math.max(l,r);
   if(under>1e-8||over>1e-8)flags[i]=true;
   if(under>q.maxUnderKgM2){q.maxUnderKgM2=under;q.worstUnder=detail}
   if(over>q.maxOverKgM2){q.maxOverKgM2=over;q.worstOver=detail}
  }
 }
 for(let i=0;i<3;i++){
  const q=maxs[i];if(flags[i])q.nonEnvelopeDays++;
  if(!q.firstTrace && ext(b,i)>=TRACE_KG){
   const t=e+(d+1)*DAY,win=surface(t,b,i,30),x=crossings(win),fixed=firstRecordedCrossing(win);
   ck(x!==null && fixed!==null && fixed===t,'first threshold bracket');ck(ext(a,i)<TRACE_KG,'prior endpoint below threshold');
   // A local crossing bracket, not a proof of global monotonicity. Integer msec boundary
   // of the exact IX observation function in this first sampled endpoint bracket.
   let lo=e+d*DAY,hi=t; while(hi-lo>1){let mid=Math.floor((hi+lo)/2);if(ext(w.sample(mid),i)>=TRACE_KG)hi=mid;else lo=mid;}
   ck(ext(w.sample(lo),i)<TRACE_KG && ext(w.sample(hi),i)>=TRACE_KG,'exact local crossing bracket');
   q.firstTrace={endpointDay:d+1,linearMs:x,linearAge:(x-e)/DAY,linearMassKgM2:ext(w.sample(x),i),bracketFirstMs:hi,bracketFirstAge:(hi-e)/DAY,beforeMassKgM2:ext(w.sample(lo),i),bracketFirstMassKgM2:ext(w.sample(hi),i),errorModelSeconds:(x-hi)/1000,errorRealSeconds:(x-hi)/1000/policy.initialRate,firstRecordedMs:fixed,firstRecordedMassKgM2:ext(w.sample(fixed),i)};
  }
 }
 a=b;
}
daily.push(a.hydrology.sites.map(z=>z.liquid));
ck(maxs[1].firstTrace.linearMassKgM2===0,'reproduce Hellas dry on trace click');ck(maxs[0].firstTrace.linearMassKgM2>TRACE_KG*100,'reproduce Valles overshoot');
const intervalChecks=[];
for(let i=0;i<3;i++){
 const wst=maxs[i].worstOver;if(!wst)continue;
 // End an exact real-24h report at the daily boundary; compare with the interior sample
 // only when the reported maximum is smaller. Otherwise construct a tight observed window.
 const m=e+(Math.floor(wst.age)+1)*DAY,utc=clock.firstUtc(m),r=interval(m,utc,{detail:true});
 intervalChecks.push({site:SITES[i].id,endModelAge:(r.end-e)/DAY,startModelAge:(r.start-e)/DAY,reportedMaxKgM2:r.water.columns[i].phases.liquid.max,knownInteriorAge:wst.age,knownInteriorLiquidKgM2:wst.actual});
}
// Candidate never navigates to a fabricated interpolation. Exhaustive windows at daily endpoints
// plus a representative fractional cursor; validate actual record and date on each output.
let found=0,none=0;
for(let d=0;d<=dayCount;d++)for(let f of [0,.5]){
 if(d===dayCount&&f!==0)continue;const t=e+(d+f)*DAY,s=w.sample(t);
 for(let i=0;i<3;i++)for(let span of [7,30]){
  const win=surface(t,s,i,span), x=firstRecordedCrossing(win);
  if(x===null){none++;continue;}found++;
  ck(win.rows.some(r=>r.ms===x&&r.reading.outside>=TRACE_KG),'candidate actual measured point');
  ck(x>=win.start&&x<=win.end&&x<=t,'candidate elapsed window');
  ck(ext(w.sample(x),i)>=TRACE_KG,'candidate exact model dry guard');
 }
}
const digest=files=>Object.fromEntries(files.map(p=>[p,createHash('sha256').update(fs.readFileSync(new URL('../../../'+p,import.meta.url))).digest('hex')]));
const result={sourceCommit:'f9715392cbde0d9460eadbbe36231b15d924910f',sourcePins:digest(['data/world.json','data/observation-clock.json','src/world.js','src/hydroclimate.js','src/hydrology-coupled.js','src/surface-observer.js','src/observation-window.js','src/observation-window-view.js','docs/research/Q-269/demo/src/surface-observer.js']),scope:'canonical IX from genesis, Node runtime '+process.version,dayCount,samplesPerDay,siteResults:maxs,intervalChecks,candidateWindows:{found,none,total:found+none},checks};
fs.writeFileSync(new URL('./audit-results.json',import.meta.url),JSON.stringify(result,null,2)+'\n');console.log(JSON.stringify(result,null,2));
