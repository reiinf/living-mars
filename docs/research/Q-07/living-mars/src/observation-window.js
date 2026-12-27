// A read-only moving observation window. No ticks, new world, visitor ID or future event.
// The archive may select an exact model millisecond BETWEEN two civil-UTC ticks.
import {DAY,SITES} from './world.js';
import {MAX_MODEL_AGE_MS} from './observation-clock.js';

export const GASES=['co2','n2','ar','co','o2','other'];
export const PHASES=['ice','liquid','vapor'];
export const TRANSFERS=['melt','freeze','evaporation','condensation','sublimation','deposition'];
const keys=(arr,f)=>Object.fromEntries(arr.map(k=>[k,f(k)]));
const diff=(a,b)=>Number.isFinite(a)&&Number.isFinite(b)?b-a:null;

export function elapsedWindow(clock,selectedMs,nowUtc,{live=false}={}){
 if(!Number.isFinite(selectedMs)||!Number.isSafeInteger(nowUtc))throw new RangeError('invalid observation');
 const e=clock.epoch;
 if(nowUtc<e)return null;
 const latest=clock.modelAtUtc(nowUtc),end=Math.max(e,Math.min(selectedMs,latest));
 // After the engine's time horizon the newest available MODEL frame is frozen:
 // the LIVE observer can still ask what changed over the actual last civil day.
 // A pinned archive/A-B may share that model coordinate, but must keep its
 // own first real observation interval permanently, including on later visits.
 const atHorizon=live&&end===e+MAX_MODEL_AGE_MS&&latest===end;
 const floor=atHorizon?nowUtc:clock.asOfUtc(end);
 const sub=atHorizon?0:(end-clock.modelAtUtc(floor))/clock.rateAtModel(clock.modelAtUtc(floor));
 const startFloor=floor-DAY;
 const beforeGenesis=startFloor<e;
 const base=beforeGenesis?e:clock.modelAtUtc(startFloor);
 const start=Math.min(end, beforeGenesis?e:Math.min(e+MAX_MODEL_AGE_MS,base+sub*clock.rateAtModel(base)));
 return {start,end,utcStart:beforeGenesis?e:startFloor+Math.ceil(sub),utcEnd:floor+Math.ceil(sub),
  realMs:beforeGenesis?Math.max(0,floor-e+sub):DAY,modelMs:end-start,clipped:beforeGenesis,atHorizon};
}

// For each real window, at most 64 day boundaries plus two cursor samples
// (maximum allowed speed 64). Never search from genesis or sample past 'end'.
export function createIntervalObserver(world,clock){
 if(world.epoch!==clock.epoch)throw Error('observation clocks disagree');
 const e=world.epoch,cache=new Map();
 const read=t=>{
  if((t-e)%DAY!==0)return world.sample(t);
  if(cache.has(t))return cache.get(t);
  const x=world.sample(t);cache.set(t,x);
  if(cache.size>132)cache.delete(cache.keys().next().value);
  return x;
 };
 return function observe(selectedMs,nowUtc,{detail=true,selectedSnapshot=null,live=false}={}){
  const window=elapsedWindow(clock,selectedMs,nowUtc,{live});if(!window)return null;
  const {start,end}=window;
  // Only reuse a supplied frame when its cursor is exactly the selected end.
  const b=end===selectedMs&&selectedSnapshot?selectedSnapshot:read(end),a=start===end?b:read(start);
  const report={...window,global:{temp:diff(a.temp,b.temp),pressure:diff(a.pressure,b.pressure),oxygen:diff(a.oxygenMbar,b.oxygenMbar)}};
  if(!detail||start===end)return report;
  let previous=null,firstAir=null,firstWater=null;
  const heat={source:0,greenhouse:0,relaxation:0},columns=SITES.map(site=>({site:site.id,
   phases:keys(PHASES,()=>({start:null,end:null,min:null,max:null,maxAt:null})),flows:keys(TRANSFERS,()=>0)}));
  let fullSteps=0,legacyMs=0,legacyGas=0;
  // Each partial step follows the same linear MASS interpolation as the archive.
  // Summing outgoing transfers also resolves VI flux below the precision of
  // subtraction of two large, nearly equal cumulative escape ledgers.
  const part=()=>({modelMs:0,escaped:0,oxygen:0});
  const escapeParts={uniform:part(),selective:part()};
  function accept(t,s){
   if(previous){
    const {at,state}=previous,q=(t-at)/DAY,d=state.daily;
    // The historical model interpolates T between stored daily endpoints.
    // These are the terms of that interpolation, not new subdaily events.
    heat.source+=q*d.heat;heat.greenhouse+=q*d.greenhouse;heat.relaxation+=q*d.cooling;
    if(!state.atmosphere){legacyMs+=t-at;legacyGas+=q*d.volatiles;}
    else{
     const p=state.atmosphere.escapeMethod?escapeParts.selective:escapeParts.uniform;
     p.modelMs+=t-at;p.escaped+=q*GASES.reduce((n,k)=>n+state.atmosphere.flows.escaped[k],0);
     p.oxygen+=q*state.atmosphere.flows.escaped.o2;
    }
    // Gross opposing transfers aren't inferable inside a partial day. Include a
    // ledger ONLY if its opening and closing are both inside the passed window.
    if(state.hydrology&&q===1&&(at-e)%DAY===0){
     fullSteps++;
     for(const [i,column] of state.hydrology.sites.entries())
      for(const k of TRANSFERS)columns[i].flows[k]+=column.flows[k];
    }
   }
   if(s.atmosphere&&!firstAir)firstAir={at:t,s};
   if(s.hydrology){
    if(firstWater===null)firstWater=t;
    for(const [i,column] of s.hydrology.sites.entries())for(const k of PHASES){
     const n=column[k],p=columns[i].phases[k];
     if(p.start===null)p.start=n;
     p.end=n;if(p.min===null||p.min>n)p.min=n;
     if(p.max===null||p.max<n){p.max=n;p.maxAt=t;}
    }
   }
   previous={at:t,state:s};
  }
  accept(start,a);
  for(let t=e+(Math.floor((start-e)/DAY)+1)*DAY;t<end;t+=DAY)accept(t,read(t));
  accept(end,b);
  report.heat=heat;report.early=legacyMs?{modelMs:legacyMs,gasAdded:legacyGas}:null;
  // Intensive gas partials are recalculated by the canonical gas module.
  // Differences of cumulative MASS reservoirs are exact even on partial days.
  const newPart=firstAir&&firstAir.at<end&&b.atmosphere;
  if(newPart){
   const x=firstAir.s.atmosphere.diagnostics,y=b.atmosphere.diagnostics,old=firstAir.s.atmosphere.state,next=b.atmosphere.state;
   report.gas={from:firstAir.at,partial:keys(GASES,k=>diff(x.species[k]?.partialMbar,y.species[k]?.partialMbar)),
    supplied:x.totals.deep-y.totals.deep,bound:y.totals.bound-x.totals.bound,escaped:y.totals.escaped-x.totals.escaped,
    oxygenBound:diff(old.bound.o2,next.bound.o2),oxygenEscaped:diff(old.escaped.o2,next.escaped.o2)};
   if(escapeParts.selective.modelMs){
    report.gas.escapeParts=escapeParts;report.gas.escaped=escapeParts.uniform.escaped+escapeParts.selective.escaped;
    report.gas.oxygenEscaped=escapeParts.uniform.oxygen+escapeParts.selective.oxygen;
   }
  }else report.gas=null;
  report.water=firstWater!==null&&firstWater<end?{from:firstWater,columns,fullSteps}:null;
  return report;
 };
}
