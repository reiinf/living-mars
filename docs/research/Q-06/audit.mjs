/** Independent adapter contract for finite experimental domains.
 * Nothing here models a physical law, converts a degree-equivalent reserve to
 * joules, or changes the live world. Adapters project actual states + **reported**
 * transfers; never invent flows by subtracting endpoints to pass this audit.
 */
import assert from 'node:assert/strict';
const keys=o=>Object.keys(o).sort(),values=o=>Object.values(o),sum=o=>values(o).reduce((a,b)=>a+b,0);
const own=(o,k)=>Object.hasOwn(o,k);
const finite=(x,name='quantity')=>{assert(Number.isFinite(x),name+' must be finite');return x;};
const nn=(x,name='quantity')=>{finite(x,name);assert(x>=0,name+' must be nonnegative');return x;};
const map=(v,{nonnegative=true}={})=>{
 assert(v&&typeof v==='object'&&!Array.isArray(v),'named finite inventory required');assert(keys(v).length,'empty inventory');
 for(const [k,n] of Object.entries(v))nonnegative?nn(n,k):finite(n,k);return v;
};
const exactKeys=(a,b)=>assert.deepEqual(keys(a),keys(b),'named stores must persist; include all zero stores at genesis');
export function near(actual,expected,{absolute=1e-10,relative=1e-10,scale=Math.max(Math.abs(actual),Math.abs(expected))}={},name='residual'){
 finite(actual,name);finite(expected,name);nn(absolute);nn(relative);nn(scale);
 const error=actual-expected,limit=absolute+relative*scale;
 assert(Math.abs(error)<=limit,name+': '+error+' > '+limit);
 return Math.abs(error);
}
/** Ledger transfers across explicitly named water stores in kg of H2O on the
 * ENTIRE finite footprint. Include outward-to-local-export trap as a store,
 * do not use a mathematical sink 'outside'. Direction matters, gross positive.
 * ordered only when adapter exposes the actual transfer order, not aggregates.
 */
export function auditWaterKg(before,after,transfers,{ordered=false,tolerance={absolute:1e-9,relative:1e-11}}={}){
 map(before);map(after);exactKeys(before,after);assert(Array.isArray(transfers),'missing independently reported transfers');
 const net=Object.fromEntries(keys(before).map(k=>[k,0])),sequential={...before};
 let gross=0;
 for(const {from,to,kg} of transfers){
  assert(own(before,from)&&own(before,to)&&from!==to,'water transfer must be between finite stores');nn(kg,'H2O transfer kg');
  if(ordered){assert(sequential[from]+1e-9>=kg,'donor overspent');sequential[from]-=kg;sequential[to]+=kg;}
  net[from]-=kg;net[to]+=kg;gross+=kg;
 }
 let maxError=0;
 for(const k of keys(net))maxError=Math.max(maxError,near(after[k]-before[k],net[k],{...tolerance,scale:Math.max(before[k],after[k],Math.abs(net[k]))},'water '+k));
 const totalError=near(sum(after),sum(before),tolerance,'total H2O kg');
 return {totalKg:sum(after),grossKg:gross,maxErrorKg:maxError,totalErrorKg:totalError};
}
/** J for whole footprint. H may be signed relative to a declared reference.
 * Inputs/outflows positive. Internal energy transfers must name both stores.
 * All latent heat already included in H (do NOT also log it as source).
 * Each external channel is allowlisted; for an uncalibrated chemical enthalpy,
 * use status 'unknown' and do NOT call this (NO-GO thermal coupling).
 */
export function auditEnergyJ(before,after,ledger,{allowedBoundary=[],nonnegativeStores=[],tolerance={absolute:1e-5,relative:1e-10}}={}){
 map(before,{nonnegative:false});map(after,{nonnegative:false});exactKeys(before,after);
 for(const k of nonnegativeStores){assert(own(before,k));nn(before[k],k);nn(after[k],k);}
 assert(ledger&&Array.isArray(ledger.internal)&&Array.isArray(ledger.boundary),'energy channels required (no unknown→zero)');
 const net=Object.fromEntries(keys(before).map(k=>[k,0]));let inJ=0,outJ=0,internalJ=0;
 for(const {from,to,J} of ledger.internal){
  assert(from!==to&&own(before,from)&&own(before,to),'invalid internal energy transfer');nn(J,'internal J');
  net[from]-=J;net[to]+=J;internalJ+=J;
 }
 for(const {channel,store,inJ:qin,outJ:qout} of ledger.boundary){
  assert(allowedBoundary.includes(channel)&&own(before,store),'unapproved external energy channel '+channel);nn(qin,'incoming J');nn(qout,'outgoing J');
  net[store]+=qin-qout;inJ+=qin;outJ+=qout;
 }
 let maxStoreErrorJ=0;
 for(const k of keys(net))maxStoreErrorJ=Math.max(maxStoreErrorJ,near(after[k]-before[k],net[k],{...tolerance,scale:Math.max(Math.abs(after[k]),Math.abs(before[k]),Math.abs(net[k]))},'enthalpy '+k));
 const totalErrorJ=near(sum(after)-sum(before),inJ-outJ,{...tolerance,scale:Math.max(...values(before).map(Math.abs),...values(after).map(Math.abs),inJ,outJ)},'whole energy');
 return {inJ,outJ,internalJ,maxStoreErrorJ,totalErrorJ};
}
/** Reaction extents are moles per finite footprint; each named store is a
 * chemically specific molecule or ion in a reservoir/phase. Register all
 * formulae before genesis; no empty placeholder mineral, implicit reagent,
 * external carbon, oxygen, H2O or "new" acid. Charge in mol equivalents.
 */
export function auditMoles(before,after,formulae,reactions,{tolerance={absolute:1e-10,relative:1e-10}}={}){
 map(before);map(after);exactKeys(before,after);exactKeys(before,formulae);assert(Array.isArray(reactions),'reaction ledger required');
 const elements=new Set();
 for(const [k,f] of Object.entries(formulae)){
  assert(f&&Object.keys(f.atoms??{}).length&&Number.isInteger(f.charge),'known composition/charge required '+k);
  for(const [el,n] of Object.entries(f.atoms)){assert(/^[A-Z][a-z]?$/.test(el)&&Number.isInteger(n)&&n>0,'integer atom count '+k);elements.add(el);}
 }
 const balance=stock=>{
  const atoms=Object.fromEntries([...elements].map(k=>[k,0]));let charge=0;
  for(const [k,n] of Object.entries(stock)){const f=formulae[k];charge+=n*f.charge;for(const [el,a] of Object.entries(f.atoms))atoms[el]+=n*a;}
  return {...atoms,charge};
 };
 const net=Object.fromEntries(keys(before).map(k=>[k,0]));let grossReactionMoles=0;
 for(const {id,stoich,extentMol} of reactions){
  assert(typeof id==='string'&&id&&Object.keys(stoich??{}).length>0,'explicit stoichiometry');nn(extentMol,'extent mol');
  let reactant=false,product=false;
  for(const [k,n] of Object.entries(stoich)){
   assert(own(before,k),'undeclared reagent '+k);finite(n);
   reactant||=n<0;product||=n>0;net[k]+=n*extentMol;
  }
  assert(reactant&&product,'reaction needs both matter source and destination');
  for(const [name,n] of Object.entries(balance(stoich)))near(n,0,{absolute:1e-10,relative:0},id+' stoichiometry '+name);
  grossReactionMoles+=extentMol;
 }
 let maxStoreErrorMol=0;
 for(const k of keys(net))maxStoreErrorMol=Math.max(maxStoreErrorMol,near(after[k]-before[k],net[k],{...tolerance,scale:Math.max(before[k],after[k],Math.abs(net[k]))},'moles '+k));
 const a=balance(before),b=balance(after);let maxAtomOrChargeErrorMol=0;
 for(const k of keys(a))maxAtomOrChargeErrorMol=Math.max(maxAtomOrChargeErrorMol,near(a[k],b[k],tolerance,'atoms/charge '+k));
 return {atomsMol:b,grossReactionMoles,maxStoreErrorMol,maxAtomOrChargeErrorMol};
}
/** Run on an immutable integer model-second grid. Observer sampling does NOT
 * change the numerical integration grid. Step receives an explicit dt and a
 * boundary-input function evaluated at its own stages (not a future snapshot).
 * Each output step is audited before proceeding; summaries may retain only endpoints.
 */
export function simulateFixed({initial,t0Seconds=0,untilSeconds,dtSeconds,advance,forcingAt,auditStep=()=>{},inspect=()=>{}}){
 for(const x of [t0Seconds,untilSeconds,dtSeconds])assert(Number.isSafeInteger(x),'integer model seconds');
 assert(dtSeconds>0&&untilSeconds>=t0Seconds&&(untilSeconds-t0Seconds)%dtSeconds===0,'common fixed grid');
 assert(typeof advance==='function'&&typeof forcingAt==='function');
 let state=structuredClone(initial);inspect(state,t0Seconds);
 for(let t=t0Seconds;t<untilSeconds;t+=dtSeconds){
  const before=structuredClone(state);
  // Caller gets an independent parameter object; bounds assert the actual time
  // is inside the step rather than indiscriminately reading tomorrow's frame.
  const get=second=>{
   finite(second);assert(second>=t&&second<=t+dtSeconds,'forcing outside integration step');return structuredClone(forcingAt(second));
  };
  const out=advance(state,{t0Seconds:t,dtSeconds,forcingAt:get});
  assert(out?.state&&out?.ledger!==undefined,'advance returns explicit next state and ledger');
  assert.deepEqual(state,before,'advance must not mutate supplied snapshot');
  auditStep(before,out.state,out.ledger,{t0Seconds:t,dtSeconds});
  state=structuredClone(out.state);inspect(state,t+dtSeconds);
 }
 return state;
}
export function replayCheck(setup,splitSecond){
 const common={...setup},full=simulateFixed(common),half=simulateFixed({...common,untilSeconds:splitSecond});
 const resumed=simulateFixed({...common,initial:half,t0Seconds:splitSecond});assert.deepEqual(resumed,full,'replay must be independent of viewing/visit split');
 assert.deepEqual(simulateFixed(common),full,'fresh run deterministic');return full;
}
/** Timestep refinement at the same physically elapsed duration and same input.
 * Extract intensive/stock metrics with explicitly sized absolute/relative tol.
 * PASS here = numerically stable in tested scenario, not scientifically calibrated.
 */
export function convergence(solutions,metrics){
 assert(solutions.length>=3,'three or more refinement levels');const report=[];
 for(const m of metrics){
  assert(typeof m.read==='function'&&typeof m.id==='string');nn(m.absolute);nn(m.relative);
  const a=solutions.map(m.read);a.forEach(finite);
  const diffs=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
  const fine=diffs.at(-1),coarse=diffs.at(-2),tol=m.absolute+m.relative*Math.max(Math.abs(a.at(-1)),Math.abs(a.at(-2)));
  report.push({id:m.id,values:a,diffs,fineError:fine,tolerance:tol,pass:fine<=tol&&(fine<=coarse*1.25||coarse<=tol)});
 }
 return {pass:report.every(r=>r.pass),report};
}
