/*
 * Q-02G independent unified audit. Run: node docs/research/Q-02G-audit.mjs
 * Historical controls only: node docs/research/Q-02G-audit.mjs 42
 * 86400-s model days. Only opening states/old V1 and local H2O solver use
 * repository physics; global species transfers and temperature independently
 * reimplemented. Frozen legacy config not deployed. No arbitrary life events.
 */
import fs from 'node:fs';
import {fileURLToPath} from 'node:url';
import path,{resolve} from 'node:path';
import assert from 'node:assert/strict';
import {createWorld,DAY,SITES} from '../../src/world.js';
import {localWaterStep} from '../../src/hydroclimate.js';
export const spec={
  "schema": 1,
  "worldId": "mars-01",
  "epoch": "2026-12-25T17:18:24.945Z",
  "seed": 241225,
  "genesis": {
    "temperatureC": -63,
    "pressureMbar": 6.36
  },
  "chapters": [
    {
      "id": "first-light",
      "fromDay": 0,
      "engine": "climate-v1",
      "heat": 1,
      "volatiles": 1
    },
    {
      "id": "species-ledger",
      "fromDay": 1,
      "engine": "climate-v5",
      "heat": 1,
      "volatiles": 1
    }
  ],
  "geology": {
    "gasMbarEq": 260,
    "heatDegreeEq": 600
  }
}; // Frozen 0.9.10 lab control; not public history.
export const names=['co2','n2','ar','o2','co','other'];
export const reservoirs=['air','deep','bound','escaped'];
export const map=f=>Object.fromEntries(names.map(k=>[k,f(k)])),sum=o=>names.reduce((v,k)=>v+o[k],0);
const MM={co2:44.0095,n2:28.0134,ar:39.948,o2:31.9988,co:28.0101,other:40};
export const R=3389500,G=3.71,NA=6.02214076e23,SEC=86400;
export const K=4*Math.PI*R*R*100/G; // kg per globally distributed mbar-q
export const ESC_J_KG=.5*5030**2, SUN_W=Math.PI*R*R*586.2;
const molecular={co2:9.6e22,n2:1.2e23,ar:4.2e22,o2:0,co:4.7e23,other:0};
export const supportedKgS=map(k=>molecular[k]*MM[k]/1000/NA);
// Atomic N from sputtering + photochemistry: debit the N2 reservoir by 14.0067 g/mol per N atom, never by 28.0134.
export const trackedKgS={...supportedKgS,n2:supportedKgS.n2+(5.4e23+3.3e23)*(MM.n2/2)/1000/NA};
export const qPerDay=massKgS=>massKgS*SEC/K, kgS=q=>q*K/SEC;
export function diag(a) {
  const P=sum(a),mol=names.reduce((x,k)=>x+a[k]/MM[k],0);
  return {P,M:mol ? P/mol:null,partial:map(k=>mol ? P*(a[k]/MM[k])/mol:0)};
}
const zero=()=>map(()=>0);
export const budget=(s,k)=>reservoirs.reduce((x,r)=>x+s[r][k],0);
export function noise(seed,day,i){let n=Math.imul(seed+day*101+i*113,0x45d9f3b); n=Math.imul(n^(n>>>16),0x45d9f3b);return ((n^(n>>>16))>>>0)/4294967296;}
export function snapshot(age,world=createWorld(spec)){
 const x=world.sample(world.epoch+age*DAY);
 if(age<1||!Number.isInteger(age)||!x.atmosphere) throw Error('Expect an integer species-ledger age >=1');
 return {day:age,temp:x.temp,heat:x.geology.heat,gas:structuredClone(x.atmosphere.state),
   sites:x.sites.map((s,i)=>{const h=x.hydrology.sites[i];
     return {...s,complexity:0,column:{ice:h.ice,liquid:h.liquid,vapor:h.vapor,groundTempC:h.groundTempC,liquidEndpoints:h.readiness.liquidEndpoints}};})};
}
export function law(name, vector=supportedKgS) {
 if(name==='v5')return air=>map(k=>air[k]*.00045);
 if(name==='none')return ()=>zero();
 if(!Number.isFinite(name)||name<0||names.some(k=>!Number.isFinite(vector[k])||vector[k]<0))throw Error('Bad absolute flux');
 return air=>map(k=>Math.min(air[k],qPerDay(name*vector[k])));
}
// Tick advances by one Earth day. A per-reservoir conserved mass is in q, not p_i.
export function step(s, getEscape, coeffs={heat:1,gas:1,oxidation:true}){
 const day=s.day+1, weather=.88+.16*noise(spec.seed,day,4)+.04*Math.sin(day*.27);
 const initialDeep=spec.geology.gasMbarEq, initialHeat=spec.geology.heatDegreeEq;
 const pre=diag(s.gas.air),oldDeep=sum(s.gas.deep);
 const pressFeedback=.007*Math.max(198-pre.P,0)*weather*coeffs.gas*Math.sqrt(Math.min(1,oldDeep/initialDeep));
 const frac=oldDeep===0 ? 0 : Math.min(oldDeep,pressFeedback)/oldDeep;
 const release=map(k=>Math.min(s.gas.deep[k],s.gas.deep[k]*frac));
 const air=map(k=>s.gas.air[k]+release[k]),deep=map(k=>s.gas.deep[k]-release[k]),bound={...s.gas.bound};
 const dryness=1-s.sites.reduce((v,t)=>v+t.water,0)/s.sites.length;
 const bind=coeffs.oxidation ? Math.min(air.o2*(.006+.009*dryness),Math.max(0,.02-bound.o2),air.o2):0;
 air.o2-=bind;bound.o2+=bind;
 const beforeEscape=diag(air),lost=getEscape(air);
 if(names.some(k=>!Number.isFinite(lost[k])||lost[k]<0||lost[k]>air[k]))throw Error('Escape outside available stock');
 const escaped=map(k=>s.gas.escaped[k]+lost[k]);for(const k of names)air[k]-=lost[k];
 const diagAir=diag(air),P=diagAir.P;
 const relax=.012*weather,heatDraw=Math.min(s.heat,65.5*relax*coeffs.heat*Math.sqrt(Math.min(1,s.heat/initialHeat)));
 const temp=s.temp+heatDraw+.017*(diagAir.partial.co2-6.36*.955)*relax+(-63-s.temp)*relax;
 const sites=s.sites.map((old,i)=>{
    const x=localWaterStep(old,SITES[i],s.day,s.temp,temp,P,diagAir.M??44.0095);
    return {water:x.water,life:x.life,complexity:x.complexity,settled:x.settled,column:x.column};
 });
 return {day,temp,heat:s.heat-heatDraw,gas:{air,deep,bound,escaped},sites,
   flow:{lost,release,bind,deltaPO2FromEscape:diagAir.partial.o2-beforeEscape.partial.o2}};
}
// Fluxes integrated separately from subtracting nearly equal large ledgers.
function accumulator(){const sums=zero(),corr=zero();return {add(v){for(const k of names){const y=v[k]-corr[k],t=sums[k]+y;corr[k]=(t-sums[k])-y;sums[k]=t;}},sums};}
export function series(open,getEscape,horizons,last=Math.max(...horizons),opts){
 if(!Number.isInteger(last)||last<open.day)throw Error('bad horizon');
 let s=open,minAir=Infinity;const trace=[],cum=accumulator(),milestones={heatEmpty:null,gasEmpty:null};
 const perSpeciesErr=zero();let peakP=diag(open.gas.air).P,peakPday=s.day,peakT=s.temp,peakTday=s.day;
 function collect(){
   const d=diag(s.gas.air);
   if(d.P>peakP){peakP=d.P;peakPday=s.day;}if(s.temp>peakT){peakT=s.temp;peakTday=s.day;}
   if(milestones.heatEmpty===null&&s.heat===0)milestones.heatEmpty=s.day;
   if(milestones.gasEmpty===null&&sum(s.gas.deep)===0)milestones.gasEmpty=s.day;
   if(horizons.includes(s.day))trace.push({age:s.day,P:d.P,T:s.temp,pCO2:d.partial.co2,pO2:d.partial.o2,qO2:s.gas.air.o2,
     escapedTotal:sum(s.gas.escaped),escapedSinceStart:sum(cum.sums),gas:sum(s.gas.deep),heat:s.heat,
     liquidKgM2:s.sites.map(x=>x.column.liquid),coverage:s.sites.map(x=>x.water),life:s.sites.map(x=>x.life)});
 }
 collect();
 for(;s.day<last;){s=step(s,getEscape,opts);cum.add(s.flow.lost);for(const k of names){minAir=Math.min(s.gas.air[k],minAir);
  perSpeciesErr[k]=Math.max(Math.abs(budget(s.gas,k)-budget(open.gas,k)),perSpeciesErr[k]);}collect();}
 return {trace,peakP,peakPday,peakT,peakTday,milestones,perSpeciesErr,minAir,
   fluxIntegralVsLedger:map(k=>s.gas.escaped[k]-open.gas.escaped[k]-cum.sums[k]),flowTotals:cum.sums};
}
export function runHistoricalBranches(B=42,vector=trackedKgS){
 const frozen=createWorld(spec),open=snapshot(B,frozen);
 const years=[365,3652,36525],h=[B, ...new Set([B+1,...years.filter(a=>a>B),801,1585,1723].filter(a=>a>B).sort((a,b)=>a-b))];
 const experiments=Object.fromEntries([['oldV5','v5'],['noEscape','none'],['trackedNandMolecules',1],['stress1000x',1000]].map(([key,l])=>[key,series(open,law(l,vector),h)]));
 const reference=years.map(age=>{const x=frozen.sample(frozen.epoch+age*DAY);return {age,P:x.pressure,T:x.temp,gas:x.geology.gas,heat:x.geology.heat,pO2:x.oxygenMbar,water:x.sites.map(s=>s.water)};});
 const P=170,q=P*.00045,mdot=kgS(q);
 return {B,K,reference,units:'age=Earth days from genesis; J/kg are ideal mechanical order of magnitude; atmospheric stocks and escape integrate in mbar of column weight',anchors:{q,mdot,maxSolar:SUN_W,oldMinW:mdot*ESC_J_KG,oldMinWPerIncoming:mdot*ESC_J_KG/SUN_W,flatT_at_198:-63+.017*(198-6.36*.955),idealMaxFinalEq:-63+.017*(sum(open.gas.air)+sum(open.gas.deep)-6.36*.955),massPerMbar:K,pO2PartialNotMass:diag(open.gas.air).partial.o2,weightO2:open.gas.air.o2,supportedKgS:vector,totalKGs:sum(vector),halfDays:Math.log(.5)/Math.log1p(-.00045)},experiments};
}
const nonO={co2:95.1,n2:2.59,ar:1.94,o2:0,co:.058,other:0};
const fracDeep={co2:.92,n2:.06,ar:.018,o2:0,co:.002,other:0};
const old=createWorld(spec),P=6.36,T=-63,pO2=.008268,initialGas=260,initialHeat=600;
export function genesis(){
 const ratios=map(k=>k==='o2'?pO2/P:(1-pO2/P)*nonO[k]/sum(nonO));
 const weights=map(k=>MM[k]*ratios[k]),air=map(k=>P*weights[k]/sum(weights));
 const deep=map(k=>fracDeep[k]*initialGas);
 return {day:0,temp:T,heat:initialHeat,gas:{air,deep,bound:zero(),escaped:zero()},
  sites:SITES.map(geo=>({water:0,life:0,complexity:0,settled:false,column:{ice:{valles:8,hellas:24,olympus:2}[geo.id],liquid:0,vapor:0,groundTempC:T+geo.warmth+3*Math.sin(geo.lat*.024),liquidEndpoints:0}}))};
}
const actualSample=(w,d)=>w.sample(w.epoch+d*DAY);
const close=(a,b,abs=1e-10,rel=1e-10)=>assert.ok(Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=abs+rel*Math.max(Math.abs(a),Math.abs(b)),JSON.stringify({a,b,abs,rel}));
const H=[0,1,7,30,42,60,90,365,801,1585,1723,3652,36525];
const mark=()=>({firstLiquid:[null,null,null],firstWet:[null,null,null],lastLiquid:[null,null,null],heatEmpty:null,gasEmpty:null,peakP:[-Infinity,null],peakT:[-Infinity,null]});
const summarize=s=>{
 const a=diag(s.gas.air);
 return {day:s.day,P:a.P,T:s.temp,pO2:a.partial.o2,qO2:s.gas.air.o2,pCO2:a.partial.co2,
 gas:sum(s.gas.deep),heat:s.heat,escaped:sum(s.gas.escaped),bound:sum(s.gas.bound),
 liquid:s.sites.map(x=>x.column.liquid),wet:s.sites.map(x=>x.water),life:s.sites.map(x=>x.life)};
};
function track(m,row){
 const d=row.day;
 row.liquid.forEach((v,i)=>{if(v>=1e-6){if(m.firstLiquid[i]===null)m.firstLiquid[i]=d;m.lastLiquid[i]=d;}});
 row.wet.forEach((v,i)=>{if(v>=.025&&m.firstWet[i]===null)m.firstWet[i]=d;});
 if(m.heatEmpty===null&&row.heat===0)m.heatEmpty=d;
 if(m.gasEmpty===null&&row.gas===0)m.gasEmpty=d;
 if(row.P>m.peakP[0])m.peakP=[row.P,d];if(row.T>m.peakT[0])m.peakT=[row.T,d];
}
function oldRow(d){const s=actualSample(old,d);return {day:d,P:s.pressure,T:s.temp,pO2:s.oxygenMbar,gas:s.geology.gas,heat:s.geology.heat,liquid:s.hydrology?s.hydrology.sites.map(x=>x.liquid):[0,0,0],wet:s.sites.map(x=>x.water),life:s.sites.map(x=>x.life),
 ...(s.atmosphere?{escaped:sum(s.atmosphere.state.escaped),bound:sum(s.atmosphere.state.bound),qO2:s.atmosphere.state.air.o2,pCO2:s.atmosphere.diagnostics.species.co2.partialMbar}:{})};}
const roots=['oldV5','B42','unified'];
export function runUnified(){
 const initial=genesis(),state0=structuredClone(initial),B42=snapshot(42,old);
 const results=Object.fromEntries(roots.map(k=>[k,{milestones:mark(),trace:[]}]));
 let s0=state0,s42,B42Max=0,unifiedMax=0,prev;
 for(let d=0;d<=36525;d++){
  if(d>0)s0=step(s0,law(1,trackedKgS));
  if(d===42)s42=B42;else if(d>42)s42=step(s42,law(1,trackedKgS));
  const records={oldV5:oldRow(d),B42:d<42?oldRow(d):summarize(s42),unified:summarize(s0)};
  for(const k of roots){const r=records[k];track(results[k].milestones,r);if(H.includes(d))results[k].trace.push(r);}
  for(const k of names){
   unifiedMax=Math.max(unifiedMax,Math.abs(budget(s0.gas,k)-budget(initial.gas,k)));
   if(s42)B42Max=Math.max(B42Max,Math.abs(budget(s42.gas,k)-budget(B42.gas,k)));
  }
  prev=s0;
 }
 return {initial: summarize(initial),initialDetailed:initial,models:results,maxBudgetError:{unified:unifiedMax,B42:B42Max},oldV5ComparisonNote:'No resolved water/air before day1; missing not evidence of zero measured stock.'};
}
async function verify(results){
 const {compareObservations}=await import('../../src/comparison.js');
 const cfg=JSON.parse(fs.readFileSync(new URL('../../data/world.json',import.meta.url)));
 assert.equal(cfg.worldId,spec.worldId);assert.equal(cfg.seed,spec.seed);assert.equal(cfg.epoch,spec.epoch);
 assert.deepEqual(cfg.genesis,spec.genesis);assert.deepEqual(cfg.geology,spec.geology);
 assert.equal(cfg.historyRevision,'resolved-genesis-v1');assert.equal(cfg.chapters.length,1);assert.equal(cfg.chapters[0].engine,'climate-v6');assert.equal(cfg.chapters[0].fromDay,0);
 const obs=JSON.parse(fs.readFileSync(new URL('../../data/observation-clock.json',import.meta.url)));assert.equal(obs.initialRate,30);assert.deepEqual(obs.changes,[]);
 const w=createWorld(cfg),initial=genesis(),start=actualSample(w,0);
 close(start.pressure,P,1e-15,0);close(start.oxygenMbar,pO2,1e-15,0);assert.equal(start.temp,T);
 for(const k of names)for(const r of reservoirs)close(start.atmosphere.state[r][k],initial.gas[r][k],5e-14,0);
 assert.equal(start.geology.gas,260);assert.equal(start.geology.heat,600);assert.equal(start.atmosphere.fromDay,0);assert.equal(start.hydrology.fromDay,0);
 assert.equal(sum(start.atmosphere.state.escaped),0);assert.equal(sum(start.atmosphere.state.bound),0);
 for(let i=0;i<3;i++){const a=start.hydrology.sites[i],b=initial.sites[i].column;
  for(const k of ['ice','liquid','vapor','groundTempC'])close(a[k],b[k],1e-12,0);}
 const tol={mass:0,water:0,thermal:0};let exp=initial,prev,peakMassErr=0;const verifiedMilestones=mark();
 for(let d=0;d<=36525;d++){
  if(d!==0)exp=step(exp,law(1,trackedKgS));const s=actualSample(w,d);
  assert.equal(s.daily.engine,'climate-v6');assert.equal(s.atmosphere.fromDay,0);assert.equal(s.hydrology.fromDay,0);
  close(s.pressure,diag(exp.gas.air).P,2e-9);close(s.temp,exp.temp,1e-8);
  close(s.oxygenMbar,diag(exp.gas.air).partial.o2,1e-250,2e-6);close(s.geology.gas,sum(exp.gas.deep),1e-8);close(s.geology.heat,exp.heat,1e-8);
  for(const k of names){
   for(const r of reservoirs){const a=s.atmosphere.state[r][k],b=exp.gas[r][k];close(a,b,1e-9,1e-10);tol.mass=Math.max(tol.mass,Math.abs(a-b));
    if(prev&&['escaped','bound'].includes(r))assert.ok(a>=prev.atmosphere.state[r][k],`${d} ${r} ${k} declined`);
    if(prev&&r==='deep')assert.ok(a<=prev.atmosphere.state[r][k],`${d} deep ${k} increased`);
   }
   peakMassErr=Math.max(peakMassErr,Math.abs(budget(s.atmosphere.state,k)-budget(start.atmosphere.state,k)));
   if(k==='o2'||k==='other')assert.equal(s.atmosphere.state.escaped[k],0);
  }
  for(let i=0;i<3;i++){const a=s.hydrology.sites[i],b=exp.sites[i].column;for(const k of ['ice','liquid','vapor']){close(a[k],b[k],1e-7,1e-8);tol.water=Math.max(tol.water,Math.abs(a[k]-b[k]));}
   close(a.ice+a.liquid+a.vapor,initial.sites[i].column.ice,1e-8);assert.equal(s.sites[i].life,0);assert.equal(s.sites[i].settled,false);
  }
  tol.thermal=Math.max(tol.thermal,Math.abs(s.temp-exp.temp));track(verifiedMilestones,{day:d,P:s.pressure,T:s.temp,gas:s.geology.gas,heat:s.geology.heat,liquid:s.hydrology.sites.map(x=>x.liquid),wet:s.sites.map(x=>x.water)});prev=s;
 }
 assert.equal(verifiedMilestones.heatEmpty,results.models.unified.milestones.heatEmpty);
 assert.deepEqual(verifiedMilestones.firstLiquid,results.models.unified.milestones.firstLiquid);
 assert.deepEqual(verifiedMilestones.firstWet,results.models.unified.milestones.firstWet);
 for(const t of [0,.5,1.25,41.9,42,42.8,365,3652]){
  const a=actualSample(w,t),b=actualSample(w,t+1.25),comparison=compareObservations(a,w.epoch+t*DAY,b,w.epoch+(t+1.25)*DAY);
  assert.equal(comparison.airA,comparison.airB);assert.equal(a.daily.engine,'climate-v6');assert.equal(b.daily.engine,'climate-v6');assert.equal(comparison.waterA,comparison.waterB);
  assert.equal(comparison.core.find(x=>x.id==='pressure').status,'comparable');assert.equal(comparison.core.find(x=>x.id==='oxygen-partial').status,'comparable');
  assert.ok(comparison.gas.every(x=>x.status==='comparable'),JSON.stringify(comparison.gas));
  for(const k of names)close(a.atmosphere.diagnostics.species[k].partialMbar,diag(a.atmosphere.state.air).partial[k]);
 }
 const cap=start.atmosphere.escapeMethod?.diagnostics?.energy;
 const conditional100yrMbar=cap? qPerDay(cap.wind.capKgS+cap.euv.capKgS)*36525:null;
 return {historyRevision:cfg.historyRevision,conditional100yrMbar,allDays36526:true,checkedFracAB:8,peakMassErr,independentDeviation:tol,milestones:verifiedMilestones};
}

if(process.argv[1]&&resolve(process.argv[1])===fileURLToPath(import.meta.url)){
 if(process.argv[2]!==undefined){
  const B=Number(process.argv[2]);if(!Number.isInteger(B)||B<1||B>=36525)throw RangeError('1 <= B < 36525 completed Earth-model days required');
  console.log(JSON.stringify(runHistoricalBranches(B),null,2));
 }else{
  const result=runUnified();result.verified=await verify(result);console.log(JSON.stringify(result,null,2));
 }
}
