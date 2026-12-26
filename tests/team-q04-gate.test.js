import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {createWorld,DAY} from '../src/world.js';
import {chemistryInventoryContext,closedScenarioColumn,allocateClosedReactions,conditionalFreeEnergy,CARRIERS,ABIOTIC_REACTIONS} from '../src/chemistry-scenarios.js';
const spec=JSON.parse(fs.readFileSync(new URL('./pre-energy-world.json',import.meta.url)));
const totals=stock=>Object.entries(stock).reduce((a,[id,n])=>{a.charge+=(CARRIERS[id].charge||0)*n;for(const [e,k] of Object.entries(CARRIERS[id].atoms))a[e]=(a[e]||0)+k*n;return a;},{charge:0});
function close(a,b){assert(Math.abs(a-b)<=1e-8*Math.max(1,Math.abs(a),Math.abs(b)),`${a} != ${b}`);}
// Independently follow the inventory across repeated reactions. A postulated
// closed demonstration may not manufacture matter from a future product,
// claim recovered energy from missing activities, or touch the live world.
test('Q04 repeated finite chemistry pathway does not reset or inflate elemental stocks',()=>{
 let seed=34122;const rand=()=>((seed=Math.imul(seed,1664525)+1013904223>>>0)/2**32);
 for(let trial=0;trial<50;trial++){
  const scale=10**(-2+4*rand()),pick=()=>scale*rand(),acid=pick(),salt=pick(),nitrate=pick(),nitrite=pick(),sulfate=pick(),ferrous=pick(),liquid=trial%4!==0;
  const initial=closedScenarioColumn({co2g:pick(),cog:pick(),o2g:pick(),n2g:pick(),feo:pick(),fe2o3:pick(),fes:pick(),calcite:pick(),orthophosphate:pick(),calciumNitrate:pick(),calciumSulfate:pick(),hplus:acid,na:salt+nitrate+nitrite,cl:salt+acid+2*ferrous,no3:nitrate,no2:nitrite,ca2:sulfate,so4:sulfate,fe2:ferrous,h2o:liquid?pick():0});
  const first=structuredClone(initial),initialTotal=totals(initial);let stock=initial;close(initialTotal.charge,0);
  for(let step=0;step<20;step++){
   const requests=Object.fromEntries(Object.keys(ABIOTIC_REACTIONS).map(id=>[id,pick()*2]));const before=structuredClone(stock),r=allocateClosedReactions(stock,requests,{liquidContact:liquid});assert.deepEqual(stock,before);assert.equal(r.localActualDeltaGJm2,null);assert.equal(r.heatToWorldJm2,null);
   for(const [id,n] of Object.entries(stock)){assert(Number.isFinite(r.closing[id])&&r.closing[id]>=0);assert(r.consumed[id]<=n+1e-9*Math.max(1,n));close(r.closing[id],n-r.consumed[id]+r.formed[id]);}
   for(const [id,planned] of Object.entries(r.planned)){assert(planned.allocatedExtentMolM2<=requests[id]+1e-10);if(!liquid&&ABIOTIC_REACTIONS[id].requiresLiquid){assert.equal(planned.allocatedExtentMolM2,0);assert.equal(planned.phaseBlocked,requests[id]>0);}}
   const now=totals(r.closing);for(const [k,v] of Object.entries(initialTotal))close(now[k],v);stock=r.closing;
  }
  assert.deepEqual(initial,first,'caller opening stock untouched over all subsequent steps');
 }
 const opening=closedScenarioColumn({calciumNitrate:1,cog:1,h2o:2});const r=allocateClosedReactions(opening,{nitrateRelease:1,nitrateReduction:1},{liquidContact:true});assert.equal(r.planned.nitrateReduction.allocatedExtentMolM2,0);assert.equal(r.closing.no3,2);const next=allocateClosedReactions(r.closing,{nitrateReduction:1},{liquidContact:true});assert.equal(next.planned.nitrateReduction.allocatedExtentMolM2,1);assert.deepEqual(conditionalFreeEnergy(1,null),{deltaGJm2:null,reversibleWorkCeilingJm2:null,reversibleInputFloorJm2:null});
});

test('Q04 real references never assign local inventory, redox availability or energy to the archived world',()=>{
 const w=createWorld(spec);
 for(const age of [0,.5,1-1/DAY,1,1+1/DAY,43.2,105.3,36525]){
  const s=w.sample(w.epoch+age*DAY),copy=structuredClone(s);
  for(let i=0;i<3;i++){
   const g=s.geochemistry?.sites?.[i]??null,q=chemistryInventoryContext(g);assert.equal(q.scope,'reference-only');assert.equal(q.observed,Boolean(g));assert.equal(q.localRedoxAvailable,null);assert.equal(q.localChemicalEnergyJm2,null);assert.deepEqual(q.rows.map(r=>r.element),['C','N','P','S','Fe']);
   for(const row of q.rows){assert.equal(row.localAvailableMolM2,null);assert.deepEqual(row.localGasSpecies,g?.elements?.[row.element]?.gasSpecies??null);assert(row.realMarsCarrier&&row.sourceUrl.startsWith('https://doi.org/'));if(row.localGasSpecies)row.localGasSpecies.push('QA sentinel');}
  }
  assert.deepEqual(s,copy);assert.deepEqual(w.sample(w.epoch+age*DAY),copy);assert.equal(s.living,0);assert(!s.notes.some(n=>/^(life-|city-|oxygen-bio)/.test(n.key)));
 }
});
