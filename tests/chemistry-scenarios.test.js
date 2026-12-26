import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createWorld,DAY} from '../src/world.js';
import {ABIOTIC_REACTIONS,CARRIERS,closedScenarioColumn,chemicalLedger,stoichiometryCheck,allocateClosedReactions,conditionalFreeEnergy,chemistryInventoryContext} from '../src/chemistry-scenarios.js';
const close=(a,b,tol=1e-10)=>assert.ok(Math.abs(a-b)<=tol*Math.max(1,Math.abs(a),Math.abs(b)),`${a} != ${b}`);
const stock=closedScenarioColumn;
const wet={liquidContact:true},dry={liquidContact:false};
function conservation(r){
 for(const [e,v] of Object.entries(r.before.byElement))close(v.total,r.after.byElement[e].total);
 close(r.before.chargeMolEquivalentsM2,r.after.chargeMolEquivalentsM2);
 for(const [k,n] of Object.entries(r.closing)){assert.ok(Number.isFinite(n)&&n>=0);assert.ok(r.consumed[k]<=r.before.byElement[Object.keys(CARRIERS[k].atoms)[0]].total+1e-10);}
 assert.equal(r.localActualDeltaGJm2,null);assert.equal(r.heatToWorldJm2,null);
}
test('all published formal reactions conserve every atom and net charge',()=>{
 for(const id of Object.keys(ABIOTIC_REACTIONS)){let r=stoichiometryCheck(id);assert.ok(r.balanced,id);assert.equal(r.charge,0);assert.ok(Object.values(r.atoms).every(v=>v===0));}
});
test('no abiotic model extent without specified stock; absence of liquid blocks aqueous pathways',()=>{
 const zero=stock({});const requests=Object.fromEntries(Object.keys(ABIOTIC_REACTIONS).map(k=>[k,100]));
 assert.deepEqual(allocateClosedReactions(zero,requests,wet).closing,zero);
 const s=stock({h2o:10,feo:4,fes:1,o2g:4,calcite:1,orthophosphate:1,hplus:3,cl:3,cog:2,calciumNitrate:3,calciumSulfate:1});
 const r=allocateClosedReactions(s,requests,dry);for(const [id,p] of Object.entries(r.planned))if(ABIOTIC_REACTIONS[id].requiresLiquid){assert.equal(p.allocatedExtentMolM2,0);assert.ok(p.phaseBlocked);}
 assert.equal(r.after.byElement.P.solid,2);assert.equal(r.after.byElement.P.aqueous,0);conservation(r);
 const noWater=allocateClosedReactions(stock({...s,h2o:0}),requests,wet);assert.equal(noWater.planned.phosphateRelease.allocatedExtentMolM2,0);
});
test('same oxygen stock cannot oxidize Fe and C and S independently',()=>{
 const s=Object.freeze(stock({h2o:20,feo:4,fes:1,cog:2,o2g:1}));
 const params={ironOxidation:1,carbonOxidation:1,sulfideOxidation:1};
 const r=allocateClosedReactions(s,params,wet);assert.equal(r.closing.o2g,0);for(const k of Object.keys(params))close(r.planned[k].allocatedExtentMolM2,.25);
 close(r.totalInternalElectronTransferMolM2,4);conservation(r);
 const again=allocateClosedReactions(r.closing,params,wet);assert.deepEqual(again.closing,r.closing);assert.equal(again.totalInternalElectronTransferMolM2,0);
 const alternate=allocateClosedReactions(s,{ironOxidation:1},wet);assert.equal(alternate.closing.feo,0);assert.equal(alternate.closing.cog,2);assert.equal(alternate.closing.fes,1);conservation(alternate);
});
test('one finite proton stock controls both carbonate and phosphate release; no phosphorus created',()=>{
 const s=stock({h2o:50,orthophosphate:1,calcite:1,hplus:1,cl:1,co2g:100,n2g:100});
 const r=allocateClosedReactions(s,{phosphateRelease:1,carbonateRelease:1},wet);
 close(r.closing.hplus,0);close(r.closing.hpo4,2/3);close(r.closing.hco3,1/3);close(r.after.byElement.P.total,2);close(r.after.byElement.P.solid,4/3);
 assert.equal(r.after.byElement.N.aqueous,0);assert.equal(r.closing.n2g,100);conservation(r);
 const repeated=allocateClosedReactions(r.closing,{phosphateRelease:1,carbonateRelease:1},wet);close(repeated.planned.phosphateRelease.allocatedExtentMolM2,0);
});
test('products cannot be borrowed from future step; nitrate is not N₂ fixation, sulfate is not sulfide',()=>{
 const s=stock({h2o:5,calciumNitrate:1,calciumSulfate:1,cog:2,n2g:4});
 const req={nitrateRelease:1,nitrateReduction:1,sulfateRelease:1};const r=allocateClosedReactions(s,req,wet);
 assert.equal(r.planned.nitrateReduction.allocatedExtentMolM2,0);assert.equal(r.closing.no3,2);assert.equal(r.closing.so4,1);assert.equal(r.closing.n2g,4);conservation(r);
 const r2=allocateClosedReactions(r.closing,req,wet);assert.equal(r2.closing.no2,1);assert.equal(r2.closing.no3,1);assert.equal(r2.closing.co2g,1);assert.equal(r2.totalInternalElectronTransferMolM2,2);conservation(r2);
});
test('hundreds of mixed demands retain C/N/P/S/Fe, every atom, charge; no negative inventory',()=>{
 let seed=120426;const random=()=>((seed=(1664525*seed+1013904223)>>>0)/2**32);
 for(let i=0;i<500;i++){
  const hplus=random()*3,no3=random(),na=no3,opening=stock({h2o:20,hplus,cl:hplus,no3,na,co2g:random(),n2g:random(),cog:random(),feo:random(),fes:random(),o2g:random(),calcite:random(),orthophosphate:random(),calciumNitrate:random(),calciumSulfate:random()});
  const req=Object.fromEntries(Object.keys(ABIOTIC_REACTIONS).map(id=>[id,random()*2]));
  const r=allocateClosedReactions(opening,req,{liquidContact:random()>.3}); conservation(r);
  for(const [id,p] of Object.entries(r.planned)){assert.ok(p.allocatedExtentMolM2<=p.requestedExtentMolM2);assert.ok(p.allocatedExtentMolM2>=0);}
  for(const [k,m] of Object.entries(r.consumed))assert.ok(m<=opening[k]+1e-10);
 }
});
test('unknown ΔG is never free energy or zero; reversible ceilings/floors are not heat',()=>{
 assert.deepEqual(conditionalFreeEnergy(1),{deltaGJm2:null,reversibleWorkCeilingJm2:null,reversibleInputFloorJm2:null});
 assert.deepEqual(conditionalFreeEnergy(2,-100),{deltaGJm2:-200,reversibleWorkCeilingJm2:200,reversibleInputFloorJm2:0});
 assert.deepEqual(conditionalFreeEnergy(2,100),{deltaGJm2:200,reversibleWorkCeilingJm2:0,reversibleInputFloorJm2:200});
});
test('reject missing amounts, illegal input and charge imbalance',()=>{
 assert.throws(()=>closedScenarioColumn({feo:null}));assert.throws(()=>closedScenarioColumn({feo:NaN}));assert.throws(()=>closedScenarioColumn({xyz:1}));
 assert.throws(()=>chemicalLedger({feo:1}));assert.throws(()=>allocateClosedReactions(stock({hplus:1}),{},wet));
 assert.throws(()=>allocateClosedReactions(stock({}),{unknown:1},wet));assert.throws(()=>allocateClosedReactions(stock({}),{ironOxidation:-1},wet));assert.throws(()=>allocateClosedReactions(stock({}),{},{}));
 assert.throws(()=>conditionalFreeEnergy(1,Infinity));assert.throws(()=>conditionalFreeEnergy(-1));
});
test('selected scenario snapshot diagnostic never inserts an inventory; archival unknown remains unknown',()=>{
 const w=createWorld(JSON.parse(readFileSync(new URL('../data/world.json',import.meta.url))));
 for(const day of [0,.5,.999999,1,1.000001,12,365]){
  const s=w.sample(w.epoch+day*DAY),frozen=JSON.stringify(s);const v=s.geochemistry?.sites?.[0]??null,d=chemistryInventoryContext(v);
  assert.equal(d.observed,v!=null);assert.equal(d.rows.length,5);assert.equal(d.localChemicalEnergyJm2,null);assert.equal(d.localRedoxAvailable,null);
  for(const row of d.rows){assert.equal(row.localAvailableMolM2,null);assert.deepEqual(row.localGasSpecies,v?.elements?.[row.element]?.gasSpecies??null);assert.ok(row.sourceUrl.startsWith('https://doi.org/'));}
  assert.equal(JSON.stringify(s),frozen);assert.deepEqual(w.sample(w.epoch+day*DAY),s);assert.equal(s.living,0);
 }
});
