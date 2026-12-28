import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';import {data,dataSHA,dustWeights,sampleSensitivity,pressureBins} from './weights.mjs';
const eps=(a,b,tol=1e-10)=>assert(Math.abs(a-b)<tol,`${a} vs ${b}`),sum=a=>a.reduce((a,b)=>a+b,0);
const v=JSON.parse(fs.readFileSync(new URL('./validation.json',import.meta.url)));
test('exact source-derived count and strict coverage',()=>{
 assert.equal(data.nSelected,3563);assert.equal(data.groups['32'].strict.n,58);assert.equal(data.groups['33'].strict.n,137);assert.equal(data.groups['32'].all.n+data.groups['33'].all.n,1488);
 assert.equal(sum(Object.values(data.rejectedReasons)),2075);assert(data.groups['32'].conditional.missingPerCell.median>.5&&data.groups['33'].conditional.missingPerCell.median>.5);
});
test('normalized optical fractions and no arbitrary pressure-bin subdivision',()=>{
 for(const my of [32,33])for(const kind of ['strict','conditional'])for(const cuts of [[1,.5,0],[1,2/3,1/3,0],[1,.75,.5,.25,0]]){
   const z=sampleSensitivity({my,kind,cuts});for(const w of [z.weights,z.weightsExt0,z.weightsExt2]){eps(sum(w),1);assert(w.every(x=>x>=0));}
 }
 assert.throws(()=>pressureBins(Array(12).fill(1/12),[1,.51,0]),RangeError);
 eps(sampleSensitivity({my:32,kind:'strict'}).weights[0],.4511066842134268);
});
test('known sampled local clock qualifier; no out-of-season or corrected-geometry silent fallback',()=>{
 const a=dustWeights({lat:40,ls:44.4,kind:'strict'});assert(a.known);eps(a.weights[0],.5482552783141261);assert.equal(a.node,'afternoon');assert.equal(a.date.distance,0);
 assert.equal(dustWeights({lat:40,ls:134.2,kind:'conditional',my:32}).weights,null);
 assert.equal(dustWeights({lat:40,ls:85,kind:'conditional'}).weights,null);
 assert.equal(dustWeights({lat:40,ls:45,kind:'strict'}).known,false);
 const y=dustWeights({lat:40,ls:45,kind:'strict',maxLsGap:1});assert(y.known&&y.date.distance>0);
});
test('predeclared cross-year conditional vs strict different result; no promotion',()=>{
 assert.equal(v.dataSHA,dataSHA);assert.equal(v.pairsConditional.nPaired,25);assert.equal(v.pairsStrict.nPaired,4);
 eps(v.pairsConditional.referenceToHoldoutRMSE,.05098757062463269);eps(v.pairsStrict.referenceToHoldoutRMSE,.0983326933051431);
 assert(v.pairsConditional.referenceToHoldoutRMSE<v.pairsConditional.baselineUniformRMSE);
 assert(v.pairsStrict.referenceToHoldoutRMSE>v.pairsStrict.baselineUniformRMSE);
});
test('all fixed-tau SW controls conserve; total surface and reflection invariant while layer heating varies',()=>{
 for(const r of v.control){eps(r.incoming,r.reflected+r.surfaceAbsorbed+sum(r.layerAbsorbed),1e-7);eps(sum(r.weights),1);assert(r.layerAbsorbed.every(x=>x>=0));const a=v.control.find(x=>x.tau===r.tau&&x.mu===r.mu&&x.shape==='uniform');eps(r.reflected,a.reflected,1e-6);eps(r.surfaceAbsorbed,a.surfaceAbsorbed,1e-6);}
 const z=v.representative.compare.find(x=>x.shape==='33-strict');assert(z.deltaLower< -1);eps(z.deltaLower+z.deltaUpper,0,1e-8);
});
