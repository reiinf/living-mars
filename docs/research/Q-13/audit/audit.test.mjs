import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';import path from 'node:path';import {fileURLToPath} from 'node:url';
import {execFileSync} from 'node:child_process';import {gunzipSync} from 'node:zlib';import {createHash} from 'node:crypto';
const here=path.dirname(fileURLToPath(import.meta.url)),file=n=>path.join(here,n),read=n=>fs.readFileSync(file(n)),sha=x=>createHash('sha256').update(x).digest('hex');
test('raw TES paired records exact replay and predeclared coverage',()=>{
 assert.equal(sha(read('tes-sw-rows.tar.gz')),'6e88aadadc58d59ff0cdbbe01828d97cefdf0f24fcf6b26f4d5b769ff2fd8ee8');
 const actual=execFileSync('python3',[file('tes-sw.py'),'--summary'],{maxBuffer:10e6});assert.deepEqual(actual,read('tes-sw-summary.json'));
 const full=JSON.parse(execFileSync('python3',[file('tes-sw.py')],{maxBuffer:10e6}));
 assert.equal(full.rows.length,1785);const products=Object.values(full.products);
 assert.deepEqual(products.map(p=>p.bands.filter(b=>b.scoreEligible).length),[29,28,28,30]);assert.deepEqual(products.map(p=>p.index.group),['reference','reference','holdout','holdout']);
 for(const p of products){assert.equal(p.counts.invalidRadiometry,0);assert.equal(p.counts.lampGap,0);assert(p.calibration.recomputedVsArchiveAbs.max<3e-7);}
 for(const r of full.rows){assert(r.targetAltKm===0&&r.emission<=10&&r.incidence<=75&&r.LT>=10&&r.LT<=16.5);assert(Math.abs(r.mu-Math.cos(r.incidence*Math.PI/180))<1e-14);assert(r.A>0&&r.A<1);}
});
test('independent held-out SW scores byte replay and no false physical validation',()=>{
 const actual=execFileSync('node',[file('score-sw.mjs')],{maxBuffer:10e6}),stored=gunzipSync(read('score-sw-results.json.gz'));assert.deepEqual(actual,stored);
 const obj=JSON.parse(actual);assert(obj.outputs.baseline.groups.holdout.equal.rows===58);assert(obj.outputs.directional.groups.reference.equal.rows===57);
 assert(Math.abs(obj.outputs.baseline.groups.holdout.equal.bias-.10211505166396753)<1e-12);
 for(const x of Object.values(obj.outputs)){assert.equal(x.proxyGate.strictPhysicalGo,false);assert.equal(x.annual.exactBondNotObserved,true);assert.equal(x.annual.notIndependentScaled,true);}
});
test('actual candidate independent closure result not a physical thick-atmosphere go',()=>{
 const x=JSON.parse(read('kernel-results.json'));assert(x.tests.length>=6);
 for(const v of x.tests){assert(v.arithmeticPass,JSON.stringify(v));assert(v.energyStep<.1&&v.speciesMbarEq<1e-8);}
 const r=x.tests.find(v=>v.pressure===198);assert(r.pClampedColumns>0);
 const roots={solver:['../carbon/solver.mjs','../mars-q13-carbon/solver.mjs'],solar:['../solar/solar.mjs','../mars-q13-solar/solar.mjs'],surface:['../solar/surface.mjs','../mars-q13-solar/surface.mjs'],spectral:['../energy/non-gray.mjs','../mars-q13-energy/non-gray.mjs'],opacity:['../energy/opacity.json','../mars-q13-energy/opacity.json']};
 for(const [k,paths]of Object.entries(roots)){const p=paths.map(file).find(fs.existsSync);assert.equal(sha(fs.readFileSync(p)),x.source[k],k);}
});
