import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';import path from 'node:path';import {fileURLToPath} from 'node:url';import {execFileSync} from 'node:child_process';import {createHash} from 'node:crypto';import {gunzipSync} from 'node:zlib';
const here=path.dirname(fileURLToPath(import.meta.url)),file=n=>path.join(here,n),read=n=>fs.readFileSync(file(n)),sha=b=>createHash('sha256').update(b).digest('hex'),js=n=>JSON.parse(read(n)),gz=n=>JSON.parse(gunzipSync(read(n)));
const exec=(type,n,args=[])=>execFileSync(type,[file(n),...args],{maxBuffer:20e6});
test('new raw TES geometry, primary same-year local tau and no fallback',()=>{
 assert.deepEqual(exec('python3','tes-new.py',['--summary']),read('tes-new-summary.json'));
 assert.deepEqual(exec('python3','join-dust.py',['--summary']),read('dust-new-summary.json'));
 const x=JSON.parse(exec('python3','join-dust.py'));
 assert.equal(x.rows.length,1412);assert.equal(x.rows.filter(z=>z.dustMap.known).length,1223);
 assert.equal(Object.values(x.coverage).reduce((a,p)=>a+p.knownDustEligibleBands,0),105);
 for(const z of x.rows){assert(z.angularClosure&&z.dustMap.timeSupport&&z.dustMap.MY===z.my);
  if(z.dustMap.known){assert(z.dustMap.reliability>=.8&&z.dustMap.tauVisApprox===2.6*z.dustMap.tau93Local);}
  else assert.equal(z.dustMap.tauVisApprox,null);
 }
 assert.equal(sha(read('tes-new-rows.tar.gz')),x.tesSHA);assert.equal(sha(read('dust-new-maps.tar.gz')),x.sourceSHA);
});
test('same-state independent directional vs hemispheric and map masks; no full go',()=>{
 const x=gz('angle-results.json.gz'),s=gz('state-slice.json.gz'),g=x.groups.all,m=x.groups.mapCommon;
 assert.equal(Object.keys(s.rows).length,1412);assert.equal(g.rows,1223);assert.equal(g.bands,105);assert.equal(m.rows,990);assert.equal(m.bands,89);
 assert.equal(s.sourceUncompressedSHA256,'e510fb0ce803fb3ab4eebd3ff3b2bf8088f8539153a92fb51815d4fcb318e63b');
 assert.equal(sha(read('state-slice.json.gz')),x.source.state);assert.equal(sha(read('tes-new-rows.tar.gz')),x.source.tes);
 assert(g.cases.hg.equal.rmse<g.cases.q13HemiSameA.equal.rmse);
 assert(g.cases.sideLower.equal.rmse>=g.cases.hg.equal.rmse);
 assert(m.cases.hgMap.equal.rmse<m.cases.hg.equal.rmse-.01&&x.gates.hgMap.improve);
 assert(m.cases.hgMap.solar.withinCellRangePlus05>=.8);
 assert(x.groups.mapAttribution.sideLower.surfaceOnlyDeltaA>0);
 assert(Object.values(x.gates).every(v=>v.fullPhysicalGo===false));
 assert(Object.values(x.maxClosure).every(v=>v.maxBudgetResidual<1e-10&&v.maxTruncated<1e-10));
 assert(Math.max(...x.convergence.flatMap(z=>Object.values(z.delta).map(Math.abs)))<.01);
 const op=[file('../optics/optics.mjs'),file('../mars-q14-optics/optics.mjs')].find(fs.existsSync);
 const mp=[file('../surface/coarse-derived.json.gz'),file('../mars-q14-surface/coarse-derived.json.gz')].find(fs.existsSync);
 assert.equal(sha(fs.readFileSync(op)),x.source.optics);assert.equal(sha(gunzipSync(fs.readFileSync(mp))),x.source.map);
});
test('full outgoing hemisphere independent integrated directional energy regression',()=>{
 const x=js('angle-energy-results.json');assert.equal(x.cases.length,4);for(const r of x.cases)assert(r.pass);
 assert.deepEqual(exec('node','angle-energy.mjs'),read('angle-energy-results.json'));
});
test('actual epsilon-only opening-state budget reproducible',()=>{
 const x=js('epsilon-check.json');assert(x.pass&&x.alteredFrostBandSteps>0&&x.maxSpeciesMbarEq<1e-8);
 assert.deepEqual(exec('node','verify-epsilon.mjs'),read('epsilon-check.json'));
});
