/** Derive Q317 inline last-verified metrics from exact stage worker and row index.
 * Q318 firstpaint already supplies Q316 reference disk; no duplicate preview. */
import fs from 'node:fs';import path from 'node:path';import assert from 'node:assert/strict';import {createHash} from 'node:crypto';import {packetFromReady,generate,verifyGenerated} from '../Q-317/static-bootstrap.mjs';
const [site,build,producer]=process.argv.slice(2),sha=b=>createHash('sha256').update(b).digest('hex');
const r=JSON.parse(fs.readFileSync(producer+'/receipt.json')),c=JSON.parse(fs.readFileSync(build+'/chain.json')),ready=JSON.parse(fs.readFileSync(build+'/static-ready-proof.json')),pointer=JSON.parse(fs.readFileSync(build+'/release/prime-pointer.json'));
assert.equal(ready.utcMs,r.presentation.currentUtcMs);assert.equal(ready.modelMs,r.presentation.currentModelMs);assert.equal(c.release,pointer.release);assert.equal(ready.descriptorSha256,pointer.descriptorSha256);
const descriptorPath=path.join(site,'docs/research/Q-295',pointer.release,'release.json'),d=JSON.parse(fs.readFileSync(descriptorPath)),file=path.join(site,'docs/research/Q-308/view/index.html'),templatePin=sha(fs.readFileSync(file));
const packet=packetFromReady({readyPath:build+'/static-ready.json',readyPin:ready.readySha256,expectedRowSha:ready.rowSha256,expectedIdentity:pointer.identity,expectedProjectedRowsSha:d.projectedRowsSha256,descriptorPath,descriptorPin:pointer.descriptorSha256,now:r.plan.now});
const opts={template:file,templatePin,packet};const gen=generate(opts),out=build+'/bootstrap.html';fs.writeFileSync(out,gen.out,{flag:'wx'});assert.deepEqual(verifyGenerated(opts,out),gen.receipt);
assert(gen.out.toString().includes('q318-reference'));fs.writeFileSync(build+'/bootstrap-receipt.json',JSON.stringify(gen.receipt,null,2));fs.renameSync(out,file);console.log(JSON.stringify(gen.receipt,null,2));
