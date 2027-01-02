/** Local CLI rejection and clock boundary tests. No remote writes. */
import fs from 'node:fs/promises';import path from 'node:path';import assert from 'node:assert/strict';import {execFileSync} from 'node:child_process';import {fileURLToPath} from 'node:url';import {sha} from '../../../scripts/produce-checkpoints.mjs';import {generation,produce} from './producer.mjs';import {productionShape} from './production-input.mjs';
const root=fileURLToPath(new URL('../../../',import.meta.url));
const [work,previous,priorPin,seedZip,appendZip,trust,trustPin,sourceCommit]=process.argv.slice(2),exe=process.env.MARS_CHECKPOINT_CHROMIUM;
await fs.mkdir(work);let checks=0;const failures=[];const eq=(a,b)=>{assert.deepEqual(a,b);checks++};
for(const [input,asOf,next,end] of [
 ['2027-01-02T04:36:59.999Z','2027-01-02T04:36:00.000Z','2027-01-02T04:37:00.000Z','2027-01-02T10:37:00.000Z'],
 ['2027-01-02T04:37:00.000Z','2027-01-02T04:37:00.000Z','2027-01-03T04:37:00.000Z','2027-01-03T10:37:00.000Z'],
 ['2027-01-02T23:59:59.999Z','2027-01-02T23:59:00.000Z','2027-01-03T04:37:00.000Z','2027-01-03T10:37:00.000Z'],
 ['2028-02-29T04:37:55.999Z','2028-02-29T04:37:00.000Z','2028-03-01T04:37:00.000Z','2028-03-01T10:37:00.000Z']
]){const p=generation(Date.parse(input));eq([p.asOf,p.nextRunUtc,p.plannedEndUtc],[asOf,next,end]);assert(p.now<=Date.parse(input));checks++}
const before=sha(await fs.readFile(path.join(previous,'manifest.json')));eq(before,priorPin);
const opts={root,sourceCommit,trust,trustPin,seedZip,appendZip,previous,priorPin,controlledUtc:'2027-01-02T05:24:00.000Z',exe};
async function fail(name,change){const out=path.join(work,name);await assert.rejects(()=>produce({...opts,...change,out}));await assert.rejects(()=>fs.lstat(out),{code:'ENOENT'});eq(sha(await fs.readFile(path.join(previous,'manifest.json'))),before);checks+=2;failures.push(name)}
await fail('wrong-trust-pin',{trustPin:'0'.repeat(64)});
await fail('wrong-source',{sourceCommit:'0'.repeat(40)});
await fail('future-append',{controlledUtc:'2027-01-02T05:22:00.000Z'});
await fail('expired-append',{controlledUtc:'2027-01-05T05:24:00.000Z'});
await fail('wrong-retained-pin',{priorPin:'0'.repeat(64)});
await fail('missing-retained',{previous:path.join(work,'missing')});
const corrupted=path.join(work,'changed.zip');const bb=await fs.readFile(appendZip);bb[12]^=1;await fs.writeFile(corrupted,bb,{flag:'wx'});await fail('corrupt-append',{appendZip:corrupted});
const proof=JSON.parse(execFileSync('python3',['-c','import zipfile,sys; print(zipfile.ZipFile(sys.argv[1]).read("proof.json").decode())',appendZip],{encoding:'utf8'}));assert.throws(()=>productionShape(proof));checks++;
assert.throws(()=>productionShape({schema:'q309-local-raw-extension-v1'}));checks++;
const result={status:'PASS',checks,failures,productionShadowRejected:true,productionLocalRejected:true,priorManifestUnchanged:true,scope:'local negative checks and UTC schedule, production Actions adapter not invoked'};console.log(JSON.stringify(result,null,2))
