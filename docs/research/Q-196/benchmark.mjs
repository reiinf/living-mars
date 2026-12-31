/** Actual present+future daily reserve, three cadences on standard Node. */
import fs from 'node:fs';import path from 'node:path';import {fileURLToPath}from'node:url';import {build,binding,loadPrevious}from './producer.mjs';
const P=fileURLToPath(new URL('.',import.meta.url)),root=fileURLToPath(new URL('../../../',import.meta.url)),asOf='2026-12-31T07:00:00.000Z',R={scope:'actual same-IX full samples, current Node-local runner; no GitHub standard-host or browser runtime promise',asOf,cases:[]};
for(const cad of [300000,120000,60000]){
 const cache='/tmp/q196-bench-'+cad;const b=await build({root,cache,asOf,cadenceUtcMs:cad});const x=await binding(root),m=loadPrevious(cache,x),w=x.createWorld(x.spec);let checked=0;
 for(const r of m.byModel.values()){if(JSON.stringify(r.s)!==JSON.stringify(w.sample(r.modelMs)))throw Error('direct mismatch '+r.modelMs);checked++}
 const cp=m.cps.at(-1);if(JSON.stringify(cp)!==JSON.stringify(w.checkpoint(cp.day)))throw Error('checkpoint mismatch');
 R.cases.push({cadenceMinutes:cad/60000,stats:b.stats,coverage:b.manifest.coverage,schedule:b.manifest.schedule,tiers:b.manifest.tiers.map(t=>({id:t.id,count:t.count,chunks:t.chunks.length,coverage:t.coverage,compressedBytes:t.chunks.reduce((s,x)=>s+x.bytes,0),rawBytes:t.chunks.reduce((s,x)=>s+x.rawBytes,0),maxChunk:Math.max(...t.chunks.map(d=>d.bytes))})),independentFramesChecked:checked,tipExact:true});console.log(JSON.stringify(R.cases.at(-1)));fs.writeFileSync(path.join(P,'benchmark.json'),JSON.stringify(R,null,2)+'\n')
}
