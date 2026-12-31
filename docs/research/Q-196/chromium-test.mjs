/** Actual pinned Actions Chromium exact math path, isolated temporary cache. */
import fs from 'node:fs';import path from 'node:path';import {fileURLToPath}from'node:url';import {build,binding,loadPrevious}from './producer.mjs';import {createHash}from'node:crypto';
const P=fileURLToPath(new URL('.',import.meta.url)),root=fileURLToPath(new URL('../../../',import.meta.url)),cache='/tmp/q196-chrome-full',exe=process.env.MARS_CHECKPOINT_CHROMIUM;
if(!exe)throw Error('locked Chrome binary path required');const R={scope:'actual locked Actions Chrome for Testing runtime locally; no GitHub job or deployment',cases:[]};
for(const asOf of ['2026-12-31T07:00:00.000Z','2027-01-01T07:00:00.000Z']){
 const b=await build({root,cache,asOf,browserExecutable:exe});const x=await binding(root,exe);
 try{
  const p=loadPrevious(cache,x);await x.runtime.validate(p.cps);await x.runtime.reset(await x.runtime.genesis());const rows=[...p.byModel.values()].sort((a,b)=>a.modelMs-b.modelMs);let checked=0;
  for(let i=0;i<rows.length;i+=16){const g=rows.slice(i,i+16),s=await x.runtime.sampleBatch(g.map(r=>r.modelMs));for(let j=0;j<g.length;j++){if(JSON.stringify(s[j])!==JSON.stringify(g[j].s))throw Error('Chromium direct mismatch '+g[j].modelMs);checked++}}
  const cp=p.cps.at(-1),direct=await x.runtime.checkpoint(cp.day);if(JSON.stringify(cp)!==JSON.stringify(direct))throw Error('Chromium checkpoint mismatch');
  const index=JSON.parse(fs.readFileSync(path.join(root,'data/checkpoints/index.json')));if(x.identity.mathSha256!==index.mathSha256)throw Error('published fingerprint mismatch');
  R.cases.push({asOf,identity:x.identity,identitySha256:x.identitySha256,runtime:x.producerRuntime,stats:b.stats,coverage:b.manifest.coverage,schedule:b.manifest.schedule,tiers:b.manifest.tiers.map(t=>({id:t.id,count:t.count,chunks:t.chunks.length,coverage:t.coverage})),independentFramesChecked:checked,tipExact:true,compatiblePublishedFingerprint:true,manifestSHA:createHash('sha256').update(fs.readFileSync(path.join(cache,'manifest.json'))).digest('hex')});console.log(JSON.stringify(R.cases.at(-1)));fs.writeFileSync(path.join(P,'chromium-results.json'),JSON.stringify(R,null,2)+'\n')
 }finally{await x.runtime.close()}
}
