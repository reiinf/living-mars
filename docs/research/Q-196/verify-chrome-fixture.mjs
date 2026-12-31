import fs from 'node:fs';import path from 'node:path';import {fileURLToPath}from'node:url';import {binding,loadPrevious}from './producer.mjs';
const P=fileURLToPath(new URL('.',import.meta.url)),root=fileURLToPath(new URL('../../../',import.meta.url)),exe=process.env.MARS_CHECKPOINT_CHROMIUM;if(!exe)throw Error('locked Chrome binary required');const x=await binding(root,exe);let checks=0;
try{
 const p=loadPrevious(path.join(P,'chrome-fixture'),x);await x.runtime.validate(p.cps);await x.runtime.reset(await x.runtime.genesis());const rows=[...p.byModel.values()].sort((a,b)=>a.modelMs-b.modelMs);
 for(let i=0;i<rows.length;i+=16){const g=rows.slice(i,i+16),s=await x.runtime.sampleBatch(g.map(r=>r.modelMs));for(let j=0;j<g.length;j++){if(JSON.stringify(s[j])!==JSON.stringify(g[j].s))throw Error('locked frame mismatch');checks++}}
 if(JSON.stringify(p.cps.at(-1))!==JSON.stringify(await x.runtime.checkpoint(p.cps.at(-1).day)))throw Error('locked tip mismatch');checks++;
 const nx=await binding(root),np=loadPrevious(path.join(P,'fixture'),nx);let differs=0;for(const r of rows){const a=np.byModel.get(r.modelMs);if(!a)throw Error('grid mismatch');if(JSON.stringify(a.s)!==JSON.stringify(r.s))differs++;checks++}
 try{loadPrevious(path.join(P,'fixture'),x);throw Error('mixed identity accepted')}catch(e){if(!String(e).includes('manifest identity'))throw e;checks++}
 try{loadPrevious(path.join(P,'chrome-fixture'),nx);throw Error('mixed identity accepted')}catch(e){if(!String(e).includes('manifest identity'))throw e;checks++}
 const R={status:'pass',checks,lockedFrames:rows.length,differentNodeFrames:differs,identity:x.identity,identitySha256:x.identitySha256,fixtureMathMatchesPublished:x.identity.mathSha256===JSON.parse(fs.readFileSync(path.join(root,'data/checkpoints/index.json'))).mathSha256};
 fs.writeFileSync(path.join(P,'chrome-fixture-verification.json'),JSON.stringify(R,null,2)+'\n');console.log(R)
}finally{await x.runtime.close()}
