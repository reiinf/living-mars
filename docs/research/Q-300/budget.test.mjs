import assert from 'node:assert/strict';
import test from 'node:test';
import {mkdtempSync,writeFileSync,mkdirSync,symlinkSync,linkSync,rmSync} from 'node:fs';
import {tmpdir} from 'node:os';import {join} from 'node:path';
import {assess,stageSize,manifestSize} from './budget.mjs';
test('decimal platform and conservative project boundaries',()=>{
 for(const [x,expected] of [[0,'ok'],[719999999,'ok'],[720000000,'review'],[900000000,'review'],[900000001,'stop'],[1000000000,'stop'],[1000000001,'platform-limit']]) assert.equal(assess(x).band,expected);
 for(const x of [-1,0.2,NaN,Infinity,Number.MAX_SAFE_INTEGER+1])assert.throws(()=>assess(x));
});
test('actual staged uncompressed leaves, reject link and hard links',()=>{const p=mkdtempSync(join(tmpdir(),'budget-'));try{mkdirSync(join(p,'a'));writeFileSync(join(p,'a','data'),Buffer.alloc(10));writeFileSync(join(p,'index.html'),'hello');assert.equal(stageSize(p).files,2);assert.equal(stageSize(p).bytes,15);symlinkSync('index.html',join(p,'alias'));assert.throws(()=>stageSize(p));rmSync(join(p,'alias'));linkSync(join(p,'index.html'),join(p,'alias'));assert.throws(()=>stageSize(p));}finally{rmSync(p,{recursive:true,force:true});}});
test('checkpoint declared bytes are not public verification',()=>{const p=mkdtempSync(join(tmpdir(),'budget-'));try{const f=join(p,'index.json'),m={schema:'living-mars-checkpoints-v1',shards:[{href:'shards/a.json',bytes:12},{href:'shards/b.json',bytes:23}]};let b=JSON.stringify(m);writeFileSync(f,b);assert.equal(manifestSize(f).bytes,b.length+35);for(const s of [[...m.shards,m.shards[0]],[{href:'../x',bytes:1}],[{href:'ok',bytes:-1}],[{href:'ok',bytes:1.5}]]){writeFileSync(f,JSON.stringify({...m,shards:s}));assert.throws(()=>manifestSize(f));}}finally{rmSync(p,{recursive:true,force:true});}});
