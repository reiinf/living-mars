import fs from 'node:fs';
import assert from 'node:assert/strict';
const read=p=>JSON.parse(fs.readFileSync(p,'utf8'));
const expected=read(new URL('./results.json',import.meta.url));
const actual=read(process.argv[2]||'/tmp/q21-local-result.json');
function cmp(a,b,path){
 if(typeof a==='number'){assert.ok(typeof b==='number'&&Number.isFinite(b)&&Math.abs(a-b)<=1e-10*Math.max(1,Math.abs(a)),`${path}: ${a} vs ${b}`);return;}
 if(a&&typeof a==='object'){
  assert.ok(b&&typeof b==='object',path);assert.deepEqual(Object.keys(b),Object.keys(a),path);
  for(const k of Object.keys(a))cmp(a[k],b[k],`${path}/${k}`);return;
 }
 assert.deepEqual(b,a,path);
}
cmp(expected,actual,'results');
console.log('PASS: all Q21 trajectory summaries and common-forcing SHA independently reproduced.');
