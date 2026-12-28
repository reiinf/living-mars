import assert from'node:assert/strict';import fs from'node:fs';import{createHash}from'node:crypto';
const read=n=>fs.readFileSync(new URL('./'+n,import.meta.url)),hash=b=>createHash('sha256').update(b).digest('hex');
const a=read('modern-as-published.json'),b=read('modern-corrected.json');assert.equal(hash(a),'b1a786c64658594086e849c65db2ead1adf33f6d1a59c83c24af0b2f99ce74e2');assert.equal(hash(b),'35fa02b30f8a34c4a898930f60bf2c32e0635526d7453146f93bf10756391ebb');
const old=JSON.parse(a),fixed=JSON.parse(b);
assert.deepEqual(Object.keys(old),Object.keys(fixed));
for(const k of Object.keys(old)){const o=old[k],n=fixed[k],r1=o.ro,r2=n.ro;delete o.ro;delete n.ro;assert.equal(JSON.stringify(o),JSON.stringify(n),k);
 assert.equal(r1.length,r2.length);
 for(let i=0;i<r1.length;i++){
 const orig=r1[i],corr=r2[i];assert.equal(orig.file,corr.file);assert.equal(orig.observedColT,corr.observedColT);
 assert.deepEqual([corr.ls,corr.localTime],[[185.26,13.951],[185.49,13.287]][i]);
 }}
const ocs=read('prior-ocs.csv').toString().trim().split(/\r?\n/).map(x=>x.split(','));
assert.deepEqual(ocs.map(r=>[+r[14],+r[23]]),[[185.26,13.951],[185.49,13.287]]);
console.log('Q11 erratum: original preserved, corrected all 6 RO sets, all other output identical, metadata OCS agrees.');

