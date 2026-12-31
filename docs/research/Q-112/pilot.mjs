import {readFile} from 'node:fs/promises';import {createHash} from 'node:crypto';
import * as old from '../Q-64/model.mjs';import * as fast from './model.mjs';import * as profile from './profile-model.mjs';
let sha=a=>createHash('sha256').update(new Uint8Array(a.buffer,a.byteOffset,a.byteLength)).digest('hex');
for(const site of ['valles','hellas']){
 const b=await readFile('/tmp/q112-fixtures/'+site+'.bin');const x=old.unpack(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));
 const r0=new old.Solver(x).run(),r1=new fast.Solver(x).run(),r2=new profile.Solver(x).run();
 if(sha(r0.final)!==sha(r1.final)||sha(r0.final)!==sha(r2.final)||JSON.stringify(r0.rows)!==JSON.stringify(r1.rows)||JSON.stringify(r0.rows)!==JSON.stringify(r2.rows))throw Error('mismatch');
 console.log(site,r0.seconds,r1.seconds,r2.seconds,sha(r1.final),profile.profile);
 for(const k of Object.keys(profile.profile))profile.profile[k]=0;
}
