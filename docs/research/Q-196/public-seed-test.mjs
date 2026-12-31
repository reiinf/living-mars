/** Independently verify actual public checkpoint bytes under locked Chrome and
 * resume exact future samples from public tip, not a reconstruction of its history. */
import fs from 'node:fs';import path from 'node:path';import {fileURLToPath}from'node:url';import {binding,DAY,schedule}from './producer.mjs';import{previous}from '../../../scripts/produce-checkpoints.mjs';
const P=fileURLToPath(new URL('.',import.meta.url)),root=fileURLToPath(new URL('../../../',import.meta.url)),x=await binding(root,process.env.MARS_CHECKPOINT_CHROMIUM);
if(!x.runtime)throw Error('locked Chrome needed');
try{
 const p=previous('/tmp/q196-public-checkpoint',x);const cps=[...p.byDay.values()].map(v=>v.cp);await x.runtime.validate(cps);const tip=cps.at(-1),start=p.utc,end=Date.parse(schedule(start).plannedEndUtc);await x.runtime.reset(await x.runtime.genesis());
 const g=await x.runtime.checkpoint(tip.day);if(JSON.stringify(g)!==JSON.stringify(tip))throw Error('public exact tip mismatch');
 const m0=x.clock.modelAtUtc(start),m1=x.clock.modelAtUtc(end),points=new Set([m0,m1]);for(let t=start;t<=end;t+=1800000)points.add(x.clock.modelAtUtc(t));for(let d=Math.ceil((m0-x.epoch)/DAY);d<=Math.floor((m1-x.epoch)/DAY);d++)points.add(x.epoch+d*DAY);
 const rows=[...points].sort((a,b)=>a-b),direct=[];for(let i=0;i<rows.length;i+=16)direct.push(...await x.runtime.sampleBatch(rows.slice(i,i+16)));await x.runtime.reset(tip);let checks=0;
 for(let i=0;i<rows.length;i+=16){const s=await x.runtime.sampleBatch(rows.slice(i,i+16));for(let j=0;j<s.length;j++){if(JSON.stringify(s[j])!==JSON.stringify(direct[i+j]))throw Error('actual public tip future frame mismatch');checks++}}
 const r={status:'pass',scope:'actual public Q21 tip strict SHA validated, exact locked browser checkpoint and future direct parity',publicGeneratedUtc:p.index.generatedUtc,tipDay:tip.day,endUtc:new Date(end).toISOString(),futureFramesChecked:checks,mathSha256:x.identity.mathSha256,allFullSamplesExact:true};
 fs.writeFileSync(path.join(P,'public-seed-verification.json'),JSON.stringify(r,null,2)+'\n');console.log(r)
}finally{await x.runtime.close()}
