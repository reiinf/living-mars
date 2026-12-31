/** Independent exact Node snapshots, continuation, stale/incompatible/corrupt and transaction failure controls. */
import fs from 'node:fs';import path from 'node:path';import {fileURLToPath}from'node:url';import {createHash}from'node:crypto';import {binding,build,loadPrevious,schedule,DAY}from './producer.mjs';
const P=fileURLToPath(new URL('.',import.meta.url)),root=fileURLToPath(new URL('../../../',import.meta.url)),x=await binding(root),f=path.join(P,'fixture'),base=loadPrevious(f,x);
const sha=b=>createHash('sha256').update(b).digest('hex'),same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);let checks=0;const controls=[];
function check(a,b,label){if(!same(a,b))throw Error(label);checks++}
function direct(p){const w=x.createWorld(x.spec);let n=0;for(const r of [...p.byModel.values()].sort((a,b)=>a.modelMs-b.modelMs)){check(r.s,w.sample(r.modelMs),'full sample '+r.modelMs);n++}for(const cp of p.cps)check(cp,w.checkpoint(cp.day),'exact checkpoint');return n}
const fixtureFrames=direct(base);const n=base.m.tiers[0].count+base.m.tiers[1].count-base.byModel.size;check(base.m.coverage.startModelMs,x.epoch,'genesis coverage');
const overlap=[];for(const r of base.byTier.get('recent'))if(base.byTier.get('archive').some(a=>a.modelMs===r.modelMs))overlap.push(r.modelMs);
for(const t of overlap)check(base.byTier.get('archive').find(a=>a.modelMs===t),base.byTier.get('recent').find(a=>a.modelMs===t),'cross-tier overlap');
const current=Date.parse(base.m.generatedUtc);const future=[...base.byModel.values()].filter(r=>r.utcMs>current),past=[...base.byModel.values()].filter(r=>r.utcMs<=current);if(!future.length||!past.length)throw Error('not past+future');checks+=2;
const cache='/tmp/q196-qa-'+process.pid;fs.cpSync(f,cache,{recursive:true});const orig=fs.readFileSync(path.join(cache,'manifest.json'));const next={root,cache,asOf:'2026-12-31T08:00:00.000Z',historyUtcMs:2*3600000,cadenceUtcMs:300000,endUtcOverride:Date.parse('2026-12-31T11:00:00.000Z')};
async function fails(fn,msg){try{await fn()}catch(e){if(!String(e.message).includes(msg))throw e;controls.push(msg);checks++;return}throw Error('unexpected pass '+msg)}
await fails(()=>build({...next,beforeCommit:()=>{throw Error('simulated before commit failure')}}),'simulated before commit failure');check(sha(fs.readFileSync(path.join(cache,'manifest.json'))),sha(orig),'old manifest preserved');direct(loadPrevious(cache,x));
const b=await build(next),p=loadPrevious(cache,x);const warmFrames=direct(p);
let joined=0;for(const r of p.byModel.values()){const q=base.byModel.get(r.modelMs);if(q){check(r,q,'old new overlap');joined++}}
if(b.stats.seedDay!==170||b.stats.reused<1||b.stats.chunksReused<1)throw Error('not actual resume');checks+=3;
await fails(()=>build({...next,asOf:'2026-12-31T07:59:59.000Z'}),'stale generation');
await fails(()=>build({...next,endUtcOverride:Date.parse('2026-12-31T10:30:00.000Z')}),'coverage regression');
const currentB=fs.readFileSync(path.join(cache,'manifest.json')),wrong=JSON.parse(currentB);wrong.identity.mathSha256='0'.repeat(64);fs.writeFileSync(path.join(cache,'manifest.json'),JSON.stringify(wrong)+'\n');
await fails(()=>build(next),'prior invalid');fs.writeFileSync(path.join(cache,'manifest.json'),currentB);
const d=p.m.tiers[0].chunks[0],file=path.join(cache,d.href),raw=fs.readFileSync(file),bad=Buffer.from(raw);bad[20]^=1;fs.writeFileSync(file,bad);
await fails(()=>build(next),'prior invalid');const repaired=await build({...next,repair:true});const repairedP=loadPrevious(cache,x);const repairedFrames=direct(repairedP);check(repairedP.m,p.m,'repaired deterministic manifest');
const t1=Date.parse('2026-12-31T04:36:59.999Z'),t2=Date.parse('2026-12-31T04:37:00.000Z');check(schedule(t1).nextRunUtc,'2026-12-31T04:37:00.000Z','next schedule before');check(schedule(t2).nextRunUtc,'2027-01-01T04:37:00.000Z','next schedule exact');
const pick=(a,t)=>a.reduce((b,r)=>Math.abs(r.modelMs-t)<Math.abs(b.modelMs-t)?r:b,a[0]);const range=base.byTier.get('recent'),mid=(range[5].modelMs+range[6].modelMs)/2;const near=pick(range,mid);if(![range[5].modelMs,range[6].modelMs].includes(near.modelMs))throw Error('nearest');checks++;
// Between records no invented state: test exact solver differs, a client must return recorded full s, not interpolate physical values.
const real=x.createWorld(x.spec).sample(mid);if(same(near.s,real))throw Error('expected distinct between frames');checks++;
const report={status:'pass',scope:'independent actual full byte JSON sample parity and exact checkpoint all fields; no model client reconstruction',checks,fixtureFrames,warmFrames,repairedFrames,pastFrames:past.length,futureFrames:future.length,crossTierOverlap:overlap.length,duplicateTierCoordinates:n,oldNewOverlap:joined,manifestSHA:sha(orig),identitySHA:base.m.identitySha256,statsWarm:b.stats,statsRepair:repaired.stats,controls,nearestBetween:{targetModelMs:mid,selectedModelMs:near.modelMs,actualDifferent:true},fixtureCoverage:base.m.coverage};
fs.writeFileSync(path.join(P,'verification.json'),JSON.stringify(report,null,2)+'\n');console.log(JSON.stringify(report))
