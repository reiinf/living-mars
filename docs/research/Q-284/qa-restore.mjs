/** Q285 independent actual fallback and trust-boundary audit, local mock only.
 * A forged self-consistent manifest must NOT be considered authenticated by
 * hashes contained in that manifest. No remote writes, no arbitrary URL fetch.
 */
import fs from 'node:fs/promises';import path from 'node:path';import os from 'node:os';import{fileURLToPath}from'node:url';import{restorePublished,buildFromPublished}from'../Q-285/restore.mjs';import{identity,sha}from'../../../scripts/produce-checkpoints.mjs';import{publicBase}from'../../../.github/checkpoints/policy.mjs';
import {verifyContinuation} from '../Q-285/continuation-smoke.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),root=path.resolve(here,'../../..'),fixture=path.resolve(here,'../Q-285/fixture'),exe=process.env.MARS_CHECKPOINT_CHROMIUM;
if(!exe)throw Error('locked Chrome executable required');
const report=JSON.parse(await fs.readFile(path.join(here,'../Q-285/results.json'))),i=await identity(root);
const tmp=await fs.mkdtemp(path.join(os.tmpdir(),'q284-restore-'));let checks=0;const ck=(b,m)=>{if(!b)throw Error(m);checks++};
const bytes=await fs.readFile(path.join(fixture,'index.json')),old=JSON.parse(bytes);ck(sha(bytes)===report.baseManifestSha,'fixture identity');
const at=d=>new Date(i.clock.firstUtc(i.epoch+d*86400000)).toISOString(),asOf=at(259),now=Date.parse(asOf);
let reqs=[];const getter=(mutate=async(_rel,b)=>b)=>async(url,o)=>{
 ck(url.startsWith(publicBase),'fixed trusted origin');ck(o.redirect==='error'&&o.cache==='no-store','requested no redirect/no cache');
 const rel=url.slice(publicBase.length);reqs.push(rel);
 let b;try{b=await fs.readFile(path.join(fixture,rel))}catch{b=null}
 const v=await mutate(rel,b);if(v instanceof Response)return v;if(v===null)return new Response(null,{status:404});return new Response(v);
};
const exists=async p=>{try{await fs.stat(p);return true}catch(e){if(e.code!=='ENOENT')throw e;return false}};
const rejects=[];
async function verify(name,fetcher,expected='cold',when=now,pin=report.baseManifestSha){
 const cache=path.join(tmp,name),before=await fs.readdir(tmp),r=await restorePublished({root,cache,now:when,fetcher,trustedManifestSha:pin}).catch(e=>({status:'reject',reason:e.message}));
 ck(r.status===expected,name+' '+JSON.stringify(r));ck(!await exists(cache),'no partial cache '+name);ck(JSON.stringify((await fs.readdir(tmp)).sort())===JSON.stringify(before.sort()),'no temporary leftovers '+name);
 rejects.push({name,status:r.status,reason:r.reason});return r;
}
try{
 await verify('stale-target',getter(),'reject',Date.parse(at(207)));
 await verify('malformed-elapsed',getter(async(rel,b)=>rel==='index.json'?Buffer.from(JSON.stringify({...old,lastCompletedDay:128})):b));
 await verify('duplicate-manifest-descriptor',getter(async(rel,b)=>rel==='index.json'?Buffer.from(JSON.stringify({...old,shards:[old.shards[0],old.shards[1],old.shards[1]]})):b));
 await verify('redirect-response',getter(async(rel,b)=>rel==='index.json'?new Response(null,{status:302,headers:{location:'https://example.invalid/'}}):b),'reject');
 await verify('corrupted-utf8',getter(async(rel,b)=>rel==='index.json'?Buffer.from([255,254,123]):b));
 await verify('decoded-limit',getter(async(rel,b)=>rel===old.shards[1].href?new Response(Buffer.alloc(65537),{headers:{'content-encoding':'gzip','content-length':'123'}}):b),'reject');
 const cache=path.join(tmp,'already-exists');await fs.mkdir(cache);await fs.writeFile(path.join(cache,'sentinel'),'unchanged');
 const denied=await restorePublished({root,cache,now,fetcher:getter(),trustedManifestSha:report.baseManifestSha}).then(()=>false,()=>true);ck(denied,'existing cache reject');ck(await fs.readFile(path.join(cache,'sentinel'),'utf8')==='unchanged','existing cache not overwritten');
 const result=await buildFromPublished({root,cache:path.join(tmp,'fallback-cache'),out:path.join(tmp,'fallback-out'),asOf,browserExecutable:exe,trustedManifestSha:report.baseManifestSha,fetcher:getter(async(rel,b)=>rel===old.shards[1].href?null:b)});
 ck(result.restored.status==='cold'&&result.result.steps===259&&result.result.reused===0,'actual missing shard cold fallback');
 const fall=sha(await fs.readFile(path.join(tmp,'fallback-out','index.json')));
 ck(fall===report.sameIdentityRuns[0].manifestSha,'fallback exact genuine full-history manifest SHA');
 for(const d of result.result.index.shards)ck(sha(await fs.readFile(path.join(tmp,'fallback-out',d.href)))===d.sha256,'all staged shard SHA');
 // Attack simulation against synthetic fixture only: +1 Celsius on non-genesis tip
 // remains structurally valid but not canonical. A checksum delivered by the same
 // untrusted sender is not independent authentication.
 const forged=structuredClone(old),d0=old.shards.at(-1),fake=JSON.parse(await fs.readFile(path.join(fixture,d0.href)));
 fake.frame.temp+=1;const payload=Buffer.from(JSON.stringify(fake));const h=sha(payload),d=forged.shards.at(-1);Object.assign(d,{href:'shards/'+d.day+'-'+h+'.json',sha256:h,bytes:payload.length});
 const forgedBytes=Buffer.from(JSON.stringify(forged)),forgedGetter=getter(async(rel,b)=>rel==='index.json'?forgedBytes:rel===d.href?payload:b);
 ck(sha(forgedBytes)!==report.baseManifestSha,'independent trusted manifest pin differs');
 await verify('valid-no-independent-pin',getter(),'cold',now,null);
 await verify('valid-malformed-pin',getter(),'reject',now,'broken');
 await verify('valid-wrong-pin',getter(),'reject',now,'0'.repeat(64));
 await verify('forged-with-genuine-independent-pin',forgedGetter,'reject',now,report.baseManifestSha);
 await verify('forged-no-independent-pin',forgedGetter,'cold',now,null);
 // A caller-provided digest is a trust input, not a proof of provenance. Show
 // exact genuine pinned bytes still warm; no arbitrary supplied digest from Pages.
 const genuine=await restorePublished({root,cache:path.join(tmp,'authentic-prior'),now,fetcher:getter(),trustedManifestSha:report.baseManifestSha});
 ck(genuine.status==='warm'&&genuine.day===208&&genuine.manifestSha===report.baseManifestSha,'genuine independently pinned cache accepted');
 const freshDir=path.join(tmp,'fallback-out'),smoke=await verifyContinuation({root,previousDir:fixture,nextDir:freshDir,now,browserExecutable:exe,trustedManifestSha:report.baseManifestSha});
 ck(smoke.reused===2&&smoke.appended===2&&smoke.steps===51,'fresh independent suffix oracle');
 const smokeRejects=[];
 for(const age of [128,259]){
  const dir=path.join(tmp,'tampered-new-'+age);await fs.cp(freshDir,dir,{recursive:true});
  const m=JSON.parse(await fs.readFile(path.join(dir,'index.json'))),desc=m.shards.find(s=>s.day===age);
  const c=JSON.parse(await fs.readFile(path.join(dir,desc.href)));c.frame.temp+=1;
  const bytes=Buffer.from(JSON.stringify(c)),hash=sha(bytes);Object.assign(desc,{href:'shards/'+age+'-'+hash+'.json',sha256:hash,bytes:bytes.length});
  await fs.writeFile(path.join(dir,desc.href),bytes);await fs.writeFile(path.join(dir,'index.json'),JSON.stringify(m));
  let error=null;try{await verifyContinuation({root,previousDir:fixture,nextDir:dir,now,browserExecutable:exe,trustedManifestSha:report.baseManifestSha})}catch(e){error=String(e.message).split('\n')[0]}
  ck(error!==null,'altered '+age+' must fail continuation smoke');if(age===259)ck(error.includes('warm smoke mismatch'),'new physically plausible wrong suffix rejected by independent math');
  smokeRejects.push({age,error});
 }
 const output={status:'PASS after independent pin guard',checks,negativeCases:rejects,independentContinuationSmoke:smoke,smokeRejects,fallback:{status:result.restored.status,steps:result.result.steps,reused:result.result.reused,manifestSha:fall},syntheticTrustBoundary:{unsignedSameIdentityManifestWithGenuinePin:'reject',withoutIndependentPin:'cold',forgedTipTemperatureDeltaC:1,realSourceNotAltered:true,authenticPinnedStatus:genuine.status},sourceSha:sha(await fs.readFile(path.join(here,'../Q-285/restore.mjs')))};
 await fs.writeFile(path.join(here,'restore-results.json'),JSON.stringify(output,null,2)+'\n');console.log(JSON.stringify(output,null,2));
}finally{await fs.rm(tmp,{recursive:true,force:true})}
