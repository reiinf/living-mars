// Q285 separated research prototype: use only an already published owner-controlled
// same-identity Pages checkpoint. No active workflow or source mutation.
import fs from 'node:fs/promises';
import path from 'node:path';
import {randomBytes} from 'node:crypto';
import {build,stage,sha} from '../../../scripts/produce-checkpoints.mjs';
import {reference,verifyIndex,publicBase} from '../../../.github/checkpoints/policy.mjs';

const check=(v,m)=>{if(!v)throw Error(m)};
const decode=b=>JSON.parse(new TextDecoder('utf-8',{fatal:true}).decode(b));
async function get(rel,cap,fetcher){
 const r=await fetcher(publicBase+rel,{redirect:'error',cache:'no-store',signal:AbortSignal.timeout(15000)});
 if(r.status===404||r.status===410)return null;
 check(r.ok,'temporary HTTP failure '+r.status);
 const length=Number(r.headers.get('content-length')||0);
 // Content-Encoding may describe wire bytes; bound actual decoded body below.
 if(!r.headers.get('content-encoding')||r.headers.get('content-encoding')==='identity')
  check(Number.isFinite(length)&&length<=cap,'response exceeds size budget');
 const chunks=[];let n=0;
 for await(const b of r.body){n+=b.length;check(n<=cap,'response exceeds decoded size budget');chunks.push(b)}
 return Buffer.concat(chunks,n);
}
export async function restorePublished({root,cache,now,trustedManifestSha,fetcher=globalThis.fetch}){
 cache=path.resolve(cache);
 // No write into existing cache or source. Caller owns separate temporary directory.
 const r=path.resolve(root);
 check(!cache.startsWith(r+path.sep)&&cache!==r,'cache outside source required');
 try{await fs.lstat(cache);throw Error('cache already exists')}catch(e){if(e.code!=='ENOENT')throw e}
 const {x,source}=await reference(root,now); // canonical pinned genesis and runtime
 const b=await get('index.json',128*1024,fetcher);
 if(!b)return {status:'cold',reason:'previous index missing'};
 let m;
 try{m=decode(b)}catch{return {status:'cold',reason:'previous index invalid UTF-8/JSON'}}
 check(!(Date.parse(m?.generatedUtc)>now),'published index later than build UTC');
 try{verifyIndex(m,x,source,now)}catch{return {status:'cold',reason:'previous index incompatible/invalid'}}
 // SHA pin must come from the trusted prior verified Actions artifact/release
 // independently of this mutable Pages response. No pin means no warm reuse.
 if(trustedManifestSha==null)return {status:'cold',reason:'no independently trusted prior manifest pin'};
 check(typeof trustedManifestSha==='string'&&/^[0-9a-f]{64}$/.test(trustedManifestSha),'invalid trusted manifest pin');
 check(sha(b)===trustedManifestSha,'prior manifest does not match trusted release pin');
 // All descriptors and relative paths already checked by the existing verifier.
 const tmp=cache+'.restore-'+randomBytes(8).toString('hex');
 await fs.mkdir(tmp); await fs.mkdir(path.join(tmp,'shards'));
 try{
  let bytes=b.length;
  for(const s of m.shards){
   const data=await get(s.href,64*1024,fetcher);
   if(!data||data.length!==s.bytes||sha(data)!==s.sha256)
    return {status:'cold',reason:'missing/damaged shard '+s.day};
   // Additional strict payload guard before making any bytes available to producer.
   try{
    const cp=decode(data);
    check(cp.day===s.day,'shard age');
    x.createWorld(x.spec,{checkpoint:cp});
   }catch{return {status:'cold',reason:'invalid shard payload '+s.day}}
   bytes+=data.length; await fs.writeFile(path.join(tmp,s.href),data,{flag:'wx'});
  }
  await fs.writeFile(path.join(tmp,'index.json'),b,{flag:'wx'});
  await fs.rename(tmp,cache);
  return {status:'warm',day:m.lastCompletedDay,manifestSha:sha(b),shards:m.shards.length,bytes,index:m};
 }finally{await fs.rm(tmp,{recursive:true,force:true})}
}
export async function buildFromPublished({root,cache,out,asOf,browserExecutable,fetcher,trustedManifestSha}){
 const now=Date.parse(asOf);
 check(new Date(now).toISOString()===asOf,'exact UTC required');
 const restored=await restorePublished({root,cache,now,fetcher,trustedManifestSha});
 const result=await build({root,cache,asOf,browserExecutable});
 if(restored.status==='warm')check(result.resetReason===null,'producer rejected the restored browser identity');
 // Staging uses actual locked Chromium restore checks again.
 const deployed=await stage({root,cache,out,browserExecutable});
 return {restored,result,deployed};
}
