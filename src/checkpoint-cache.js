// Optional static cache for completed canonical days. No writes, visitor
// state, forecasts, or changes to the underlying recurrence.
import {createWorld,DAY} from './world.js';
import {CHECKPOINT_SCHEMA,CHECKPOINT_STRIDE as STRIDE,CHECKPOINT_CAP as CAP,
 CHECKPOINT_ENGINE_PATHS,mathFingerprintInput} from './checkpoint-schema.js';
import {createObservationClock} from './observation-clock.js';
const HEX=/^[0-9a-f]{64}$/;
export const sha256=async bytes=>{
 const a=typeof bytes==='string'?new TextEncoder().encode(bytes):bytes;
 if(!globalThis.crypto?.subtle)throw Error('cache crypto unavailable');
 return [...new Uint8Array(await crypto.subtle.digest('SHA-256',a))].map(x=>x.toString(16).padStart(2,'0')).join('');
};
const parse=b=>JSON.parse(new TextDecoder('utf-8',{fatal:true}).decode(b));
const isInt=(x,lo,hi)=>Number.isInteger(x)&&x>=lo&&x<=hi;
export function validateManifest(m,clock,nowUtc,hashes){
 if(m?.schema!==CHECKPOINT_SCHEMA||m.strideDays!==STRIDE||m.coverageCapDay!==CAP||
   !isInt(m.lastCompletedDay,0,CAP)||m.worldSha256!==hashes.world||m.clockSha256!==hashes.clock||
   !HEX.test(m.engineSha256)||!HEX.test(m.mathSha256)||!Array.isArray(m.engineFiles)||
   m.engineFiles.length!==CHECKPOINT_ENGINE_PATHS.length)throw Error('checkpoint index identity');
 if(m.engineFiles.some((p,i)=>!Array.isArray(p)||p.length!==2||p[0]!==CHECKPOINT_ENGINE_PATHS[i]||!HEX.test(p[1])))throw Error('checkpoint engine paths');
 const at=Date.parse(m.generatedUtc);
 if(!Number.isSafeInteger(at)||new Date(at).toISOString()!==m.generatedUtc||
    at>nowUtc||at<clock.epoch||m.lastCompletedDay!==Math.floor((clock.modelAtUtc(at)-clock.epoch)/DAY))throw Error('checkpoint chronology');
 const expected=[];for(let d=0;d<=m.lastCompletedDay;d+=STRIDE)expected.push(d);
 if(expected.at(-1)!==m.lastCompletedDay)expected.push(m.lastCompletedDay);
 if(!Array.isArray(m.shards)||m.shards.length!==expected.length)throw Error('checkpoint sparse coverage');
 for(const [i,s] of m.shards.entries()){
  if(s.day!==expected[i]||!HEX.test(s.sha256)||!isInt(s.bytes,1,64*1024)||s.href!==`shards/${s.day}-${s.sha256}.json`)throw Error('checkpoint path');
 }
 return m;
}
// Bounded optional fetch; no response can force arbitrarily large parsing.
async function getBytes(fetcher,url,cap,mode='no-cache'){
 const ctrl=new AbortController(),timer=setTimeout(()=>ctrl.abort(),3000);
 try{
  const res=await fetcher(url,{cache:mode,signal:ctrl.signal,redirect:'error'});
  if(!res.ok)throw Error('cache file unavailable');
  if(+res.headers.get('content-length')>cap)throw Error('cache file too large');
  if(!res.body?.getReader){const b=new Uint8Array(await res.arrayBuffer());if(b.length>cap)throw Error('cache file too large');return b;}
  const reader=res.body.getReader(),parts=[];let n=0;
  try{while(true){const {done,value}=await reader.read();if(done)break;n+=value.length;if(n>cap)throw Error('cache file too large');parts.push(value);}}
  catch(e){await reader.cancel();throw e;}
  const bytes=new Uint8Array(n);let off=0;for(const p of parts){bytes.set(p,off);off+=p.length;}return bytes;
 }finally{clearTimeout(timer);}
}
const wait=()=>new Promise(r=>setTimeout(r,0));
export async function createCheckpointWorld({spec,worldBytes,clockPolicy,clockBytes,now=()=>Date.now(),fetcher=globalThis.fetch,
 baseUrl=new URL('../',import.meta.url),yieldControl=wait}){
 const genesis=createWorld(spec),epoch=genesis.epoch,clock=createObservationClock(epoch,clockPolicy);
 const stats={mode:'local',indexError:null,fetches:0,shardBytes:0,identityBytes:0,hits:0,misses:0,rejected:0,replayed:0};
 const indexed=new Map(),seeds=new Map([[0,genesis.checkpoint(0)]]),segments=new Map([[0,genesis]]);
 const unusable=new Set(),pending=new Map();let pinned=new Set([0]);
 const dayOf=ms=>Math.min(CAP,Math.max(0,Math.floor((ms-epoch)/DAY)));
 const baseOf=d=>Math.floor(d/STRIDE)*STRIDE;
 const latestDay=()=>dayOf(clock.modelAtUtc(now()));
 const bucketKeys=ranges=>{
  const result=new Set();for(const [start,end] of ranges){
   if(!Number.isFinite(start)||!Number.isFinite(end)||start>end||end>clock.modelAtUtc(now())&&end>epoch)throw Error('checkpoint view range');
   for(let b=baseOf(dayOf(start));b<=baseOf(dayOf(end));b+=STRIDE)result.add(b);
   if(result.size>3)throw Error('checkpoint request exceeds view budget');
  }return result;
 };
 const shouldCache=['climate-v8','climate-v9'].includes(spec.chapters?.[0]?.engine);
 // Before the first stride, the original genesis path is already cheaper
 // than loading and verifying an optional static index and all source files.
 if(shouldCache&&latestDay()>=STRIDE)try{
  const manifestBytes=await getBytes(fetcher,new URL('data/checkpoints/index.json',baseUrl),128*1024);stats.identityBytes+=manifestBytes.length;
  const [world,clockHash]=await Promise.all([sha256(worldBytes),sha256(clockBytes)]);
  const m=validateManifest(parse(manifestBytes),clock,now(),{world,clock:clockHash});
  const files=await Promise.all(CHECKPOINT_ENGINE_PATHS.map(async path=>{
   // Reuse the module URL's HTTP cache where possible. If Pages served a
   // mixed old/new graph, a byte or numeric mismatch disables the shortcut.
   const b=await getBytes(fetcher,new URL(path,baseUrl),1024*1024,'force-cache');stats.identityBytes+=b.length;
   return [path,await sha256(b)];
  }));
  if(JSON.stringify(files)!==JSON.stringify(m.engineFiles)||await sha256(JSON.stringify(files))!==m.engineSha256||
    await sha256(mathFingerprintInput(spec))!==m.mathSha256)throw Error('checkpoint source or runtime mismatch');
  for(const shard of m.shards)indexed.set(shard.day,shard);stats.mode='static';
 }catch(e){stats.indexError=String(e.message||e);}
 function prune(protectedKeys=new Set()){
  for(const key of segments.keys()){
   if(segments.size<=8)break;
   if(key===0||pinned.has(key)||protectedKeys.has(key))continue;
   segments.delete(key);
  }
 }
 function cacheSegment(base,w){segments.delete(base);segments.set(base,w);}
 async function readSeed(day){
  if(day>latestDay())return null;
  if(seeds.has(day))return seeds.get(day);
  const entry=indexed.get(day);if(!entry||unusable.has(day))return null;
  try{
   stats.fetches++;
   const bytes=await getBytes(fetcher,new URL('data/checkpoints/'+entry.href,baseUrl),entry.bytes,'force-cache');
   stats.shardBytes+=bytes.length;
   if(bytes.length!==entry.bytes||await sha256(bytes)!==entry.sha256)throw Error('checkpoint shard hash');
   const cp=parse(bytes);if(cp.day!==day||day>latestDay())throw Error('checkpoint shard day');
   createWorld(spec,{checkpoint:cp}); // strict frame, physical stock, notes, world-key check
   seeds.set(day,cp);stats.hits++;return cp;
  }catch(e){unusable.add(day);stats.rejected++;return null;}
 }
 async function makeSegment(base){
  if(segments.has(base))return;
  if(pending.has(base))return pending.get(base);
  const p=(async()=>{
   let cp=await readSeed(base);
   if(cp){cacheSegment(base,createWorld(spec,{checkpoint:cp}));return;}
   stats.misses++;
   // The latest usable earlier static checkpoint is enough. Never walk all
   // shards. Corrupt/missing cache degrades to a local deterministic replay.
   let prior=Math.max(0,...[...seeds.keys()].filter(d=>d<=base&&d<=latestDay()));
   const candidate=[...indexed.keys()].filter(d=>d>prior&&d<base&&d<=latestDay()&&!unusable.has(d)).at(-1);
   if(candidate!==undefined&&await readSeed(candidate))prior=candidate;
   cp=seeds.get(prior);
   // VIII resumes a segment. Bound every task to at most one stride, and keep
   // a sparse in-memory index (<= 288 records total over 100 model years).
   if(shouldCache){
    while(prior<base){
     const n=Math.min(base,(Math.floor(prior/STRIDE)+1)*STRIDE);
     const w=createWorld(spec,{checkpoint:cp});cp=w.checkpoint(n);stats.replayed+=n-prior;prior=n;
     seeds.set(prior,cp);await yieldControl();
    }
    cacheSegment(base,createWorld(spec,{checkpoint:cp}));
   }else{
    // Legacy test worlds have no persisted checkpoints. Preserve genesis
    // semantics without a second unsupported raw state format.
    genesis.checkpoint(base);cacheSegment(base,genesis);
   }
  })();
  pending.set(base,p);try{await p;}finally{pending.delete(base);}
 }
 return {
  epoch,
  get cacheStats(){return {...stats,segments:segments.size,seeds:seeds.size,
    retainedFrames:[...new Set(segments.values())].reduce((n,w)=>n+w.computedThrough()-w.baseDay+1,0)};},
  // Null = synchronously ready; otherwise only required buckets are warmed.
  prepare(ranges){
   const keys=bucketKeys(ranges);
   if([...keys].every(k=>segments.has(k)))return null;
   return (async()=>{for(const key of keys){await makeSegment(key);prune(keys);}})();
  },
  pin(ranges){
   pinned=bucketKeys(ranges);pinned.add(0);prune();
  },
  sample(ms=epoch){
   if(!Number.isFinite(ms))throw Error('invalid checkpoint sample time');
   // Do not surface future states from public cache; the world engine alone
   // computes day+1 internally for the explanatory full 24 h rate.
   if(dayOf(ms)>latestDay()||ms>Math.max(epoch,clock.modelAtUtc(now())))throw Error('future checkpoint query');
   const day=dayOf(ms),base=baseOf(day),w=segments.get(base);
   if(!w)throw Error('checkpoint segment not prepared');
   segments.delete(base);segments.set(base,w);
   const before=w.computedThrough(),s=w.sample(ms);stats.replayed+=Math.max(0,w.computedThrough()-before);return s;
  }
 };
}
