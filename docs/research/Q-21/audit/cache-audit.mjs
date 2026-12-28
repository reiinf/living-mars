import assert from 'node:assert/strict';
import {readFileSync as read,writeFileSync as write} from 'node:fs';
import {join,resolve} from 'node:path';import {pathToFileURL} from 'node:url';
import {createHash} from 'node:crypto';import {performance} from 'node:perf_hooks';
const dir=resolve(process.argv[2]||'mars-q21-browser');
const grab=async p=>await import(pathToFileURL(resolve(dir,p)));
const {createWorld,DAY}=await grab('src/world.js');
const {createObservationClock}=await grab('src/observation-clock.js');
const {createCheckpointWorld}=await grab('src/checkpoint-cache.js');
const {CHECKPOINT_SCHEMA,CHECKPOINT_STRIDE:stride,CHECKPOINT_CAP:cap,CHECKPOINT_ENGINE_PATHS:paths,mathFingerprintInput}=await grab('src/checkpoint-schema.js');
const worldBytes=read(join(dir,'data/world.json')),clockBytes=read(join(dir,'data/observation-clock.json'));
const spec=JSON.parse(worldBytes),clockPolicy=JSON.parse(clockBytes),world=createWorld(spec),epoch=world.epoch,clock=createObservationClock(epoch,clockPolicy),ms=d=>epoch+d*DAY;
const sha=x=>createHash('sha256').update(x).digest('hex'),buf=x=>Buffer.from(JSON.stringify(x)+'\n');
const MAX=cap,MAX_NOW=clock.firstUtc(ms(MAX));
let now=MAX_NOW,tests=0;const goodFiles=new Map(),fixture={};const failures=[];
const source=paths.map(p=>{const b=read(join(dir,p));goodFiles.set(p,b);return [p,sha(b)]});
const manifest={schema:CHECKPOINT_SCHEMA,worldSha256:sha(worldBytes),clockSha256:sha(clockBytes),engineFiles:source,engineSha256:sha(JSON.stringify(source)),mathSha256:sha(mathFingerprintInput(spec)),generatedUtc:new Date(now).toISOString(),lastCompletedDay:MAX,coverageCapDay:MAX,strideDays:stride,shards:[]};
function descriptor(cp){
 const b=buf(cp),digest=sha(b),href='shards/'+cp.day+'-'+digest+'.json';
 return {desc:{day:cp.day,href,sha256:digest,bytes:b.length},payload:b};
}
for(const day of [...Array(Math.floor(MAX/stride)+1)].map((_,i)=>i*stride).concat(MAX)){
 const cp=world.checkpoint(day),{desc,payload}=descriptor(cp);
 manifest.shards.push(desc);goodFiles.set('data/checkpoints/'+desc.href,payload);
 // JSON exactness (including carry and signed values).
 assert.deepEqual(JSON.parse(payload),cp);
 const restored=createWorld(spec,{checkpoint:JSON.parse(payload)});
 assert.deepEqual(restored.sample(ms(day+.125>MAX?day:day+.125)),world.sample(ms(day+.125>MAX?day:day+.125)));
}
goodFiles.set('data/checkpoints/index.json',buf(manifest));
async function build(modify=()=>{},n=MAX_NOW){
 let files=new Map(goodFiles),m=structuredClone(manifest),stats={fetches:0,bytes:0,paths:[]};
 now=n;modify(files,m);
 // A deliberately missing index may be injected by setting null.
 if(files.get('data/checkpoints/index.json')!==null)files.set('data/checkpoints/index.json',buf(m));
 const fetcher=async url=>{
  const u=new URL(url),p=u.pathname.slice('/living-mars/'.length);
  assert.equal(u.origin,'https://audit.invalid');
  stats.fetches++;stats.paths.push(p);
  const bytes=files.get(p);if(!bytes)return new Response('unavailable',{status:404});
  stats.bytes+=bytes.length;return new Response(bytes);
 };
 const w=await createCheckpointWorld({spec,worldBytes,clockPolicy,clockBytes,now:()=>now,fetcher,baseUrl:new URL('https://audit.invalid/living-mars/'),yieldControl:()=>Promise.resolve()});
 return {w,stats};
}
async function prepare(w,d,head=d){
 const ranges=[[ms(Math.max(0,d-64)),ms(d)],[ms(head),ms(head)]];
 await w.prepare(ranges);w.pin(ranges);
}
function exact(w,d){const t=ms(d);assert.deepEqual(w.sample(t),world.sample(t),`checkpoint mismatch at ${d}`);assert(w.sample(t).notes.every(n=>n.day<=Math.floor(Math.max(0,d))));}
async function run(label,fn){const t=performance.now();try{const out=await fn();tests++;fixture[label]={pass:true,...out};console.log('PASS',label,Math.round(performance.now()-t),JSON.stringify(out||{}));}catch(e){failures.push(label);fixture[label]={pass:false,error:String(e.stack)};console.error('FAIL',label,e);}}
await run('static random-order 128/36525 exact, capacity bounded',async()=>{
 const {w,stats}=await build(),days=[36525,0,.375,127.9999,128,128.125,129,255.999,256,256.75,365.5,1000,1000.27,1023,1024,36524.9,512,8192.25,43.25,30000.375,129.375];
 for(const d of days){await prepare(w,d,cap);exact(w,d);exact(w,Math.max(0,d-64));exact(w,cap);assert(w.cacheStats.retainedFrames<=8*(stride+2),JSON.stringify(w.cacheStats));}
 assert.equal(w.cacheStats.mode,'static');assert(w.cacheStats.hits>0);
 return {cache:w.cacheStats,network:stats.fetches,bytes:stats.bytes,cases:days.length};
});
const faults=[
 ['missing manifest',(files)=>files.set('data/checkpoints/index.json',null)],
 ['stale world digest',(_f,m)=>m.worldSha256='0'.repeat(64)],
 ['stale clock digest',(_f,m)=>m.clockSha256='1'.repeat(64)],
 ['stale runtime',(_f,m)=>m.mathSha256='2'.repeat(64)],
 ['future index',(_f,m)=>m.generatedUtc=new Date(MAX_NOW+1).toISOString()],
 ['invalid manifest path',(_f,m)=>m.shards[1].href='../../world.json'],
 ['duplicate descriptor',(_f,m)=>m.shards[1]=m.shards[0]],
 ['changed engine bytes',(f)=>f.set(paths[0],Buffer.concat([f.get(paths[0]),Buffer.from('\n// changed')]))],
 ['missing shard',(f,m)=>f.delete('data/checkpoints/'+m.shards.find(s=>s.day===896).href)],
 ['truncated shard',(f,m)=>{const p='data/checkpoints/'+m.shards.find(s=>s.day===896).href;f.set(p,f.get(p).subarray(0,40));}],
 ['corrupt unchanged-length shard digest',(f,m)=>{const p='data/checkpoints/'+m.shards.find(s=>s.day===896).href,b=Buffer.from(f.get(p));b[25]^=1;f.set(p,b);}],
 ['rehashed malformed raw frame shape',(f,m)=>changePayload(f,m,896,p=>{delete p.frame.escapeCarry})],
 ['rehashed impossible water ledger',(f,m)=>changePayload(f,m,896,p=>{p.frame.sites[0].column.ice+=100})],
 ['rehashed future note',(f,m)=>changePayload(f,m,896,p=>{p.notes.push({day:897,key:'future',title:'Future',text:'not happened'})})],
 ['rehashed cp wrong source',(f,m)=>changePayload(f,m,896,p=>{p.worldKey='wrong'})],
 ['rehashed impossible manufactured biology',(f,m)=>changePayload(f,m,896,p=>{p.frame.sites[0].life=.02;p.frame.stage=2})],
 ['rehashed impossible negative absolute temp',(f,m)=>changePayload(f,m,896,p=>{p.frame.sites[0].column.groundTempC=-300})]
];
function changePayload(f,m,day,fn){
 const j=m.shards.findIndex(s=>s.day===day),old=m.shards[j],cp=JSON.parse(f.get('data/checkpoints/'+old.href));fn(cp);const {desc,payload}=descriptor(cp);
 m.shards[j]=desc;f.set('data/checkpoints/'+desc.href,payload);
}
for(const [label,mod] of faults)await run(label,async()=>{
 const {w}=await build(mod);await prepare(w,1000.375);exact(w,1000.375);exact(w,960.375);
 return {mode:w.cacheStats.mode,rejected:w.cacheStats.rejected,error:w.cacheStats.indexError,replayed:w.cacheStats.replayed};
});
await run('rollback does not use or expose future snapshots',async()=>{
 const {w}=await build();await prepare(w,1000.25,cap);exact(w,1000.25);now=clock.firstUtc(ms(128.25));
 assert.throws(()=>w.sample(ms(1000)));await prepare(w,128.25);exact(w,128.25);assert.throws(()=>w.sample(ms(128.5)));return {mode:w.cacheStats.mode};
});
await run('checkpoint options cannot cross canonical/experimental boundary',async()=>{
 const cp=world.checkpoint(128);
 assert.throws(()=>createWorld(spec,{checkpoint:cp,experimentalHydrologyStepSeconds:10800}));
 const exp=createWorld(spec,{experimentalHydrologyStepSeconds:10800});
 assert.throws(()=>exp.checkpoint(128));return {};
});
await run('cache cold local fallback capped history exact',async()=>{
 const {w}=await build(f=>f.set('data/checkpoints/index.json',null));await prepare(w,cap);exact(w,cap);exact(w,cap-64);
 assert(w.cacheStats.retainedFrames<=8*(stride+2));return {cache:w.cacheStats};
});
await run('range abuse does not retain unbounded frames',async()=>{
 const {w}=await build();
 let rejected=false;try{await w.prepare([[epoch,ms(cap)]])}catch{rejected=true}
 if(!rejected)assert(w.cacheStats.segments<=8,JSON.stringify(w.cacheStats));
 return {rejected,cache:w.cacheStats};
});
if(process.argv[3])write(process.argv[3],JSON.stringify({tests,failures,fixture},null,2)+'\n');
console.log('TOTAL',tests,'pass,',failures.length,'failure',failures.join(', '));
process.exitCode=failures.length?1:0;
