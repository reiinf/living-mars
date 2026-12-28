import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {createWorld,DAY} from '../src/world.js';
import {createObservationClock} from '../src/observation-clock.js';
import {createCheckpointWorld,sha256,validateManifest} from '../src/checkpoint-cache.js';
import {CHECKPOINT_SCHEMA,CHECKPOINT_ENGINE_PATHS,CHECKPOINT_STRIDE,CHECKPOINT_CAP,mathFingerprintInput} from '../src/checkpoint-schema.js';
const root=new URL('../',import.meta.url),file=p=>fs.readFileSync(new URL(p,root)),worldBytes=file('data/world.json'),clockBytes=file('data/observation-clock.json');
const spec=JSON.parse(worldBytes),clockPolicy=JSON.parse(clockBytes),epoch=Date.parse(spec.epoch),clock=createObservationClock(epoch,clockPolicy);
const baseline=createWorld(spec),stamp=d=>epoch+d*DAY;
const nowFor=d=>clock.firstUtc(stamp(d));
const json=x=>JSON.stringify(x),clone=x=>JSON.parse(json(x));
let fixturePromise;
async function fixture(){
 return fixturePromise??=(async()=>{
  const files=new Map(),engineFiles=await Promise.all(CHECKPOINT_ENGINE_PATHS.map(async p=>[p,await sha256(file(p))]));
  const shards=[];
  for(const day of [0,128,256,384,512,640,768,896,1000]){
   const cp=json(baseline.checkpoint(day)),hash=await sha256(cp),href=`shards/${day}-${hash}.json`;
   shards.push({day,href,sha256:hash,bytes:Buffer.byteLength(cp)});files.set('data/checkpoints/'+href,cp);
  }
  const m={schema:CHECKPOINT_SCHEMA,worldSha256:await sha256(worldBytes),clockSha256:await sha256(clockBytes),engineSha256:await sha256(json(engineFiles)),mathSha256:await sha256(mathFingerprintInput(spec)),engineFiles,
    lastCompletedDay:1000,generatedUtc:new Date(nowFor(1000)).toISOString(),coverageCapDay:CHECKPOINT_CAP,strideDays:CHECKPOINT_STRIDE,shards};
  files.set('data/checkpoints/index.json',json(m));return {files,m};
 })();
}
const hashes=m=>({world:m.worldSha256,clock:m.clockSha256});
test('raw exact round-trip, historical events and 24h endpoint through horizon',()=>{
 for(const d of [0,1,42,70,128,1000,36525]){
  const cp=clone(baseline.checkpoint(d)),w=createWorld(spec,{checkpoint:cp});
  for(const f of [0,.001,.2,.77]){
   const t=Math.min(stamp(CHECKPOINT_CAP),stamp(d+f));assert.deepEqual(w.sample(t),baseline.sample(t));
  }
  assert(w.computedThrough()<=Math.min(d+1,CHECKPOINT_CAP+1));
  assert(cp.notes.every(n=>n.day<=d));if(d>0)assert.throws(()=>w.sample(stamp(d-1)));
 }
 assert.throws(()=>baseline.checkpoint(CHECKPOINT_CAP+1));
});
test('reject impossible, stale or malformed internal checkpoint',()=>{
 const cp=baseline.checkpoint(128);
 for(const modify of [
  x=>{x.frame.day--},x=>{x.frame.sites[0].column.ice+=1},x=>{x.frame.sites[0].column.groundTempC=-300},
  x=>{x.frame.sites[0].life=0.1},x=>{x.frame.sites[0].water=.02},x=>{x.frame.oxygenMbar+=1},
  x=>{delete x.frame.escapeCarry},x=>{x.frame.escapeCarry.air.co2=Infinity},
  x=>{x.notes.push({day:129,key:'future',title:'future',text:'future'})},
  x=>{x.notes.push({day:128,key:'unknown',title:'fake',text:'fake'})},
  x=>{x.notes.push(x.notes.at(-1))},x=>{x.worldKey='other'}
 ]){const bad=clone(cp);modify(bad);assert.throws(()=>createWorld(spec,{checkpoint:bad}));}
 const imported=createWorld(spec,{checkpoint:cp});cp.frame.temp=999;assert.notEqual(imported.sample(stamp(128)).temp,999);
});
test('manifest strict identity, path, exact completed chronology, no future metadata',async()=>{
 const {m}=await fixture(),good=clone(m);
 assert.equal(validateManifest(good,clock,nowFor(1001),hashes(m)),good);
 for(const modify of [
  x=>{x.worldSha256='0'.repeat(64)},x=>{x.clockSha256='0'.repeat(64)},x=>{x.engineFiles.reverse()},
  x=>{x.generatedUtc=new Date(nowFor(2000)).toISOString()},x=>{x.generatedUtc=new Date(nowFor(1001)).toISOString()},
  x=>{x.shards[1].href='https://invalid.invalid/x'},x=>{x.shards[1].bytes=1000000},
  x=>{x.shards[1].day=129},x=>{x.shards.splice(1,1)},x=>{x.lastCompletedDay=1001},
 ]){const bad=clone(m);modify(bad);assert.throws(()=>validateManifest(bad,clock,nowFor(1001),hashes(m)));}
});
async function open(mode='ok',age=1000.125){
 const {files,m}=await fixture(),requests=[],time={v:nowFor(age)};
 const fetcher=async url=>{
  const p=new URL(url).pathname.replace('/living-mars/','');requests.push(p);
  let b=files.has(p)?files.get(p):CHECKPOINT_ENGINE_PATHS.includes(p)?file(p):null;
  if(mode==='missing'&&p.includes('index.json'))b=null;
  if(mode==='wrong'&&p.includes('index.json'))b=json({...m,mathSha256:'0'.repeat(64)});
  if(mode==='bad-shard'&&p.includes('/shards/'))b='bad';
  if(mode==='wrong-source'&&p==='src/world.js')b='corrupt source';
  return new Response(b||'',{status:b?200:404});
 };
 const w=await createCheckpointWorld({spec,worldBytes,clockPolicy,clockBytes,now:()=>time.v,fetcher,baseUrl:new URL('https://example.invalid/living-mars/'),yieldControl:()=>Promise.resolve()});
 return {w,time,requests};
}
test('lazy exact tail, random reverse archive, no eager download, max 3 buckets',async()=>{
 const {w,time,requests}=await open();
 assert.equal(w.cacheStats.mode,'static');
 await w.prepare([[stamp(936),stamp(1000.125)]]);w.pin([[stamp(936),stamp(1000.125)]]);
 assert.deepEqual(w.sample(stamp(1000.125)),baseline.sample(stamp(1000.125)));
 assert.equal(requests.filter(p=>p.includes('/shards/')).length,1);assert(w.cacheStats.replayed<=128);
 for(const d of [511.75,129.2,0,640,384.375,896,4,123,128,1000]){
  const t=stamp(d),range=[[Math.max(epoch,t-64*DAY),t],[stamp(1000),stamp(1000)]];
  await w.prepare(range);w.pin(range);assert.deepEqual(w.sample(t),baseline.sample(t));assert(w.cacheStats.segments<=8);
 }
 assert.throws(()=>w.prepare([[epoch,stamp(1000)]]));
 time.v=nowFor(2);assert.throws(()=>w.sample(stamp(3)));assert.deepEqual(w.sample(stamp(1.75)),baseline.sample(stamp(1.75)));
});
test('unavailable, stale engine, incompatible runtime and corrupted asset fallback',async()=>{
 for(const mode of ['missing','wrong','bad-shard','wrong-source']){
  const {w}=await open(mode);await w.prepare([[stamp(936),stamp(1000.125)]]);w.pin([[stamp(936),stamp(1000.125)]]);
  assert.deepEqual(w.sample(stamp(1000.125)),baseline.sample(stamp(1000.125)));
  assert(w.cacheStats.retainedFrames<=130);assert(w.cacheStats.seeds<=9);
  if(mode==='bad-shard')assert(w.cacheStats.rejected>=1);else assert.equal(w.cacheStats.mode,'local');
 }
 const {w,requests}=await open('ok',50.25);assert.equal(requests.length,0);assert(w.prepare([[epoch,stamp(50)]])===null);
});
