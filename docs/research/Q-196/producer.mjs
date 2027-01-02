/** LM09 research-only static snapshot producer. No changes to IX/clock/Pages. */
import fs from 'node:fs';import path from 'node:path';import {createHash,randomBytes} from 'node:crypto';import {gzipSync,gunzipSync} from 'node:zlib';import {performance} from 'node:perf_hooks';import {fileURLToPath,pathToFileURL} from 'node:url';
import {identity as engineIdentity,previous as oldCheckpoints} from '../../../scripts/produce-checkpoints.mjs';
export const DAY=86400000,SCHEMA='living-mars-snapshots-v1',CHUNK='living-mars-snapshot-chunk-v1',MAX_CHUNK=768*1024,MAX_RAW=768*1024,MAX_INDEX=768*1024,MAX_CP=64*1024,MAX_RECORDS=32;
const sha=b=>createHash('sha256').update(b).digest('hex'),buf=x=>Buffer.from(JSON.stringify(x)+'\n'),same=(a,b)=>JSON.stringify(a)===JSON.stringify(b),must=(x,m)=>{if(!x)throw Error(m)},iso=x=>new Date(x).toISOString(),int=x=>Number.isSafeInteger(x),hex=x=>typeof x==='string'&&/^[0-9a-f]{64}$/.test(x);
function writeAtomic(target,b){const tmp=target+'.tmp-'+randomBytes(8).toString('hex');try{fs.writeFileSync(tmp,b,{flag:'wx'});fs.renameSync(tmp,target)}finally{if(fs.existsSync(tmp))fs.unlinkSync(tmp)}}
function read(f,max){const n=fs.statSync(f).size;must(n<=max&&n>=1,'artifact size');const b=fs.readFileSync(f);must(b.length===n,'artifact changed');return b}
function finiteTree(x){if(typeof x==='number')return Number.isFinite(x);if(x&&typeof x==='object')return Object.values(x).every(finiteTree);return true}
export async function binding(root,browserExecutable){
 const x=await engineIdentity(root);must(x.spec.historyRevision==='coupled-water-genesis-v1'&&x.spec.chapters[0].engine==='climate-v9','IX-only producer');if(browserExecutable){const {lockedRuntime}=await import('./chromium.mjs');x.runtime=await lockedRuntime(root,x,browserExecutable)}must(x.spec.historyRevision==='coupled-water-genesis-v1'&&x.spec.chapters[0].engine==='climate-v9','IX-only producer');
 const identity={worldId:x.spec.worldId,historyRevision:x.spec.historyRevision,epoch:x.spec.epoch,clockId:x.clock.id,worldSha256:x.binding.worldSha256,clockSha256:x.binding.clockSha256,engineSha256:x.binding.engineSha256,mathSha256:x.binding.mathSha256};
 return {...x,identity,identitySha256:sha(Buffer.from(JSON.stringify(identity))),producerRuntime:x.runtime?'Chromium '+x.runtime.version:'Node '+process.version,clockPolicy:JSON.parse(fs.readFileSync(path.join(root,'data/observation-clock.json')))}
}
function bounds(records){const a=records[0],b=records.at(-1);must(a&&b,'empty records');return{startModelMs:a.modelMs,endModelMs:b.modelMs,startUtcMs:a.utcMs,endUtcMs:b.utcMs}}
function bounds2(a,b){return{startModelMs:a.modelMs,endModelMs:b.modelMs,startUtcMs:a.utcMs,endUtcMs:b.utcMs}}
function modelDay(x,ms){return Math.floor((ms-x.epoch)/DAY)}
function recordPoint(x,modelMs){must(int(modelMs)&&modelMs>=x.epoch&&modelMs<=x.epoch+36525*DAY,'model coordinate');const utcMs=x.clock.firstUtc(modelMs);must(int(utcMs)&&x.clock.modelAtUtc(utcMs)>=modelMs&&(modelMs===x.epoch||x.clock.modelAtUtc(utcMs-1)<modelMs),'clock inverse');return{modelMs,utcMs}}
function exactDays(x,start,end){const out=[];for(let d=Math.ceil((start-x.epoch)/DAY);d<=Math.floor((end-x.epoch)/DAY);d++)out.push(x.epoch+d*DAY);return out}
function unique(a){return [...new Set(a)].sort((a,b)=>a-b)}
export function schedule(asOf,reserve=6*3600000){const date=new Date(asOf);let next=Date.UTC(date.getUTCFullYear(),date.getUTCMonth(),date.getUTCDate(),4,37);if(next<=asOf)next+=DAY;return{nextRunUtc:iso(next),reserveUtcMs:reserve,plannedEndUtc:iso(next+reserve)}}
function times(x,startUtc,endUtc,cadence){
 const start=x.clock.modelAtUtc(startUtc),end=x.clock.modelAtUtc(endUtc);must(int(start)&&int(end)&&start>=x.epoch&&end>=start,'range');
 const archive=unique([...exactDays(x,x.epoch,end),end]).map(t=>recordPoint(x,t));
 const regular=[];for(let t=Math.ceil(startUtc/cadence)*cadence;t<=endUtc;t+=cadence)regular.push(x.clock.modelAtUtc(t));
 const changes=x.clockPolicy.changes.map(c=>x.clock.modelAtUtc(Date.parse(c.utc))).filter(t=>t>=start&&t<=end);
 const recent=unique([start,...regular,...exactDays(x,start,end),...changes,end]).map(t=>recordPoint(x,t));
 // Exact day boundaries are extra records; regular UTC cadence anchored to UTC.
 return{archive,recent}
}
function checkPoint(x,r){must(r&&int(r.modelMs)&&int(r.utcMs)&&same(recordPoint(x,r.modelMs),{modelMs:r.modelMs,utcMs:r.utcMs}),'record clock'),must(r.s&&r.s.age===(r.modelMs-x.epoch)/DAY&&r.s.day===modelDay(x,r.modelMs)&&finiteTree(r.s)&&Array.isArray(r.s.notes)&&Array.isArray(r.s.sites)&&r.s.daily&&r.s.hydrology&&r.s.atmosphere&&r.s.geochemistry,'full sample')}
function checkChunk(x,c,d,tier){
 must(c?.schema===CHUNK&&c.identitySha256===x.identitySha256&&c.tier===tier&&Array.isArray(c.records)&&c.records.length===d.count&&c.records.length<=MAX_RECORDS&&c.records.length>0,'chunk shape');
 let prev=null;for(const r of c.records){checkPoint(x,r);if(prev)must(r.modelMs>prev.modelMs&&r.utcMs>prev.utcMs,'chunk order');prev=r}
 must(same(bounds(c.records),{startModelMs:d.startModelMs,endModelMs:d.endModelMs,startUtcMs:d.startUtcMs,endUtcMs:d.endUtcMs}),'chunk bounds')
}
function getChunk(cache,x,d,tier){
 must(hex(d.sha256)&&hex(d.rawSha256)&&d.href===`chunks/${d.sha256}.json.gz`&&int(d.bytes)&&d.bytes>=1&&d.bytes<=MAX_CHUNK&&int(d.rawBytes)&&d.rawBytes>=1&&d.rawBytes<=MAX_RAW,'descriptor');
 const b=read(path.join(cache,d.href),MAX_CHUNK);must(b.length===d.bytes&&sha(b)===d.sha256,'compressed digest');
 const raw=gunzipSync(b,{maxOutputLength:MAX_RAW});must(raw.length===d.rawBytes&&sha(raw)===d.rawSha256,'raw digest');const c=JSON.parse(raw);checkChunk(x,c,d,tier);return c.records
}
function getCheckpoint(cache,x,d){
 must(hex(d.sha256)&&d.href===`checkpoints/${d.day}-${d.sha256}.json`&&int(d.day)&&d.day>=0&&d.day<=36525&&int(d.bytes)&&d.bytes>0&&d.bytes<=MAX_CP,'checkpoint descriptor');
 const b=read(path.join(cache,d.href),MAX_CP);must(b.length===d.bytes&&sha(b)===d.sha256,'checkpoint digest');const cp=JSON.parse(b);must(cp.day===d.day,'checkpoint day');if(!x.runtime)x.createWorld(x.spec,{checkpoint:cp});return cp
}
export function loadPrevious(cache,x){return validateManifest(cache,x,JSON.parse(read(path.join(cache,'manifest.json'),MAX_INDEX)))}
export function validateManifest(cache,x,m){
 must(m.schema===SCHEMA&&same(m.identity,x.identity)&&m.identitySha256===x.identitySha256&&same(m.clockPolicy,x.clockPolicy)&&same(m.engineFiles,x.binding.engineFiles)&&m.producerRuntime===x.producerRuntime,'manifest identity');
 const generated=Date.parse(m.generatedUtc);must(int(generated)&&iso(generated)===m.generatedUtc&&generated>=x.epoch,'manifest chronology');
 must(Array.isArray(m.tiers)&&same(m.tiers.map(t=>t.id),['archive','recent']),'manifest tiers');const byModel=new Map(),byTier=new Map(),chunkMap=new Map();
 for(const tier of m.tiers){let previous=null;const records=[];
  must(Array.isArray(tier.chunks)&&tier.chunks.length>0,'no chunks');
  for(const d of tier.chunks){const rr=getChunk(cache,x,d,tier.id);if(previous)must(same(previous,rr[0]),'chunk endpoint mismatch');
   for(const r of rr){const old=byModel.get(r.modelMs);if(old)must(same(old,r),'cross-tier overlap mismatch');else byModel.set(r.modelMs,r)}
   records.push(...(previous?rr.slice(1):rr));previous=rr.at(-1);chunkMap.set(tier.id+':'+rr.map(r=>r.modelMs).join(','),d)
  }
  must(tier.count===records.length&&same(bounds(records),tier.coverage),'tier coverage/count');byTier.set(tier.id,records)
 }
 const archive=byTier.get('archive'),recent=byTier.get('recent');must(archive[0].modelMs===x.epoch&&archive.at(-1).modelMs===recent.at(-1).modelMs&&same(bounds2(archive[0],recent.at(-1)),m.coverage),'manifest coverage');
 must(m.coverage.endUtcMs>=generated||m.coverage.endModelMs===x.epoch+36525*DAY,'coverage not future enough');
 const t=times(x,Date.parse(m.schedule.actualRangeStartUtc),Date.parse(m.schedule.actualRangeEndUtc),m.tiers[1].cadenceUtcMs);for(const tier of ['archive','recent'])must(same(t[tier],byTier.get(tier).map(r=>({modelMs:r.modelMs,utcMs:r.utcMs}))),'coverage grid completeness');const cps=m.checkpoints.map(d=>getCheckpoint(cache,x,d));must(cps.length>0&&cps.at(-1).day===modelDay(x,m.coverage.endModelMs),'checkpoint tip');
 return{m,generated,byModel,byTier,chunkMap,cps}
}
function saveCheckpoint(cache,x,cp){const b=buf(cp);must(b.length<=MAX_CP,'checkpoint bytes');const h=sha(b),d={day:cp.day,href:`checkpoints/${cp.day}-${h}.json`,sha256:h,bytes:b.length};const f=path.join(cache,d.href);if(!fs.existsSync(f)||!fs.readFileSync(f).equals(b))writeAtomic(f,b);getCheckpoint(cache,x,d);return d}
function saveChunk(cache,x,tier,records){const c={schema:CHUNK,identitySha256:x.identitySha256,tier,records},raw=buf(c);must(raw.length<=MAX_RAW,'raw chunk budget');const b=gzipSync(raw,{level:9,mtime:0});must(b.length<=MAX_CHUNK,'compressed chunk budget');const h=sha(b),d={href:`chunks/${h}.json.gz`,sha256:h,bytes:b.length,rawBytes:raw.length,rawSha256:sha(raw),count:records.length,...bounds(records)};const f=path.join(cache,d.href);if(!fs.existsSync(f)||!fs.readFileSync(f).equals(b))writeAtomic(f,b);getChunk(cache,x,d,tier);return d}
function chunkGroups(points,tier,cadence,x){const out=[];let group=[],bucket=null,rawLength=512;const key=r=>tier==='archive'?Math.floor(modelDay(x,r.modelMs)/24):Math.floor(r.utcMs/(24*cadence));
 for(const p of points){const b=key(p),bytes=Buffer.byteLength(JSON.stringify(p))+1;if(group.length&&(b!==bucket||group.length>=MAX_RECORDS||rawLength+bytes>MAX_RAW)){out.push(group);group=[group.at(-1)];rawLength=512+Buffer.byteLength(JSON.stringify(group[0]))+1}group.push(p);rawLength+=bytes;bucket=b}
 if(group.length>1||out.length===0)out.push(group);return out
}
export async function build(options){const x=await binding(options.root,options.browserExecutable??process.env.MARS_CHECKPOINT_CHROMIUM);try{return await buildBound(options,x)}finally{await x.runtime?.close()}}
async function buildBound({root,cache,asOf,historyUtcMs=DAY,reserveUtcMs=6*3600000,cadenceUtcMs=5*60000,endUtcOverride,beforeCommit=()=>{},repair=false,requirePrevious=false,minimumSeedDay=0,publishedCheckpointDir=path.join(root,'data/checkpoints')},x){
 const start=performance.now(),cpu=process.cpuUsage(),utc=Date.parse(asOf);must(int(utc)&&iso(utc)===asOf&&utc>=x.epoch,'asOf');must([60000,120000,300000].includes(cadenceUtcMs)&&int(historyUtcMs)&&historyUtcMs>=0&&historyUtcMs<=7*DAY&&int(reserveUtcMs)&&reserveUtcMs>=0&&reserveUtcMs<=DAY,'bounded policy');
 const sched=schedule(utc,reserveUtcMs),endUtc=endUtcOverride??Date.parse(sched.plannedEndUtc),startUtc=Math.max(x.epoch,utc-historyUtcMs);must(int(endUtc)&&endUtc>=utc&&endUtc-utc<=2*DAY,'future reserve limit');
 cache=path.resolve(cache);root=path.resolve(root);must(cache!==root&&!cache.startsWith(path.join(root,'data')+path.sep)&&!cache.startsWith(path.join(root,'src')+path.sep)&&cache!==path.join(root,'data')&&cache!==path.join(root,'src'),'separate cache');fs.mkdirSync(cache,{recursive:true});const lock=path.join(cache,'.lock');fs.mkdirSync(lock);
 try{
  fs.mkdirSync(path.join(cache,'chunks'),{recursive:true});fs.mkdirSync(path.join(cache,'checkpoints'),{recursive:true});
  let prior=null,priorError=null;if(fs.existsSync(path.join(cache,'manifest.json')))try{prior=loadPrevious(cache,x);if(x.runtime)await x.runtime.validate(prior.cps)}catch(e){priorError=String(e.message||e);prior=null;must(repair,'prior invalid, explicit repair required: '+priorError)}
  if(requirePrevious)must(prior&&!repair,'required authenticated presentation missing');
  if(prior)must(utc>=prior.generated,'stale generation');
  const T=times(x,startUtc,endUtc,cadenceUtcMs);if(prior)must(T.archive.at(-1).modelMs>=prior.m.coverage.endModelMs,'coverage regression');
  const all=unique([...T.archive,...T.recent].map(p=>p.modelMs)),records=new Map(),missing=[];
  for(const modelMs of all){const p=prior?.byModel.get(modelMs);if(p)records.set(modelMs,p);else missing.push(modelMs)}
  // Existing published checkpoint is accepted only with same exact source/runtime fingerprint.
  // Node's arithmetic differs from published Chrome, explicitly refuse and construct Node seed.
  let publishedSeedStatus='not attempted',sourceCPs=[];
  try{sourceCPs=[...oldCheckpoints(publishedCheckpointDir,x).byDay.values()].map(v=>v.cp);if(x.runtime)await x.runtime.validate(sourceCPs);publishedSeedStatus='compatible'}catch(e){publishedSeedStatus='rejected: '+String(e.message||e)}
  const baseDay=missing.length?modelDay(x,missing[0]):modelDay(x,all.at(-1));
  const seeds=[...sourceCPs,...(prior?.cps??[]),...(requirePrevious?[]:[x.runtime?await x.runtime.genesis():x.createWorld(x.spec).checkpoint(0)])].sort((a,b)=>a.day-b.day),seed=seeds.filter(c=>c.day<=baseDay).at(-1);must(seed&&seed.day>=minimumSeedDay,'exact compatible seed required; no historical replay');
  let world;if(x.runtime){await x.runtime.reset(seed);world=x.runtime}else world=x.createWorld(x.spec,{checkpoint:seed});
  // Check independent overlap at common endpoint if available before emitting new state.
  let overlapTest=null;if(prior){const p=all.filter(t=>records.has(t)&&modelDay(x,t)>=seed.day).at(-1);if(p!==undefined){const old=records.get(p);must(same(old.s,x.runtime?(await world.sampleBatch([p]))[0]:world.sample(p)),'warm overlap direct mismatch');overlapTest=p}}
  for(let at=0;at<missing.length;at+=16){const batch=missing.slice(at,at+16),samples=x.runtime?await world.sampleBatch(batch):batch.map(t=>world.sample(t));for(let j=0;j<batch.length;j++){const modelMs=batch[j],p={...recordPoint(x,modelMs),s:samples[j]};checkPoint(x,p);records.set(modelMs,p)}}
  const tipDay=modelDay(x,all.at(-1)),cp=await world.checkpoint(tipDay);if(x.runtime)await x.runtime.validate([cp]);const checkpoints=[saveCheckpoint(cache,x,cp)];
  const tiers=[];let chunksReused=0,chunkRecords=0,compressed=0,rawBytes=0,maxChunk=0;
  for(const tier of ['archive','recent']){
   const points=T[tier].map(p=>records.get(p.modelMs));const chunks=[];
   for(const group of chunkGroups(points,tier,cadenceUtcMs,x)){
    const key=tier+':'+group.map(r=>r.modelMs).join(',');const old=prior?.chunkMap.get(key);let d;
    if(old){must(same(getChunk(cache,x,old,tier),group),'cached chunk changed');d=old;chunksReused++}else d=saveChunk(cache,x,tier,group);
    chunks.push(d);chunkRecords+=d.count;compressed+=d.bytes;rawBytes+=d.rawBytes;maxChunk=Math.max(maxChunk,d.bytes)
   }
   tiers.push({id:tier,cadenceUtcMs:tier==='archive'?null:cadenceUtcMs,modelStrideDays:tier==='archive'?1:null,coverage:bounds(points),count:points.length,chunks})
  }
  const m={schema:SCHEMA,identity:x.identity,identitySha256:x.identitySha256,clockPolicy:x.clockPolicy,engineFiles:x.binding.engineFiles,producerRuntime:x.producerRuntime,generatedUtc:asOf,coverage:bounds2(records.get(all[0]),records.get(all.at(-1))),schedule:{...sched,actualRangeStartUtc:iso(startUtc),actualRangeEndUtc:iso(endUtc),fixtureOverride:endUtcOverride!==undefined},tiers,checkpoints};
  const b=buf(m);must(b.length<=MAX_INDEX,'manifest budget');
  // Validate all staged refs by manifest-in-memory before writing. LoadPrevious
  // afterward validates complete publication; beforeCommit seam models failure.
  for(const t of tiers)for(const d of t.chunks)getChunk(cache,x,d,t.id);
  for(const d of checkpoints)getCheckpoint(cache,x,d);
  const verified=validateManifest(cache,x,m);if(x.runtime)await x.runtime.validate(verified.cps);beforeCommit(m);
  writeAtomic(path.join(cache,'manifest.json'),b);
  loadPrevious(cache,x);
  return {manifest:m,stats:{elapsedMs:performance.now()-start,cpuMs:(process.cpuUsage(cpu).user+process.cpuUsage(cpu).system)/1000,rss:process.memoryUsage().rss,frames:all.length,sampled:missing.length,reused:all.length-missing.length,chunksReused,chunks:tiers.reduce((s,t)=>s+t.chunks.length,0),chunkRecords,compressedBytes:compressed,rawBytes,maxChunk,manifestBytes:b.length,checkpointBytes:checkpoints.reduce((s,c)=>s+c.bytes,0),seedDay:seed.day,tipDay,publishedSeedStatus,overlapModelMs:overlapTest,priorError,computedThrough:await world.computedThrough()}}
 }finally{fs.rmdirSync(lock)}
}
/** A fresh static snapshot directory from only manifest-active files.
 * No GitHub actions, site source or remote publication performed. */
export async function stage({root,cache,out,browserExecutable=process.env.MARS_CHECKPOINT_CHROMIUM}){
 const x=await binding(root,browserExecutable);cache=path.resolve(cache);out=path.resolve(out);root=path.resolve(root);
 const safe=out!==root&&!out.startsWith(path.join(root,'data')+path.sep)&&!out.startsWith(path.join(root,'src')+path.sep)&&out!==path.join(root,'data')&&out!==path.join(root,'src')&&!fs.existsSync(out);
 try{
  must(safe,'fresh separate stage directory required');const prior=loadPrevious(cache,x);if(x.runtime)await x.runtime.validate(prior.cps);
  const tmp=out+'.tmp-'+randomBytes(8).toString('hex');fs.mkdirSync(path.dirname(out),{recursive:true});fs.mkdirSync(tmp);
  try{
   fs.mkdirSync(path.join(tmp,'chunks'));fs.mkdirSync(path.join(tmp,'checkpoints'));
   const files=new Set([...prior.m.tiers.flatMap(t=>t.chunks.map(d=>d.href)),...prior.m.checkpoints.map(d=>d.href)]);
   let bytes=0;for(const href of files){const b=fs.readFileSync(path.join(cache,href));fs.writeFileSync(path.join(tmp,href),b,{flag:'wx'});bytes+=b.length}
   const mb=read(path.join(cache,'manifest.json'),MAX_INDEX);must(same(JSON.parse(mb),prior.m),'manifest changed during stage');fs.writeFileSync(path.join(tmp,'manifest.json'),mb,{flag:'wx'});
   const v=loadPrevious(tmp,x);if(x.runtime)await x.runtime.validate(v.cps);must(same(v.m,prior.m),'stage manifest mismatch');fs.renameSync(tmp,out);
   return{files:files.size+1,bytes:bytes+mb.length,manifestSHA:sha(mb),coverage:prior.m.coverage};
  }finally{if(fs.existsSync(tmp))fs.rmSync(tmp,{recursive:true,force:true})}
 }finally{await x.runtime?.close()}
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url){
 const [cache,asOf,cad,history,end]=process.argv.slice(2);if(cache==='stage'){const root=fileURLToPath(new URL('../../../',import.meta.url));console.log(JSON.stringify(await stage({root,cache:asOf,out:cad}),null,2));process.exit(0)}must(cache&&asOf,'usage: producer CACHE ISO_UTC [cadenceMin] [historyHours] [endOverrideISO]');
 const root=fileURLToPath(new URL('../../../',import.meta.url)),r=await build({root,cache,asOf,cadenceUtcMs:cad?Number(cad)*60000:undefined,historyUtcMs:history?Number(history)*3600000:undefined,endUtcOverride:end?Date.parse(end):undefined});console.log(JSON.stringify(r.stats,null,2))
}
