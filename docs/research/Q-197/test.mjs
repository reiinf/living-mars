import assert from 'node:assert/strict';import fs from 'node:fs/promises';import {gunzipSync,gzipSync} from 'node:zlib';import {createPlayback,validateManifest,decodeChunk,sha256,DEFAULT_LIMITS} from './playback.mjs';
const edition=process.env.Q197_FIXTURE==='chrome-fixture'?'chrome-fixture':'fixture';
const fixture=new URL('../Q-196/'+edition+'/',import.meta.url),base=new URL('https://static.invalid/living-mars/Q-196/'+edition+'/manifest.json'),manifestBytes=new Uint8Array(await fs.readFile(new URL('manifest.json',fixture))),actual=JSON.parse(new TextDecoder().decode(manifestBytes)),all=[];let checks=0;
function ck(v,msg){assert.ok(v,msg);checks++}function eq(a,b,msg){assert.deepEqual(a,b,msg);checks++}
const bytesByHref=new Map();
for(const t of actual.tiers)for(const d of t.chunks){const b=new Uint8Array(await fs.readFile(new URL(d.href,fixture)));bytesByHref.set(d.href,b);const x=JSON.parse(gunzipSync(b));for(const r of x.records)all.push({...r,tier:t.id})}
const unique=new Map();for(const r of all){const p=unique.get(r.utcMs);if(p){eq(p.modelMs,r.modelMs,'actual duplicate time');eq(p.s,r.s,'actual duplicate state');if(r.tier==='recent')unique.set(r.utcMs,r)}else unique.set(r.utcMs,r)}
const frames=[...unique.values()].sort((a,b)=>a.utcMs-b.utcMs);
const nearest=utc=>[...frames].sort((a,b)=>Math.abs(a.utcMs-utc)-Math.abs(b.utcMs-utc)||a.utcMs-b.utcMs)[0];
const response=b=>new Response(b,{status:200,headers:{'Content-Length':String(b.byteLength)}}),enc=new TextEncoder(),jsonBytes=x=>enc.encode(JSON.stringify(x));
let currentManifest=actual,currentBytes=manifestBytes,files=new Map(bytesByHref),blocked=false,requests=[],delayHooks=new Map();
const fetcher=async url=>{
 const href=new URL(url).pathname.split('/'+edition+'/')[1];requests.push(href);
 if(blocked)throw Error('offline test');
 const hook=delayHooks.get(href);if(hook)await hook;
 if(href==='manifest.json')return response(currentBytes);
 return files.has(href)?response(files.get(href)):new Response('',{status:404})
};
const clock=Date.parse('2026-12-31T07:00:00Z'),make=opts=>createPlayback({manifestUrl:base.href,fetcher,now:()=>clock,...opts});
await validateManifest(actual,base);ck(true,'actual manifest');
for(const t of actual.tiers)for(const d of t.chunks){const b=bytesByHref.get(d.href);const r=await decodeChunk(b,d,t,actual);eq(r,JSON.parse(gunzipSync(b)).records,'actual full frame decode')}
const p=make(),start=actual.coverage.startUtcMs,end=actual.coverage.endUtcMs;
function check(s,target){const r=nearest(Math.max(start,Math.min(end,target)));eq(s.frame.modelMs,r.modelMs,'exact chosen model');eq(s.frame.utcMs,r.utcMs,'exact chosen UTC');eq(s.frame.s,r.s,'actual full state');eq(s.frameTier,r.tier,'preferred exact recent');eq(s.frameIdentity,actual.identitySha256,'identity');ck(s.stats.cacheChunks<=DEFAULT_LIMITS.cacheChunks&&s.stats.cacheRawBytes<=DEFAULT_LIMITS.cacheRawBytes&&s.stats.cacheCompressedBytes<=DEFAULT_LIMITS.cacheCompressedBytes,'cache limits')}
let s=await p.refresh();eq(s.status,'ready');check(s,clock);ck(requests.length<=5,'lazy initial requests');ck(!requests.some(x=>x.startsWith('checkpoints/')),'never checkpoint');
const before=requests.length;for(const t of [clock,clock+1000,clock+149999,clock+150000,clock+150001,clock+299000])check(await p.seek(t),t);ck(requests.length===before,'nearby seeks from bounded cache');
for(const r of frames){s=await p.seek(r.utcMs);check(s,r.utcMs)}
for(let i=0;i<frames.length-1;i+=7){const u=Math.floor((frames[i].utcMs+frames[i+1].utcMs)/2);check(await p.seek(u),u)}
s=await p.seek(end+1000);eq(s.status,'after-coverage');eq(s.requestedUtcMs,end+1000);check(s,end+1000);
s=await p.seek(start-1000);eq(s.status,'before-coverage');check(s,start-1000);
s=await p.seek(start);check(s,start);for(let i=1;i<frames.length;i++){s=await p.step(1);eq(s.frame.utcMs,frames[i].utcMs,'exact archive/play next');eq(s.frame.s,frames[i].s)}
for(let i=frames.length-2;i>=0;i--){s=await p.step(-1);eq(s.frame.utcMs,frames[i].utcMs,'exact archive/play prev')}
const completeStats=p.snapshot().stats;
// Controlled offline and corrupt read retain the last *exact* frame, not fallback computation.
const q=make({limits:{cacheChunks:1,cacheRawBytes:600000,cacheCompressedBytes:80000}});s=await q.refresh(clock);const saved=s.frame;blocked=true;s=await q.seek(start);eq(s.status,'retained');eq(s.frame,saved);blocked=false;
const archive0=actual.tiers[0].chunks[0];const good=files.get(archive0.href);const broken=good.slice();broken[broken.length-1]^=1;files.set(archive0.href,broken);s=await q.seek(start);eq(s.status,'retained');eq(s.frame,saved);ck(s.error.includes('Повреждён'),'corrupt compressed rejected');files.set(archive0.href,good);
s=await q.seek(start);check(s,start);ck(s.stats.cacheChunks<=1&&s.stats.cacheRawBytes<=600000,'small LRU bound');
const stable=s.frame,oldManifest=s.manifest;
let bad=structuredClone(actual);bad.identity.mathSha256='0'.repeat(64);currentBytes=jsonBytes(bad);s=await q.refresh(clock);eq(s.status,'retained');eq(s.frame,stable);eq(s.manifest,oldManifest);
bad=structuredClone(actual);bad.generatedUtc='2026-12-30T07:00:00.000Z';currentBytes=jsonBytes(bad);s=await q.refresh(clock);eq(s.status,'retained');eq(s.manifest,oldManifest);
bad=structuredClone(actual);bad.clockPolicy.initialRate=29;currentBytes=jsonBytes(bad);s=await q.refresh(clock);eq(s.status,'retained');eq(s.frame,stable);
// Candidate different identity but old chunks: manifest hash valid, selected chunk must reject atomically.
bad=structuredClone(actual);bad.identity.mathSha256='1'.repeat(64);bad.identitySha256=await sha256(jsonBytes(bad.identity));currentBytes=jsonBytes(bad);s=await q.refresh(clock);eq(s.status,'retained');eq(s.manifest,oldManifest);eq(s.frame,stable);ck(s.error.includes('Несовместимая'),'candidate mismatched chunk');
// Hostile/corrupt raw and malformed record, even if supplied compressed digest is correct.
let d0=structuredClone(archive0),tier=actual.tiers[0],x0=JSON.parse(gunzipSync(good));x0.records[0].s.pressure=-1;
let raw=jsonBytes(x0),zipped=new Uint8Array(gzipSync(raw));d0.bytes=zipped.length;d0.rawBytes=raw.length;d0.sha256=await sha256(zipped);d0.rawSha256=await sha256(raw);
await assert.rejects(decodeChunk(zipped,d0,tier,actual),/показатели/);checks++;
d0=structuredClone(archive0);d0.rawSha256='2'.repeat(64);await assert.rejects(decodeChunk(good,d0,tier,actual),/распакованный/);checks++;
d0=structuredClone(archive0);d0.rawBytes=100;await assert.rejects(decodeChunk(good,d0,tier,actual),/лимит/);checks++;
bad=structuredClone(actual);bad.tiers[0].chunks[0].href='../world.js';await assert.rejects(validateManifest(bad,base),/адрес/);checks++;
bad=structuredClone(actual);bad.tiers[0].chunks[0].bytes=900001;await assert.rejects(validateManifest(bad,base),/Размер/);checks++;
bad=structuredClone(actual);bad.tiers[0].chunks[1].startUtcMs+=1;await assert.rejects(validateManifest(bad,base));checks++;
currentBytes=manifestBytes;
// Race: slow old request ignores abort, new cached/available cursor must win.
const race=make({limits:{cacheChunks:1}});await race.refresh(end);let release;const gate=new Promise(r=>release=r);delayHooks.set(archive0.href,gate);
const pending=race.seek(start);await new Promise(r=>setTimeout(r,5));const chosen=await race.seek(end);release();eq((await pending).status,'stale');eq(race.snapshot().frame,chosen.frame);eq(chosen.frame.utcMs,end);delayHooks.clear();
// Race: old manifest candidate refresh interrupted by a seek on last committed revision.
let releaseManifest;delayHooks.set('manifest.json',new Promise(r=>releaseManifest=r));const pendingRefresh=race.refresh(start);await new Promise(r=>setTimeout(r,5));const picked=await race.seek(end);releaseManifest();eq((await pendingRefresh).status,'stale');eq(race.snapshot().frame,picked.frame);delayHooks.clear();
// Real Q196 Node vs pinned production Chrome identity: verified actual switch through same manifest endpoint.
const alternateEdition=edition==='fixture'?'chrome-fixture':'fixture',alternateBase=new URL('../Q-196/'+alternateEdition+'/',import.meta.url),altBytes=new Uint8Array(await fs.readFile(new URL('manifest.json',alternateBase))),alt=JSON.parse(new TextDecoder().decode(altBytes)),altMap=new Map(),altRows=[];
for(const t of alt.tiers)for(const d of t.chunks){const b=new Uint8Array(await fs.readFile(new URL(d.href,alternateBase)));altMap.set(d.href,b);altRows.push(...JSON.parse(gunzipSync(b)).records)}
const cross=make();s=await cross.refresh(clock);eq(s.frameIdentity,actual.identitySha256);const originalFrame=s.frame;currentBytes=altBytes;s=await cross.refresh(clock);eq(s.status,'retained');eq(s.frame,originalFrame);eq(s.manifest.identitySha256,actual.identitySha256);files=altMap;s=await cross.refresh(clock);eq(s.status,'ready');eq(s.frameIdentity,alt.identitySha256);const alternateRecord=altRows.find(r=>r.modelMs===s.frame.modelMs);eq(s.frame.s,alternateRecord.s,'actual alternate full snapshot');ck(alt.identitySha256!==actual.identitySha256,'actual math identities separate');currentBytes=manifestBytes;files=new Map(bytesByHref);
// Positive atomic revision test using actual IX records, re-envelope with synthetic identity only for QA.
const revision=structuredClone(actual);revision.identity.mathSha256='3'.repeat(64);revision.identitySha256=await sha256(jsonBytes(revision.identity));revision.generatedUtc='2026-12-31T07:00:01.000Z';
const revised=new Map();for(const t of revision.tiers)for(const d of t.chunks){
 const x=JSON.parse(gunzipSync(bytesByHref.get(d.href)));x.identitySha256=revision.identitySha256;const raw=jsonBytes(x),b=new Uint8Array(gzipSync(raw));d.sha256=await sha256(b);d.rawSha256=await sha256(raw);d.bytes=b.length;d.rawBytes=raw.length;d.href='chunks/'+d.sha256+'.json.gz';revised.set(d.href,b)
}
currentBytes=jsonBytes(revision);files=revised;s=await q.refresh(clock);eq(s.status,'ready');eq(s.frameIdentity,revision.identitySha256);eq(s.frame.s,nearest(clock).s);eq(s.manifest.identitySha256,revision.identitySha256);ck(s.stats.cacheChunks<=1,'atomic new revision cache');
console.log(JSON.stringify({checks,edition,actualFrames:frames.length,tierRecords:all.length,fullCoverage:actual.coverage,initialLazyRequests:before,walkStats:completeStats,status:'PASS'},null,2));
