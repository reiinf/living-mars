/** Q286: split Q281's boot index into fixed metadata + on-demand daily shards.
 * Keep every existing verified content-addressed DAG group byte-identical.
 * Coordinates come from loaded packets; no global per-frame index at boot. */
import fs from 'node:fs'; import path from 'node:path'; import {createHash} from 'node:crypto'; import {gzipSync,gunzipSync} from 'node:zlib';
import {decodeFragment} from '../Q-281/graph-codec.mjs';
const [stage,proof,out]=process.argv.slice(2).map(p=>path.resolve(p)),sha=b=>createHash('sha256').update(b).digest('hex'),need=(x,m)=>{if(!x)throw Error(m)},DAY=86400000,SHARD_DAYS=128;
fs.mkdirSync(out,{recursive:true});
const old=JSON.parse(gunzipSync(fs.readFileSync(proof))).transports.progressive;
function readPin(p){need(/^[a-z]+-[a-f0-9]{64}\.bin$/.test(p.file)&&p.bytes<=800000&&p.rawBytes<=16_000_000,'source pin');const b=fs.readFileSync(path.join(stage,p.file));need(b.length===p.bytes&&sha(b)===p.sha256,'source SHA '+p.file);const r=gunzipSync(b,{maxOutputLength:16_000_000});need(r.length===p.rawBytes,'source raw length');return{b,r}}
function write(obj,prefix){const r=Buffer.from(JSON.stringify(obj)),b=gzipSync(r,{level:9,mtime:0}),h=sha(b),file=prefix+'-'+h+'.bin';need(b.length<=800000&&r.length<=16_000_000,'packet budget');fs.writeFileSync(out+'/'+file,b);return {file,bytes:b.length,rawBytes:r.length,sha256:h}}
const idx=JSON.parse(readPin(old.index).r);need(idx.schema===old.schema&&idx.meta.identitySha256===old.identity&&idx.meta.sourceCommit===old.sourceCommit,'index identity');
const epoch=idx.meta.coverage.startModelMs,daily=idx.meta.surfaceSeries.daily,buckets=new Map();
for(let i=0;i<daily.length;i++)for(const r of daily[i]){need((r.ms-epoch)%DAY===0,'daily coordinate');const id=Math.floor((r.ms-epoch)/(SHARD_DAYS*DAY));if(!buckets.has(id))buckets.set(id,[[],[],[]]);buckets.get(id)[i].push(r)}
const shards=[];for(const [id,rows] of [...buckets.entries()].sort((a,b)=>a[0]-b[0])){for(const r of rows)need(r.every((x,j)=>!j||x.ms>r[j-1].ms),'daily order');const p=write({schema:'living-mars-daily-shard-v1',id,rows},'daily'),first=epoch+id*SHARD_DAYS*DAY,last=first+(SHARD_DAYS-1)*DAY;shards.push({id,...p,first,last,count:rows.map(r=>r.length)})}
const {daily:_all,...series}=idx.meta.surfaceSeries,meta={...idx.meta,surfaceSeries:series};const boot=write({schema:'living-mars-progressive-boot-v2',meta,shapes:idx.shapes,genesis:idx.genesis},'boot');
function value(nodes,id,m){if(m.has(id))return m.get(id);const n=nodes[id],v=n[0]===-1?[]:{};m.set(id,v);const val=x=>Array.isArray(x)?value(nodes,x[0],m):x;if(n[0]===-1)for(const x of n.slice(1))v.push(val(x));else for(let k=1;k<n.length;k++)v[idx.shapes[n[0]][k-1]]=val(n[k]);return v}
function row(nodes,f,days){const m=new Map(),w=value(nodes,f[4],m),windows={};for(const span of [7,30])windows[span]=w[span].map((x,i)=>({start:x.start,end:x.end,rows:x.start===x.end?[x.last]:[x.first,...days[i].filter(p=>p.ms>x.start&&p.ms<x.end),x.last],limit:x.limit}));return {modelMs:f[0],utcMs:f[1],s:value(nodes,f[2],m),interval:value(nodes,f[3],m),windows}}
let checked=0,digest=createHash('sha256'),groups=[],sharedDailyBytes=0,maxInitial=0;
for(const p of old.groups){const {b,r}=readPin(p),g=decodeFragment(r,idx.shapes,p);need(g.slot===p.index&&g.frames.length===p.frameCount&&g.nodes.length===p.nodeCount&&g.schema==='living-mars-independent-chunk-v1','source group binding');
 const ff=g.frames,firstModel=ff[0][0],lastModel=ff.at(-1)[0];let min=Infinity,max=-Infinity;
 for(const f of ff){const w=value(g.nodes,f[4],new Map);for(const span of [7,30])for(const x of w[span]){min=Math.min(min,x.start);max=Math.max(max,x.end)}}
 const needShards=shards.filter(s=>s.first<=max&&s.last>=min),dailyIds=needShards.map(s=>s.id),days=[[],[],[]];for(const s of needShards){const rows=buckets.get(s.id);for(let i=0;i<3;i++)days[i].push(...rows[i])}
 for(let i=0;i<ff.length;i++){const f=ff[i],q=idx.frames[p.firstIndex+i];need(q[0]===f[0]&&q[1]===f[1]&&q[2]===p.index,'global cursor source');const a=JSON.stringify(row(g.nodes,f,daily)),b=JSON.stringify(row(g.nodes,f,days));need(a===b,'exact sharded windows');digest.update(checked?',':'[');digest.update(b);checked++}
 fs.writeFileSync(out+'/'+p.file,b);
 groups.push({...p,firstModel,lastModel,dailyIds});sharedDailyBytes+=needShards.reduce((n,s)=>n+s.bytes,0);maxInitial=Math.max(maxInitial,boot.bytes+p.bytes+needShards.reduce((n,s)=>n+s.bytes,0))
}
digest.update(']');const exactSha=digest.digest('hex');need(checked===old.rows&&exactSha===old.projectedRowsSha256&&exactSha===idx.meta.presentationProjection.projectedRowsSha256,'exact entire Q281 archive');
const T={schema:'living-mars-progressive-sharded-v2',sourceCommit:old.sourceCommit,identity:old.identity,sourceSha:old.sourceSha,projectedRowsSha256:exactSha,start:old.start,end:old.end,rows:checked,boot,shards,groups,totalBytes:boot.bytes+shards.reduce((n,s)=>n+s.bytes,0)+groups.reduce((n,p)=>n+p.bytes,0)};
fs.writeFileSync(out+'/transport-proof.json',JSON.stringify(T,null,2));
console.log(JSON.stringify({status:'PASS',source:old.sourceSha,rows:checked,exactSha,oldTotal:old.totalBytes,newTotal:T.totalBytes,oldIndex:old.index.bytes,bootBytes:boot.bytes,dailyBytes:shards.reduce((n,s)=>n+s.bytes,0),dailyRequests:shards.length,groups:groups.length,maxInitialDataBytes:maxInitial,duplicatedDailyBytesAvoided:sharedDailyBytes-shards.reduce((n,s)=>n+s.bytes,0),retainedGroupBytes:groups.reduce((n,p)=>n+p.bytes,0)},null,2));
