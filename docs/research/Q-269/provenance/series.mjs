/** Shared precomputed historical surface series + compact window selectors.
 * Reassembly only: exact rows already computed by Q204, no numeric physics. */
import fs from 'node:fs';import path from 'node:path';import {createHash} from 'node:crypto';import {gzipSync,gunzipSync} from 'node:zlib';
const [src,out]=process.argv.slice(2).map(p=>path.resolve(p)),sha=b=>createHash('sha256').update(b).digest('hex'),need=(x,m)=>{if(!x)throw Error(m)},eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);fs.mkdirSync(out,{recursive:true});
const original=gunzipSync(fs.readFileSync(src+'/bundle.gz')),a=JSON.parse(original),epoch=a.meta.coverage.startModelMs,DAY=86400000;
function read(id,memo){if(memo.has(id))return memo.get(id);const n=a.nodes[id],v=n[0]===-1?[]:{};memo.set(id,v);const val=x=>Array.isArray(x)?read(x[0],memo):x;if(n[0]===-1)for(const x of n.slice(1))v.push(val(x));else for(let k=1;k<n.length;k++)v[a.shapes[n[0]][k-1]]=val(n[k]);return v}
const get=f=>{const m=new Map();return{modelMs:f[0],utcMs:f[1],s:read(f[2],m),interval:read(f[3],m),windows:read(f[4],m)}};
const maps=Array.from({length:3},()=>new Map()),reduce=r=>({ms:r.ms,reading:r.reading==null?r.reading:{liquid:r.reading.liquid,outside:r.reading.outside}});
for(const f of a.frames){const r=get(f);for(const span of [7,30])for(let i=0;i<3;i++)for(const p of r.windows[span][i].rows){if((p.ms-epoch)%DAY!==0)continue;const q=reduce(p),old=maps[i].get(p.ms);if(old)need(eq(old,q),'shared day reading exact');else maps[i].set(p.ms,q)}}
const daily=maps.map(m=>[...m.values()].sort((a,b)=>a.ms-b.ms));
function compact(w){const out={};for(const span of [7,30])out[span]=w[span].map(x=>({start:x.start,end:x.end,limit:x.limit,first:x.rows[0],last:x.rows.at(-1)}));return out}
function expand(w){const out={};for(const span of [7,30])out[span]=w[span].map((x,i)=>({start:x.start,end:x.end,rows:x.start===x.end?[x.last]:[x.first,...daily[i].filter(p=>p.ms>x.start&&p.ms<x.end),x.last],limit:x.limit}));return out}
const nodes=[],nodeIndex=new Map(),shapes=[],shapeIndex=new Map(),frames=[];
function enc(v){if(v===null||typeof v!=='object')return v;let n;if(Array.isArray(v))n=[-1,...v.map(enc)];else{const keys=Object.keys(v),k=JSON.stringify(keys);let sid=shapeIndex.get(k);if(sid===undefined){sid=shapes.length;shapes.push(keys);shapeIndex.set(k,sid)}n=[sid,...keys.map(k=>enc(v[k]))]};const k=JSON.stringify(n);let i=nodeIndex.get(k);if(i===undefined){i=nodes.length;nodes.push(n);nodeIndex.set(k,i)}return[i]}
let fullWindowBytes=0,compactWindowBytes=0,exactWindows=0;
for(const f of a.frames){const r=get(f),w=compact(r.windows),round=expand(w);need(eq(round,r.windows),'exact precomputed row reassembly '+r.modelMs);exactWindows+=6;fullWindowBytes+=Buffer.byteLength(JSON.stringify(r.windows));compactWindowBytes+=Buffer.byteLength(JSON.stringify(w));frames.push([r.modelMs,r.utcMs,enc(r.s)[0],enc(r.interval)[0],enc(w)[0]])}
const meta={...a.meta,surfaceSeries:{schema:'living-mars-shared-exact-daily-series-v1',daily}},obj={meta,shapes,nodes,frames},raw=Buffer.from(JSON.stringify(obj)),b=gzipSync(raw,{level:9,mtime:0});
const proof={status:'PASS',source:meta.sourceCommit,identity:meta.identitySha256,rows:frames.length,exactWindows,originalLeanRawBytes:original.length,originalLeanGzipBytes:fs.statSync(src+'/bundle.gz').size,packedBytes:raw.length,gzipBytes:b.length,rawSha256:sha(raw),sha256:sha(b),nodes:nodes.length,shapes:shapes.length,fullWindowBytes,compactWindowBytes,dailyPoints:daily.map(x=>x.length),dailyBytes:Buffer.byteLength(JSON.stringify(daily))};
fs.writeFileSync(out+'/bundle.gz',b);fs.writeFileSync(out+'/series-proof.json',JSON.stringify(proof,null,2));console.log(JSON.stringify(proof,null,2));
