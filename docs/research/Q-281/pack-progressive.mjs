/** Independent immutable chunks, newest-first historical preload. Every
 * projected row round-trips exactly (not merely headline indicators).
 * The index is lightweight; no solver state or interpolation is synthesized. */
import fs from 'node:fs'; import path from 'node:path'; import {createHash} from 'node:crypto'; import {gzipSync,gunzipSync} from 'node:zlib';
import {encodeFragment,decodeFragment} from './graph-codec.mjs';
const [source,out]=process.argv.slice(2).map(p=>path.resolve(p)),sha=b=>createHash('sha256').update(b).digest('hex'),need=(x,m)=>{if(!x)throw Error(m)};
const raw=gunzipSync(fs.readFileSync(source+'/bundle.gz')),a=JSON.parse(raw),groups=[],frames=[],DAY=86400000,MIN=60000,recentStart=Date.parse(a.meta.schedule.actualRangeStartUtc);
fs.mkdirSync(out,{recursive:true});
function value(nodes,id,m){if(m.has(id))return m.get(id);const n=nodes[id],v=n[0]===-1?[]:{};m.set(id,v);const val=x=>Array.isArray(x)?value(nodes,x[0],m):x;if(n[0]===-1)for(const x of n.slice(1))v.push(val(x));else for(let k=1;k<n.length;k++)v[a.shapes[n[0]][k-1]]=val(n[k]);return v}
function row(nodes,f){const m=new Map(),w=value(nodes,f[4],m),windows={},daily=a.meta.surfaceSeries.daily;for(const span of [7,30])windows[span]=w[span].map((x,i)=>({start:x.start,end:x.end,rows:x.start===x.end?[x.last]:[x.first,...daily[i].filter(p=>p.ms>x.start&&p.ms<x.end),x.last],limit:x.limit}));return {modelMs:f[0],utcMs:f[1],s:value(nodes,f[2],m),interval:value(nodes,f[3],m),windows}}
let checkRows=0;const digest=createHash('sha256');
function group(rows){
 const index=groups.length,nodes=[],map=new Map();function copy(id){if(map.has(id))return map.get(id);const old=a.nodes[id],n=[old[0],...old.slice(1).map(v=>Array.isArray(v)?[copy(v[0])]:v)],i=nodes.length;nodes.push(n);map.set(id,i);return i}
 const ff=rows.map(f=>[f[0],f[1],...f.slice(2).map(copy)]),obj={schema:'living-mars-independent-chunk-v1',slot:index,nodeStart:0,frameStart:0,nodes,frames:ff},r=encodeFragment(obj,a.shapes),b=gzipSync(r,{level:9,mtime:0}),h=sha(b),file='record-'+h+'.bin',p={index,file,sha256:h,bytes:b.length,rawBytes:r.length,nodeCount:nodes.length,frameCount:ff.length,firstUtc:ff[0][1],lastUtc:ff.at(-1)[1],firstIndex:frames.length,lastIndex:frames.length+ff.length-1};
 need(p.bytes<=800000,'independent packet cap');const d=decodeFragment(gunzipSync(b),a.shapes,p);for(let i=0;i<rows.length;i++){const old=JSON.stringify(row(a.nodes,rows[i])),now=JSON.stringify(row(d.nodes,d.frames[i]));need(old===now,'exact observable row');digest.update(checkRows?',':'[');digest.update(now);checkRows++;frames.push([ff[i][0],ff[i][1],index])}fs.writeFileSync(out+'/'+file,b);groups.push(p)
}
let batch=[],bucket=null;for(const f of a.frames){const k=f[1]<recentStart?'d'+Math.floor((f[0]-a.meta.coverage.startModelMs)/(DAY*20)):'m'+Math.floor(f[1]/(60*MIN));if(batch.length&&k!==bucket){group(batch);batch=[]}batch.push(f);bucket=k}if(batch.length)group(batch);digest.update(']');
const actual=digest.digest('hex');need(checkRows===a.frames.length&&(!a.meta.presentationProjection.projectedRowsSha256||actual===a.meta.presentationProjection.projectedRowsSha256),'exact full expanded archive');
const idx={schema:'living-mars-progressive-index-v1',meta:a.meta,shapes:a.shapes,frames,genesis:row(a.nodes,a.frames[0])},r=Buffer.from(JSON.stringify(idx)),b=gzipSync(r,{level:9,mtime:0}),h=sha(b),index={file:'index-'+h+'.bin',bytes:b.length,rawBytes:r.length,sha256:h};need(index.bytes<=800000&&index.rawBytes<=16_000_000,'index bound');fs.writeFileSync(out+'/'+index.file,b);
const T={schema:idx.schema,sourceCommit:a.meta.sourceCommit,identity:a.meta.identitySha256,sourceSha:sha(raw),start:a.meta.coverage.startUtcMs,end:a.meta.coverage.endUtcMs,rows:frames.length,index,groups,totalBytes:index.bytes+groups.reduce((n,g)=>n+g.bytes,0),exactRows:checkRows,projectedRowsSha256:actual};
fs.writeFileSync(out+'/transport-proof.json',JSON.stringify(T,null,2));
console.log(JSON.stringify({status:'PASS',source:T.sourceSha,rows:T.rows,groups:groups.length,indexBytes:index.bytes,bytes:T.totalBytes,minGroup:Math.min(...groups.map(x=>x.bytes)),maxGroup:Math.max(...groups.map(x=>x.bytes)),typicalCurrentGroup:groups.find(g=>g.firstUtc>=Date.parse(a.meta.generatedUtc))?.bytes},null,2));
