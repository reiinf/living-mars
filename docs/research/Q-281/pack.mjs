/** Exact contiguous compressed prefixes. Group at most four hours to reduce
 * HTTP and async gzip/decode round-trips; first group stays one hour. */
import fs from 'node:fs'; import path from 'node:path'; import {createHash} from 'node:crypto'; import {gzipSync,gunzipSync} from 'node:zlib'; import {performance} from 'node:perf_hooks';
import {encodeFragment,decodeFragment} from './graph-codec.mjs';
const [source,out]=process.argv.slice(2).map(p=>path.resolve(p)),sha=b=>createHash('sha256').update(b).digest('hex'),need=(x,m)=>{if(!x)throw Error(m)};
fs.mkdirSync(out,{recursive:true});const orig=gunzipSync(fs.readFileSync(source+'/bundle.gz')),a=JSON.parse(orig),start=Date.parse(a.meta.generatedUtc),end=a.meta.coverage.endUtcMs,slotMs=15*60000;
let nodeAt=0,frameAt=0,encodeMs=0,decodeMs=0; const groups=[],roundNodes=[],roundFrames=[];
function read(id,memo){if(memo.has(id))return memo.get(id);const n=a.nodes[id],v=n[0]===-1?[]:{};memo.set(id,v);const val=x=>Array.isArray(x)?read(x[0],memo):x;if(n[0]===-1){for(const x of n.slice(1))v.push(val(x))}else for(let k=1;k<n.length;k++)v[a.shapes[n[0]][k-1]]=val(n[k]);return v}
const final=a.frames.at(-1),journalHead=read(final[2],new Map());
function make(frames,slot,endUtc){
 need(frames.length>0,'nonempty fragment');let n1=nodeAt;
 for(const f of frames)for(const id of f.slice(2))n1=Math.max(n1,id+1);const nodes=a.nodes.slice(nodeAt,n1);
 for(let i=0;i<nodes.length;i++)for(const v of nodes[i].slice(1))if(Array.isArray(v))need(v[0]<nodeAt+i,'contiguous DAG dependencies');
 const obj={schema:'living-mars-prefix-fragment-v1',slot,nodeStart:nodeAt,frameStart:frameAt,nodes,frames};
 if(slot===-1){obj.meta=a.meta;obj.shapes=a.shapes;obj.journalHead=journalHead;obj.finalFrame=[final[0],final[1]]}
 let t=performance.now();const raw=encodeFragment(obj,a.shapes);encodeMs+=performance.now()-t;
 need(raw.length<=16_000_000,'binary logical bound');const gz=gzipSync(raw,{level:9,mtime:0}),h=sha(gz),parts=[];
 const pin={slot,startUtcMs:frames[0][1],endUtcMs:frames.at(-1)[1],slotEndUtcMs:endUtc,nodeStart:nodeAt,nodeCount:nodes.length,frameStart:frameAt,frameCount:frames.length,bytes:gz.length,rawBytes:raw.length,sha256:h,parts};
 t=performance.now();const dec=decodeFragment(gunzipSync(gz),a.shapes,pin);decodeMs+=performance.now()-t;
 need(JSON.stringify(obj)===JSON.stringify(dec),'exact fragment roundtrip');
 return {pin,gz,n1,dec}
}
function record(x){nodeAt=x.n1;frameAt+=x.pin.frameCount;for(const n of x.dec.nodes)roundNodes.push(n);for(const r of x.dec.frames)roundFrames.push(r)}
const base=make(a.frames.filter(f=>f[1]<start),-1,start-1);
for(let i=0;i<base.gz.length;i+=750000){const b=base.gz.subarray(i,i+750000),file='history-'+base.pin.sha256+'.part-'+String(base.pin.parts.length).padStart(2,'0')+'.bin';fs.writeFileSync(out+'/'+file,b);base.pin.parts.push({file,offset:i,bytes:b.length,sha256:sha(b)})}
record(base);
for(let s=start,slot=0;s<=end;){let slots=slot===0?4:16; let x,e;
 for(;;){e=Math.min(s+slotMs*slots-1,end);const f=a.frames.filter(x=>x[1]>=s&&x[1]<=e);need(f[0][1]===s,'exact minute grid slot');x=make(f,slot,e);if(x.gz.length<=800000)break;need(slots>1,'one slot compressed cap');slots=Math.max(1,Math.floor(slots/2))}
 const {parts,...p}=x.pin,b=x.gz,h=sha(b),file='future-'+h+'.bin';fs.writeFileSync(out+'/'+file,b);
 const lastSlot=Math.floor((e-start)/slotMs);groups.push({index:groups.length,file,bytes:b.length,sha256:h,fragments:[{...p,offset:0}],firstSlot:slot,lastSlot,endUtcMs:p.endUtcMs});record(x);slot=lastSlot+1;s=start+slot*slotMs
}
need(nodeAt===a.nodes.length&&frameAt===a.frames.length,'all full archive nodes and frames');const reconstructed=Buffer.from(JSON.stringify({meta:base.dec.meta,shapes:base.dec.shapes,nodes:roundNodes,frames:roundFrames}));need(sha(reconstructed)===sha(orig),'whole original graph exact byte reassembly');need(JSON.stringify(base.dec.journalHead)===JSON.stringify(journalHead),'exact journal head');
const result={schema:'living-mars-prefix-series-v1',codec:'LMQ281A',slotMs,start,end,identity:a.meta.identitySha256,sourceCommit:a.meta.sourceCommit,fullRows:a.frames.length,fullNodes:a.nodes.length,fullRawSha256:sha(orig),base:base.pin,groups,totalBytes:base.pin.bytes+groups.reduce((n,g)=>n+g.bytes,0)};
const last=groups.at(-1).lastSlot;result.prefixes=[...new Set([0,3,Math.min(28,last),last])].map(slot=>{const gi=groups.findIndex(g=>g.lastSlot>=Math.min(last,slot+1)),x=groups.slice(0,gi+1);return{slot,group:gi,bytes:base.pin.bytes+x.reduce((n,g)=>n+g.bytes,0),requests:base.pin.parts.length+x.length,rows:base.pin.frameCount+x.flatMap(g=>g.fragments).reduce((n,f)=>n+f.frameCount,0),through:x.at(-1).endUtcMs}});
fs.writeFileSync(out+'/transport-proof.json',JSON.stringify(result,null,2));
console.log(JSON.stringify({status:'PASS',source:sha(orig),rows:a.frames.length,nodes:a.nodes.length,baseBytes:base.pin.bytes,baseRawBytes:base.pin.rawBytes,bytes:result.totalBytes,groups:groups.length,prefixes:result.prefixes,encodeMs,decodeMs},null,2));
