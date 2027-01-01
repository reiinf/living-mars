/** Exact contiguous node graph prefixes: no repeated archive dictionaries or rollups. */
import fs from 'node:fs';import path from 'node:path';import {createHash} from 'node:crypto';import {gzipSync,gunzipSync} from 'node:zlib';
const [source,out]=process.argv.slice(2).map(p=>path.resolve(p)),sha=b=>createHash('sha256').update(b).digest('hex'),need=(x,m)=>{if(!x)throw Error(m)};
fs.mkdirSync(out,{recursive:true});const orig=gunzipSync(fs.readFileSync(source+'/bundle.gz')),a=JSON.parse(orig),start=Date.parse(a.meta.generatedUtc),end=a.meta.coverage.endUtcMs,slotMs=15*60000,pins=[];
let nodeAt=0,frameAt=0;
function read(id,memo){if(memo.has(id))return memo.get(id);const n=a.nodes[id],v=n[0]===-1?[]:{};memo.set(id,v);const val=x=>Array.isArray(x)?read(x[0],memo):x;if(n[0]===-1){for(const x of n.slice(1))v.push(val(x))}else for(let k=1;k<n.length;k++)v[a.shapes[n[0]][k-1]]=val(n[k]);return v}
const final=a.frames.at(-1),journalHead=read(final[2],new Map());
function save(frames,slot,endUtc){
 need(frames.length>0,'nonempty fragment');const n1=Math.max(nodeAt,...frames.flatMap(f=>f.slice(2).map(id=>id+1))),nodes=a.nodes.slice(nodeAt,n1);
 for(let i=0;i<nodes.length;i++)for(const v of nodes[i].slice(1))if(Array.isArray(v))need(v[0]<nodeAt+i,'contiguous DAG dependencies');
 const obj={schema:'living-mars-prefix-fragment-v1',slot,nodeStart:nodeAt,frameStart:frameAt,nodes,frames};
 if(slot===-1){obj.meta=a.meta;obj.shapes=a.shapes;obj.journalHead=journalHead;obj.finalFrame=[final[0],final[1]]}
 const raw=Buffer.from(JSON.stringify(obj)),gz=gzipSync(raw,{level:9,mtime:0}),h=sha(gz),parts=[];
 for(let i=0;i<gz.length;i+=750000){const b=gz.subarray(i,Math.min(i+750000,gz.length)),file='history-'+h+'.part-'+String(parts.length).padStart(2,'0')+'.bin';fs.writeFileSync(out+'/'+file,b);parts.push({file,offset:i,bytes:b.length,sha256:sha(b)})}
 const pin={slot,startUtcMs:frames[0][1],endUtcMs:frames.at(-1)[1],slotEndUtcMs:endUtc,nodeStart:nodeAt,nodeCount:nodes.length,frameStart:frameAt,frameCount:frames.length,bytes:gz.length,rawBytes:raw.length,sha256:h,parts};pins.push(pin);nodeAt=n1;frameAt+=frames.length;
}
// All historical rows before as-of (every Q259 selectable prior row preserved).
save(a.frames.filter(f=>f[1]<start),-1,start-1);
for(let s=start,i=0;s<=end;s+=slotMs,i++){const e=Math.min(s+slotMs-1,end),f=a.frames.filter(x=>x[1]>=s&&x[1]<=e);need(f[0][1]===s,'exact minute grid slot');save(f,i,e)}
need(nodeAt===a.nodes.length&&frameAt===a.frames.length,'all full archive nodes and frames');
const nodes=[],frames=[];let meta,shapes,head;
for(const p of pins){const b=Buffer.concat(p.parts.map(v=>fs.readFileSync(out+'/'+v.file))),x=JSON.parse(gunzipSync(b));need(sha(b)===p.sha256&&x.nodeStart===nodes.length&&x.frameStart===frames.length,'prefix exact');for(const n of x.nodes)nodes.push(n);for(const f of x.frames)frames.push(f);if(p.slot===-1){meta=x.meta;shapes=x.shapes;head=x.journalHead}}
need(sha(Buffer.from(JSON.stringify({meta,shapes,nodes,frames})))===sha(orig),'full graph exact byte reassembly');need(JSON.stringify(head)===JSON.stringify(journalHead),'exact journal head');
const last=pins.length-2;const prefixes=[...new Set([0,3,Math.min(28,last),last])].map(i=>{const upto=Math.min(pins.length-2,i+1),a=pins.filter(p=>p.slot<=upto);return{loadSlot:i,readyThroughSlot:upto,rows:a.reduce((n,x)=>n+x.frameCount,0),bytes:a.reduce((n,x)=>n+x.bytes,0),requests:a.reduce((n,x)=>n+x.parts.length,0),through:a.at(-1).endUtcMs}});
const proof={schema:'living-mars-prefix-series-v1',slotMs,start,end,identity:a.meta.identitySha256,sourceCommit:a.meta.sourceCommit,fullRows:a.frames.length,fullNodes:a.nodes.length,fullRawSha256:sha(orig),pins,totalBytes:pins.reduce((n,x)=>n+x.bytes,0),prefixes,baseRows:pins[0].frameCount,baseBytes:pins[0].bytes,maxPart:Math.max(...pins.flatMap(x=>x.parts.map(p=>p.bytes))),exact:true};fs.writeFileSync(out+'/fragment-proof.json',JSON.stringify(proof,null,2));console.log(JSON.stringify({...proof,pins:pins.length},null,2));
