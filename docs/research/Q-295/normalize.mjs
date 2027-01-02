/** Shared content-addressed observation pool. Remove the edition-local slot
 * number and shape-number dictionary from each packet identity. Same exact
 * rows then have the same packet bytes across editions. */
import fs from 'node:fs'; import path from 'node:path'; import {createHash} from 'node:crypto'; import {gzipSync,gunzipSync} from 'node:zlib'; import {pathToFileURL} from 'node:url';
import {decodeFragment,encodeFragment} from '../Q-281/graph-codec.mjs';
const [source,transportPath,pool,out]=process.argv.slice(2).map(p=>path.resolve(p)),sha=b=>createHash('sha256').update(b).digest('hex'),need=(x,m)=>{if(!x)throw Error(m)};
const T=transportPath.endsWith('.mjs')?(await import(pathToFileURL(transportPath))).TRANSPORT:JSON.parse(fs.readFileSync(transportPath));
need(T.schema==='living-mars-progressive-sharded-v2','Q286 source only');fs.mkdirSync(pool,{recursive:true});fs.mkdirSync(out,{recursive:true});
function readPin(p){const b=fs.readFileSync(source+'/'+p.file);need(b.length===p.bytes&&sha(b)===p.sha256,'source pin '+p.file);const r=gunzipSync(b,{maxOutputLength:16_000_000});need(r.length===p.rawBytes,'source raw length');return{b,r}}
function put(file,b){const p=pool+'/'+file;if(fs.existsSync(p)){need(fs.readFileSync(p).equals(b),'pool collision');return false}fs.writeFileSync(p,b,{flag:'wx'});return true}
let reused=0,added=0;function copy(p){const {b,r}=readPin(p);if(put(p.file,b))added++;else reused++;return JSON.parse(r)}
const boot=copy(T.boot),daily=new Map;for(const p of T.shards)daily.set(p.id,copy(p).rows);
function value(nodes,shapes,id,m){if(m.has(id))return m.get(id);const n=nodes[id],v=n[0]===-1?[]:{};m.set(id,v);const val=x=>Array.isArray(x)?value(nodes,shapes,x[0],m):x;if(n[0]===-1)for(const x of n.slice(1))v.push(val(x));else for(let k=1;k<n.length;k++)v[shapes[n[0]][k-1]]=val(n[k]);return v}
function row(nodes,shapes,f,ids){const m=new Map(),w=value(nodes,shapes,f[4],m),windows={};for(const span of [7,30])windows[span]=w[span].map((x,i)=>({start:x.start,end:x.end,rows:x.start===x.end?[x.last]:[x.first,...ids.flatMap(id=>daily.get(id)[i].filter(r=>r.ms>x.start&&r.ms<x.end)),x.last],limit:x.limit}));return {modelMs:f[0],utcMs:f[1],s:value(nodes,shapes,f[2],m),interval:value(nodes,shapes,f[3],m),windows}}
let count=0,digest=createHash('sha256'),groups=[],rows=[];
for(const p of T.groups){const {r}=readPin(p),g=decodeFragment(r,boot.shapes,p);need(g.slot===p.index&&g.frames.length===p.frameCount&&g.nodes.length===p.nodeCount&&g.schema==='living-mars-independent-chunk-v1','source group binding');
 const shapes=[],si=new Map(),nodes=g.nodes.map(n=>{if(n[0]===-1)return n;const k=JSON.stringify(boot.shapes[n[0]]);if(!si.has(k)){si.set(k,shapes.length);shapes.push(boot.shapes[n[0]])}return[si.get(k),...n.slice(1)]});
 const x={schema:'living-mars-shared-group-v1',slot:0,nodeStart:0,frameStart:0,nodes,frames:g.frames,shapes};const raw=encodeFragment(x,shapes),b=gzipSync(raw,{level:9,mtime:0}),h=sha(b),file='group-'+h+'.bin',q={...p,file,bytes:b.length,rawBytes:raw.length,sha256:h,packetSlot:0};need(b.length<=800000,'packet cap');
 const dec=decodeFragment(gunzipSync(b),shapes,q);need(JSON.stringify(x)===JSON.stringify(dec),'local graph binary exact');
 for(let i=0;i<g.frames.length;i++){const a=JSON.stringify(row(g.nodes,boot.shapes,g.frames[i],p.dailyIds)),b=JSON.stringify(row(dec.nodes,dec.shapes,dec.frames[i],p.dailyIds));need(a===b,'exact projected row');digest.update(count?',':'[');digest.update(b);const rr=dec.frames[i];rows.push({ms:rr[0],utc:rr[1],sha256:sha(b)});count++}
 if(put(file,b))added++;else reused++;groups.push(q)
}
digest.update(']');need(count===T.rows&&digest.digest('hex')===T.projectedRowsSha256,'exact entire edition');const outT={...T,groups,totalBytes:T.boot.bytes+T.shards.reduce((n,p)=>n+p.bytes,0)+groups.reduce((n,p)=>n+p.bytes,0),poolSchema:'living-mars-shared-pool-v1'};
fs.writeFileSync(out+'/transport.json',JSON.stringify(outT,null,2));fs.writeFileSync(out+'/rows.json.gz',gzipSync(Buffer.from(JSON.stringify(rows)),{level:9,mtime:0}));console.log(JSON.stringify({status:'PASS',source:T.sourceCommit,identity:T.identity,rows:count,groups:groups.length,added,reused,totalBytes:outT.totalBytes,sourceBytes:T.totalBytes},null,2));
