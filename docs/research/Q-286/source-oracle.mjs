/** Reconstruct a QA-only full graph from OLD Q281 verified release; exact
 * projected records, not original global DAG byte order. */
import fs from 'node:fs'; import path from 'node:path'; import {createHash} from 'node:crypto'; import {gzipSync,gunzipSync} from 'node:zlib';
import {decodeFragment} from '../Q-281/graph-codec.mjs';
const [stage,proof,out]=process.argv.slice(2).map(p=>path.resolve(p)),sha=b=>createHash('sha256').update(b).digest('hex'),need=(x,m)=>{if(!x)throw Error(m)};
const old=JSON.parse(gunzipSync(fs.readFileSync(proof))).transports.progressive;
function readPin(p){const b=fs.readFileSync(path.join(stage,p.file));need(b.length===p.bytes&&sha(b)===p.sha256,'source SHA '+p.file);const r=gunzipSync(b,{maxOutputLength:16_000_000});need(r.length===p.rawBytes,'source raw length');return r}
const idx=JSON.parse(readPin(old.index)),nodes=[],frames=[];
for(const p of old.groups){const g=decodeFragment(readPin(p),idx.shapes,p),offset=nodes.length;need(g.slot===p.index&&g.frames.length===p.frameCount&&g.nodes.length===p.nodeCount,'source binding');for(const n of g.nodes)nodes.push([n[0],...n.slice(1).map(v=>Array.isArray(v)?[v[0]+offset]:v)]);for(const f of g.frames){const q=idx.frames[frames.length];need(q[0]===f[0]&&q[1]===f[1]&&q[2]===p.index,'source coords');frames.push([f[0],f[1],...f.slice(2).map(n=>n+offset)])}}
need(frames.length===old.rows,'source coverage');const raw=Buffer.from(JSON.stringify({meta:idx.meta,shapes:idx.shapes,nodes,frames}));fs.mkdirSync(out,{recursive:true});fs.writeFileSync(out+'/bundle.gz',gzipSync(raw,{level:9,mtime:0}));console.log(JSON.stringify({rows:frames.length,nodes:nodes.length,rawSha256:sha(raw),bytes:fs.statSync(out+'/bundle.gz').size},null,2));
