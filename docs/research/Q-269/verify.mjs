/** Standalone verification of the published static project. No private research
 * paths required. Optionally compare canonical source root assets and restore
 * an exact projected archive for browser.cjs. */
import fs from 'node:fs';import path from 'node:path';import {createHash} from 'node:crypto';import {gunzipSync,gzipSync} from 'node:zlib';import {fileURLToPath} from 'node:url';
const here=path.dirname(fileURLToPath(import.meta.url)),demo=path.join(here,'demo'),T=JSON.parse(fs.readFileSync(path.join(here,'transport-proof.json'))),inventory=JSON.parse(fs.readFileSync(path.join(here,'inventory.json')));
let checks=0;const need=(x,m)=>{if(!x)throw Error(m);checks++},sha=x=>createHash('sha256').update(x).digest('hex'),read=n=>fs.readFileSync(path.join(demo,n)),json=x=>JSON.parse(x);
const all=[];function walk(dir){for(const x of fs.readdirSync(dir,{withFileTypes:true})){const p=path.join(dir,x.name);if(x.isDirectory())walk(p);else{need(x.isFile(),'regular file');all.push(path.relative(demo,p))}}}walk(demo);
need(all.length===Object.keys(inventory.files).length,'complete file set');
for(const n of all){const p=inventory.files[n],b=read(n);need(p&&p.bytes===b.length&&p.sha256===sha(b)&&b.length<=800000,'exact leaf '+n)}
need(all.reduce((a,n)=>a+inventory.files[n].bytes,0)===inventory.bytes,'all bytes');
const nodes=[],frames=[];let meta,shapes,head,finalFrame;
function append(b,p){need(b.length===p.bytes&&sha(b)===p.sha256,'compressed fragment');const bytes=gunzipSync(b);need(bytes.length===p.rawBytes,'raw bound');const x=json(bytes);need(x.schema==='living-mars-prefix-fragment-v1'&&x.slot===p.slot&&x.nodeStart===nodes.length&&x.frameStart===frames.length&&x.nodes.length===p.nodeCount&&x.frames.length===p.frameCount,'fragment binding');
 if(x.slot===-1){({meta,shapes,journalHead:head,finalFrame}=x);need(meta.identitySha256===T.identity&&meta.sourceCommit===T.sourceCommit&&meta.coverage.endUtcMs===T.end,'canonical identity');}
 for(const n of x.nodes){const id=nodes.length;need(Array.isArray(n)&&Number.isSafeInteger(n[0])&&n[0]>=-1&&n[0]<shapes.length,'node shape');if(n[0]>=0)need(shapes[n[0]].length===n.length-1,'arity');for(const v of n.slice(1))need(Array.isArray(v)?v.length===1&&Number.isSafeInteger(v[0])&&v[0]>=0&&v[0]<id:v===null||typeof v==='string'||typeof v==='boolean'||Number.isFinite(v),'finite atom/reference');nodes.push(n)}
 for(const f of x.frames){const old=frames.at(-1);need(f.length===5&&f.every(Number.isSafeInteger)&&f.slice(2).every(i=>i>=0&&i<nodes.length)&&(!old||old[0]<f[0]&&old[1]<f[1]),'exact frame order');frames.push(f)}
 need(frames.at(-1)[1]===p.endUtcMs,'exact fragment end');
}
let off=0;const base=T.base.parts.map(p=>{const b=read(p.file);need(p.offset===off&&b.length===p.bytes&&sha(b)===p.sha256,'base part SHA');off+=b.length;return b});append(Buffer.concat(base),T.base);
for(const [i,g] of T.groups.entries()){const b=read(g.file);need(i===g.index&&b.length===g.bytes&&sha(b)===g.sha256,'group SHA/order');let o=0;for(const p of g.fragments){need(p.offset===o,'contiguous boundaries');append(b.subarray(o,o+p.bytes),p);o+=p.bytes}need(o===b.length,'exact group size')}
need(frames.length===T.fullRows&&nodes.length===T.fullNodes,'complete archive');need(T.totalBytes===T.base.bytes+T.groups.reduce((a,g)=>a+g.bytes,0),'transport budget');const raw=Buffer.from(JSON.stringify({meta,shapes,nodes,frames}));need(sha(raw)===T.fullRawSha256,'exact full projected archive bytes');
const P=json(fs.readFileSync(path.join(here,'provenance/series-proof.json')));need(P.rawSha256===sha(raw)&&P.rows===frames.length&&P.exactWindows===9768,'independent exact prior chart proof');
const O=json(fs.readFileSync(path.join(here,'provenance/observable-qa.json')));need(O.status==='PASS'&&O.checks===97680,'all-row prior visible proof');
function value(id,m=new Map()){if(m.has(id))return m.get(id);const n=nodes[id],x=n[0]===-1?[]:{};m.set(id,x);for(let i=1;i<n.length;i++){const v=n[i],a=Array.isArray(v)?value(v[0],m):v;if(n[0]===-1)x.push(a);else x[shapes[n[0]][i-1]]=a}return x}
need(JSON.stringify(value(frames.at(-1)[2]))===JSON.stringify(head)&&JSON.stringify(frames.at(-1).slice(0,2))===JSON.stringify(finalFrame),'verified journal head');
const minute=frames.filter(f=>f[1]>=T.start&&(f[1]-T.start)%60000===0);need(minute.length===(T.end-T.start)/60000+1&&minute.every((f,i)=>f[1]===T.start+i*60000),'complete exact minute grid alongside exact model-day records');for(let i=0;i<frames.length;i++){const f=frames[i];const w=value(f[4]);for(const span of [7,30])for(const [k,x] of w[span].entries()){const daily=meta.surfaceSeries.daily[k],rows=x.start===x.end?[x.last]:[x.first,...daily.filter(p=>p.ms>x.start&&p.ms<x.end),x.last];need(rows.length>0&&rows[0].ms===x.start&&rows.at(-1).ms===x.end&&rows.every((r,j)=>!j||r.ms>rows[j-1].ms),'chart selection order');}}
const pin=read('src/transport-pin.mjs').toString();need(pin==='export const TRANSPORT=Object.freeze('+JSON.stringify(T)+');\n','runtime transport pin exact');
need(read('src/resource-cache.mjs').toString().includes('Q-269'),'correct Pages route guard');
const html=read('index.html').toString();need(html.includes('../../../../assets/mars-viking.jpg')&&html.includes('./src/history-worker.bundle.js')&&!html.includes('<iframe'),'direct shell + shared map + worker');
for(const n of all)need(!/(?:^|\/)(?:world|simulation|hydrology)\.(?:mjs|js)$/.test(n)&&!n.startsWith('assets/'),'no solver or duplicate map files');
const root=process.argv[2];if(root&&root!=='-'){for(const [n,p] of Object.entries(meta.assets.files)){const b=fs.readFileSync(path.join(root,'assets',n));need(b.length===p.bytes&&sha(b)===p.sha256,'shared root asset '+n)}}
if(process.argv[3])fs.writeFileSync(process.argv[3],gzipSync(raw,{level:9}));
console.log(JSON.stringify({status:'PASS',checks,leaves:all.length,bytes:inventory.bytes,largest:Math.max(...Object.values(inventory.files).map(x=>x.bytes)),rows:frames.length,nodes:nodes.length,transportBytes:T.totalBytes,rawSha256:sha(raw),source:T.sourceCommit,identity:T.identity,coverage:{first:frames[0][1],start:T.start,end:T.end},assetsChecked:root&&root!=='-'?Object.keys(meta.assets.files).length:0},null,2));
