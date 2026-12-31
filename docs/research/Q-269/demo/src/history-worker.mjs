/** One shared exact graph, a verified historical prefix first, future append only in worker. */
import {TRANSPORT as T} from './transport-pin.mjs';
const need=(x,m)=>{if(!x)throw Error(m)},decoder=new TextDecoder('utf-8',{fatal:true});
const sha=async b=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),x=>x.toString(16).padStart(2,'0')).join('');
let nodes=[],frames=[],shapes,meta,head,finalFrame,nextGroup=0,loading=false,failed=false,requests=0,received=0,rowRequests=0,cache=new Map();
async function exactStream(body,n){need(body&&Number.isSafeInteger(n)&&n>0&&n<=16_000_000,'prefix byte bound');const rd=body.getReader(),out=new Uint8Array(n);let off=0;try{for(;;){const x=await rd.read();if(x.done)break;need(x.value instanceof Uint8Array&&off+x.value.length<=n,'prefix size');out.set(x.value,off);off+=x.value.length}}finally{try{await rd.cancel()}catch{}rd.releaseLock()}need(off===n,'prefix length');return out}
async function fetchFile(p){const url=new URL('../'+p.file,import.meta.url);need(url.origin===location.origin&&p.bytes<=800000,'prefix URL cap');requests++;const r=await fetch(url,{credentials:'same-origin',redirect:'error'});need(r.ok&&r.url===url.href,'prefix HTTP');const l=r.headers.get('content-length'),ce=r.headers.get('content-encoding');/* Fetch body is decoded; Content-Length describes encoded wire bytes. */if(l!==null&&(!ce||ce.toLowerCase().trim()==='identity'))need(/^\d+$/.test(l)&&Number(l)===p.bytes,'prefix HTTP size');const b=await exactStream(r.body,p.bytes);need(await sha(b)===p.sha256,'prefix transport SHA');received+=b.length;return b;}
async function base(){const p=T.base,arr=await Promise.all(p.parts.map(fetchFile)),b=new Uint8Array(p.bytes);for(let i=0;i<arr.length;i++)b.set(arr[i],p.parts[i].offset);need(await sha(b)===p.sha256,'base logical SHA');return b}
async function decode(bytes,p){const raw=await exactStream(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip')),p.rawBytes),x=JSON.parse(decoder.decode(raw));need(x.schema==='living-mars-prefix-fragment-v1'&&x.slot===p.slot&&x.nodeStart===p.nodeStart&&x.frameStart===p.frameStart&&x.nodes.length===p.nodeCount&&x.frames.length===p.frameCount,'fragment binding');return x}
function append(x,p){need(nodes.length===x.nodeStart&&frames.length===x.frameStart,'prefix contiguity');
 if(x.slot===-1){meta=x.meta;shapes=x.shapes;head=x.journalHead;finalFrame=x.finalFrame;need(meta.identitySha256===T.identity&&meta.sourceCommit===T.sourceCommit&&meta.coverage.endUtcMs===T.end,'canonical identity');}
 for(let i=0;i<x.nodes.length;i++){const a=x.nodes[i];need(Array.isArray(a)&&Number.isInteger(a[0])&&a[0]>=-1&&a[0]<shapes.length,'node shape');nodes.push(a)}
 for(const f of x.frames){const old=frames.at(-1);need(Array.isArray(f)&&f.length===5&&f.every(Number.isSafeInteger)&&f.slice(2).every(i=>i>=0&&i<nodes.length)&&(!old||f[0]>old[0]&&f[1]>old[1]),'exact frame order');frames.push(f)}
 need(frames.at(-1)[1]===p.endUtcMs,'exact fragment end');
}
async function appendGroup(g,b,yielding=false){for(const p of g.fragments){const bytes=b.subarray(p.offset,p.offset+p.bytes);need(bytes.length===p.bytes,'fragment slice');append(await decode(bytes,p),p);if(yielding)await new Promise(r=>setTimeout(r,0));}}
function read(id,memo){if(memo.has(id))return memo.get(id);const a=nodes[id],v=a[0]===-1?[]:{};memo.set(id,v);
 const val=x=>{if(Array.isArray(x)){need(x.length===1&&Number.isSafeInteger(x[0])&&x[0]>=0&&x[0]<id,'node ref order');return read(x[0],memo)}need(x===null||typeof x==='string'||typeof x==='boolean'||Number.isFinite(x),'node atom');return x};
 if(a[0]===-1){for(let k=1;k<a.length;k++)v.push(val(a[k]));}else{const s=shapes[a[0]];need(s.length===a.length-1,'node shape');for(let k=1;k<a.length;k++){need(!['__proto__','prototype','constructor'].includes(s[k-1]),'node key');v[s[k-1]]=val(a[k]);}}return v}
// Q268 exact chart data: choose existing rows from shared daily series; no solver.
function expandWindows(w){const daily=meta.surfaceSeries?.daily;if(!daily)return w;const out={};for(const span of [7,30])out[span]=w[span].map((x,i)=>({start:x.start,end:x.end,rows:x.start===x.end?[x.last]:[x.first,...daily[i].filter(p=>p.ms>x.start&&p.ms<x.end),x.last],limit:x.limit}));return out;}
function row(i){if(cache.has(i)){const v=cache.get(i);cache.delete(i);cache.set(i,v);return v}const f=frames[i],m=new Map(),v={modelMs:f[0],utcMs:f[1],s:read(f[2],m),interval:read(f[3],m),windows:expandWindows(read(f[4],m))};cache.set(i,v);while(cache.size>3)cache.delete(cache.keys().next().value);return v}
function locate(utc,live){let l=0,h=frames.length;while(l<h){const mid=(l+h)>>1;if(frames[mid][1]<=utc)l=mid+1;else h=mid}const a=Math.max(0,l-1);if(live||l===frames.length)return a;return Math.abs(frames[a][1]-utc)<=Math.abs(frames[l][1]-utc)?a:l}
function stats(){return{requests,received,rows:frames.length,nodes:nodes.length,availableEnd:frames.at(-1)?.[1],nextGroup,rowRequests,cacheRows:cache.size,failed}}
async function init(now){need(!loading&&!meta&&Number.isSafeInteger(now),'init once');loading=true;const t=performance.now(),slot=Math.max(0,Math.min(75,Math.floor((now-T.start)/T.slotMs))),group=Math.min(T.groups.length-1,Math.floor(Math.min(75,slot+1)/4)),selected=T.groups.slice(0,group+1);
 const [b,...rest]=await Promise.all([base(),...selected.map(fetchFile)]);const fetchMs=performance.now()-t,dt=performance.now();append(await decode(b,T.base),T.base);for(let i=0;i<selected.length;i++)await appendGroup(selected[i],rest[i]);nextGroup=group+1;
 const utc=Math.max(meta.coverage.startUtcMs,Math.min(meta.coverage.endUtcMs,now));need(frames.at(-1)[1]>=utc,'initial past coverage');
 loading=false;const current=row(locate(utc,true)),genesis=row(0);self.postMessage({type:'ready',meta,frames:frames.map(f=>[f[0],f[1]]),current,genesis,head,finalFrame,stats:{...stats(),slot,group,fetchMs,decodeMs:performance.now()-dt}});
}
async function future(){if(loading||failed||nextGroup>=T.groups.length)return;loading=true;const t=performance.now();try{
 while(nextGroup<T.groups.length){const batch=T.groups.slice(nextGroup,nextGroup+3),bs=await Promise.all(batch.map(fetchFile));for(let i=0;i<batch.length;i++){const f0=frames.length;await appendGroup(batch[i],bs[i],true);nextGroup++;self.postMessage({type:'extend',frames:frames.slice(f0).map(f=>[f[0],f[1]]),stats:stats()});await new Promise(r=>setTimeout(r,0));}}
 need(frames.length===T.fullRows&&nodes.length===T.fullNodes,'complete prefix series');self.postMessage({type:'complete',stats:{...stats(),futureMs:performance.now()-t}});
 }catch(e){failed=true;self.postMessage({type:'future-error',error:String(e.message||e),stats:stats()})}finally{loading=false}}
self.onmessage=e=>{const x=e.data;try{
 if(x.type==='init'){init(x.now).catch(e=>self.postMessage({type:'init-error',error:String(e.message||e)}));return}
 if(x.type==='preload'){future();return}
 if(x.type==='row'){need(meta&&Number.isSafeInteger(x.utc)&&Number.isSafeInteger(x.id)&&Number.isSafeInteger(x.cutoff)&&x.utc<=x.cutoff,'row protocol / present cutoff');const u=Math.max(meta.coverage.startUtcMs,Math.min(meta.coverage.endUtcMs,x.utc));need(u<=frames.at(-1)[1],'row beyond verified prefix');rowRequests++;self.postMessage({type:'row',id:x.id,row:row(locate(u,true)),stats:stats()});return}
 }catch(e){self.postMessage({type:'row-error',id:x?.id,error:String(e.message||e)})}};
