// Presentation-only immutable bytes; no model inputs, clocks or physical state.
const MiB=1024*1024,abortError=()=>new DOMException('Отменено','AbortError');
export const POOL_LIMITS=Object.freeze({globe:{bytes:10*MiB,entries:40,file:512*1024,concurrency:2,queued:8},atlas:{bytes:4*MiB,entries:9,file:1024*1024,concurrency:2,queued:4},context:{bytes:8*MiB,entries:28,file:2*MiB,concurrency:2,queued:8}});
const resources=new Map();
export function registerResource(key,read){if(resources.has(key))throw Error('Duplicate resource '+key);resources.set(key,read);}
if(typeof window!=='undefined')window.q223Resources=Object.freeze({snapshot(){return Object.fromEntries([...resources].map(([k,read])=>[k,read()]));}});
export function createScheduler(limit){
 if(!Number.isInteger(limit)||limit<1||limit>4)throw Error('Decode limit');let active=0,peak=0;const queue=[];
 function pump(){while(active<limit&&queue.length){const q=queue.shift();active++;peak=Math.max(active,peak);Promise.resolve().then(q.work).then(q.ok,q.no).finally(()=>{active--;pump()})}}
 return {run(work){if(queue.length>=8)throw Error('Decode queue budget');return new Promise((ok,no)=>{queue.push({work,ok,no});pump()})},stats:()=>({active,queued:queue.length,peak,limit})};
}
function rootAssetPath(u){
 const edition=new URL(document.baseURI);
 if(edition.origin!==location.origin||!/\/docs\/research\/Q-259\/demo\/releases\/[a-f0-9]{64}\/(?:index\.html)?$/.test(edition.pathname))return null;
 const root=new URL('../../../../../../assets/',edition);
 if(u.origin!==root.origin||u.search||u.hash||!u.pathname.startsWith(root.pathname))return null;
 const p=u.pathname.slice(root.pathname.length);
 return /^[A-Za-z0-9_./-]+$/.test(p)&&p.split('/').every(x=>x&&!x.startsWith('.'))?p:null;
}
function pathAllowed(category,u){
 const p=rootAssetPath(u);if(p===null)return false;return category==='globe'?/^detail(?:-fine)?\/[0-3]-[0-7]\.webp$/.test(p):category==='atlas'?/^regional-atlas\/(?:hellas|valles|olympus)-(?:mola\.webp|mola\.bin|viking\.webp)$/.test(p):/^context\/(?:elysium-ctx-48m\.webp|scenario\/impact-art-v1\.webp|detail\/(?:24|12|6)\/[0-7]-[0-7]\.webp)$/.test(p);
}
const hex=bytes=>Array.from(new Uint8Array(bytes),b=>b.toString(16).padStart(2,'0')).join('');
async function digest(bytes){return hex(await crypto.subtle.digest('SHA-256',bytes))}
let catalogPromise=null,catalogLoads=0,catalogChecks=0,catalogBytes=0;
async function assetCatalog(){
 if(catalogPromise)return catalogPromise;
 const current=window.q217WorkerUrl?new URL('../release.json',window.q217WorkerUrl):new URL('./release.json',document.baseURI);
 const id=/\/releases\/([a-f0-9]{64})\/release\.json$/.exec(current.pathname)?.[1];
 if(!id||current.origin!==location.origin)throw Error('Asset catalog edition');
 const promise=(async()=>{catalogLoads++;const r=await fetch(current,{cache:'no-cache',credentials:'same-origin',redirect:'error'});if(!r.ok||!r.body)throw Error('Asset catalog HTTP '+r.status);
  const cap=768*1024,h=r.headers.get('content-length');if(h!==null&&(!/^\d+$/.test(h)||Number(h)>cap))throw Error('Asset catalog cap');
  const rd=r.body.getReader(),blocks=[];let n=0;try{for(;;){const x=await rd.read();if(x.done)break;if(!(x.value instanceof Uint8Array)||n+x.value.length>cap)throw Error('Asset catalog cap');n+=x.value.length;blocks.push(x.value)}}finally{try{await rd.cancel()}catch{}rd.releaseLock()}
  const bytes=new Uint8Array(n);let off=0;for(const b of blocks){bytes.set(b,off);off+=b.length}if(await digest(bytes)!==id)throw Error('Asset catalog digest');
  const d=JSON.parse(new TextDecoder('utf-8',{fatal:true}).decode(bytes)),a=d.sharedAssets;if(d.schema!=='living-mars-static-edition-v1'||d.poolSchema!=='q210-shared-v1'||!/^[a-f0-9]{64}$/.test(a?.bundle||'')||Object.keys(a.files||{}).length!==87)throw Error('Asset catalog shape');
  for(const [key,v] of Object.entries(a.files)){if(!/^[a-zA-Z0-9_./-]+$/.test(key)||key.split('/').some(x=>!x||x.startsWith('.'))||!Number.isSafeInteger(v?.bytes)||v.bytes<1||!/^[a-f0-9]{64}$/.test(v.sha256))throw Error('Asset catalog leaf')}
  catalogBytes=n;return a;
 })();catalogPromise=promise;try{return await promise}catch(e){if(catalogPromise===promise)catalogPromise=null;throw e;}
}
async function pinnedAsset(url){const a=await assetCatalog(),p=rootAssetPath(new URL(url));if(p===null||!Object.hasOwn(a.files,p))throw Error('Asset absent from pinned catalog');catalogChecks++;return a.files[p];}
// Q259 finite snapshot: shared root map bytes must still match the old descriptor.
const DIRECT_CAPS=Object.freeze({'mars-viking.jpg':512*1024,'mola-height.bin':512*1024,'regional-atlas/manifest.json':64*1024,'ice-context/index.json':128*1024});
export async function verifiedRootAsset(input){
 const u=new URL(input,document.baseURI),p=rootAssetPath(u),cap=DIRECT_CAPS[p];
 if(!p||!Object.hasOwn(DIRECT_CAPS,p))throw Error('Asset outside direct root pool');
 const pin=await pinnedAsset(u.href);
 if(pin.bytes>cap)throw Error('Pinned root asset cap');
 const r=await fetch(u,{cache:'no-cache',credentials:'same-origin',redirect:'error'});if(!r.ok||!r.body)throw Error('Root asset HTTP '+r.status);
 const length=r.headers.get('content-length');if(length!==null&&(!/^\d+$/.test(length)||Number(length)!==pin.bytes))throw Error('Root asset length');
 const rd=r.body.getReader(),out=new Uint8Array(pin.bytes);let n=0;
 try{for(;;){const x=await rd.read();if(x.done)break;if(!(x.value instanceof Uint8Array)||n+x.value.length>out.length)throw Error('Root asset cap');out.set(x.value,n);n+=x.value.length}}
 finally{try{await rd.cancel()}catch{}rd.releaseLock()}
 if(n!==pin.bytes||await digest(out)!==pin.sha256)throw Error('Root asset digest changed');
 return new Blob([out],{type:r.headers.get('content-type')||'application/octet-stream'});
}
registerResource('assetCatalog',()=>({loads:catalogLoads,checks:catalogChecks,rawBytes:catalogBytes,limit:768*1024}));
export function createBlobPool(category,{fetcher=globalThis.fetch,limit=POOL_LIMITS[category],pinFor=pinnedAsset}={}){
 if(!limit||!['bytes','entries','file','concurrency','queued'].every(k=>Number.isSafeInteger(limit[k])&&limit[k]>0))throw Error('Blob pool budget');
 const ready=new Map(),jobs=new Map(),queue=[];let bytes=0,active=0,peakActive=0,incomingBytes=0,peakIncoming=0,peakBytes=0,hits=0,joined=0,gets=0,fetched=0,evictions=0,abandoned=0,rejected=0;
 function prune(){while(bytes>limit.bytes||ready.size>limit.entries){const [key,b]=ready.entries().next().value;ready.delete(key);bytes-=b.size;evictions++}}
 function add(url,b){ready.set(url,b);bytes+=b.size;prune();peakBytes=Math.max(peakBytes,bytes)}
 function touch(url,b){ready.delete(url);ready.set(url,b);}
 async function transfer(u){
  const pin=await pinFor(u);if(pin&&pin.bytes>limit.file)throw Error('Pinned compressed asset cap');const max=pin?pin.bytes:limit.file;
  gets++;const r=await fetcher(u,{cache:'force-cache',credentials:'same-origin',redirect:'error'});if(!r.ok||!r.body)throw Error('Asset HTTP '+r.status);
  const h=r.headers.get('content-length');if(h!==null&&(!/^\d+$/.test(h)||Number(h)>max||pin&&Number(h)!==pin.bytes))throw Error('Compressed asset cap');
  const reader=r.body.getReader(),pieces=[];let n=0;
  try{for(;;){const x=await reader.read();if(x.done)break;if(!(x.value instanceof Uint8Array)||n+x.value.length>max)throw Error('Compressed asset cap');pieces.push(x.value);n+=x.value.length;incomingBytes+=x.value.length;peakIncoming=Math.max(peakIncoming,incomingBytes);}if(!n||h!==null&&Number(h)!==n)throw Error('Asset length');fetched+=n;const blob=new Blob(pieces,{type:r.headers.get('content-type')||''});if(pin&&(n!==pin.bytes||await digest(await blob.arrayBuffer())!==pin.sha256))throw Error('Compressed asset digest');return blob;}
  finally{incomingBytes-=n;try{await reader.cancel()}catch{}reader.releaseLock()}
 }
 function settle(j,error,b){if(jobs.get(j.url)!==j)throw Error('Blob job identity');jobs.delete(j.url);if(!error)add(j.url,b);else rejected++;for(const w of j.waiters){w.signal?.removeEventListener('abort',w.abort);if(error)w.no(error);else w.ok(b)}j.waiters.clear();}
 function pump(){while(active<limit.concurrency&&queue.length){const j=queue.shift();if(jobs.get(j.url)!==j)continue;if(!j.waiters.size){jobs.delete(j.url);abandoned++;continue;}j.loading=true;active++;peakActive=Math.max(peakActive,active);
   // Active immutable reads finish into the bounded pool even if camera moves; this
   // deliberately avoids cancel/re-request storm. Stale queued jobs never start.
   transfer(j.url).then(b=>settle(j,null,b),e=>settle(j,e)).finally(()=>{active--;pump()});}}
 function get(input,signal){
  const u=new URL(input,document.baseURI);if(!pathAllowed(category,u))return Promise.reject(Error('Asset outside approved pool'));if(signal?.aborted)return Promise.reject(abortError());
  const url=u.href,b=ready.get(url);if(b){hits++;touch(url,b);return Promise.resolve(b)}
  let j=jobs.get(url);if(j)joined++;else{if(queue.length>=limit.queued)return Promise.reject(Error('Asset queue budget'));j={url,waiters:new Set(),loading:false};jobs.set(url,j);queue.push(j)}
  const p=new Promise((ok,no)=>{const w={ok,no,signal,abort:null};w.abort=()=>{if(!j.waiters.delete(w))return;signal?.removeEventListener('abort',w.abort);no(abortError());if(!j.loading&&!j.waiters.size){jobs.delete(url);const i=queue.indexOf(j);if(i>=0)queue.splice(i,1);abandoned++}};j.waiters.add(w);signal?.addEventListener('abort',w.abort,{once:true})});pump();return p;
 }
 return {get,stats:()=>({bytes,entries:ready.size,active,queued:queue.length,peakActive,incomingBytes,peakIncoming,peakBytes,hits,joined,gets,fetched,evictions,abandoned,rejected,limit:{...limit}})};
}
export const globeBlobs=createBlobPool('globe'),atlasBlobs=createBlobPool('atlas'),contextBlobs=createBlobPool('context');
for(const [k,p] of [['globe',globeBlobs],['atlas',atlasBlobs],['context',contextBlobs]])registerResource(k+'Compressed',()=>p.stats());
export const dimensions=pic=>[pic.width||pic.naturalWidth,pic.height||pic.naturalHeight];
export function releaseImage(pic){try{if(typeof pic?.close==='function')pic.close();else pic?.removeAttribute?.('src')}catch{}}
export async function decodeImage(blob,target=null){const img=target||new Image(),url=URL.createObjectURL(blob);try{img.src=url;await img.decode();return img;}catch(e){if(!target)releaseImage(img);throw e;}finally{URL.revokeObjectURL(url)}}
export async function decodeBitmap(blob){if(typeof createImageBitmap==='function'){try{return await createImageBitmap(blob)}catch{}}return decodeImage(blob)}
// Atlas decoded imagery is exactly two LRU entries (current + one warm). One
// decode is in flight; only latest queued request may run. No stale picture
// is committed, and disposal never closes the pinned currently shown image.
export function createAtlasCache({load,dispose,max=2}={}){
 if(typeof load!=='function'||typeof dispose!=='function'||max!==2)throw Error('Atlas cache budget');
 const ready=new Map(),pending=new Map();let desired=null,queued=null,active=null,peak=0,closed=0,hits=0,loads=0,abandoned=0;
 function evict(){while(ready.size>=max){const key=[...ready.keys()].find(k=>k!==desired);if(!key)throw Error('Atlas pin overflow');const v=ready.get(key);ready.delete(key);dispose(v);closed++}}
 function spin(){if(active||!queued)return;const j=queued;queued=null;active=j;loads++;
  Promise.resolve().then(()=>load(j.key,j.arg)).then(v=>{evict();ready.set(j.key,v);peak=Math.max(peak,ready.size);j.ok(v)},e=>j.no(e)).finally(()=>{pending.delete(j.key);active=null;spin()});}
 function get(key,arg){desired=key;if(queued&&queued.key!==key){const old=queued;queued=null;pending.delete(old.key);old.no(abortError());abandoned++}
  if(ready.has(key)){const v=ready.get(key);ready.delete(key);ready.set(key,v);hits++;return Promise.resolve(v)}
  if(pending.has(key)){hits++;return pending.get(key).p}
  let ok,no;const p=new Promise((a,b)=>{ok=a;no=b}),j={key,arg,p,ok,no};pending.set(key,j);queued=j;spin();return p;
 }
 return {get,stats(){let bytes=0;for(const {pic,grid} of ready.values()){const [w,h]=dimensions(pic);bytes+=w*h*4+(grid?.byteLength||0)}return {count:ready.size,bytes,active:active?1:0,queued:queued?1:0,peak,closed,hits,loads,abandoned,desired,keys:[...ready.keys()],limit:max}}};
}
