// Q197 isolated static playback. No imports, no world/checkpoint solver or local physical interpolation.
const DAY=86400000, HEX=/^[0-9a-f]{64}$/;
export const DEFAULT_LIMITS=Object.freeze({manifestBytes:2*1024*1024,chunkBytes:800000,chunkRawBytes:2*1024*1024,cacheRawBytes:6*1024*1024,cacheCompressedBytes:2400000,cacheChunks:4,maxChunks:4096,maxRecords:32});
function require(ok,msg){if(!ok)throw new Error(msg)}
const safe=n=>Number.isSafeInteger(n), fin=n=>typeof n==='number'&&Number.isFinite(n), obj=o=>o&&typeof o==='object'&&!Array.isArray(o);
const hash=s=>typeof s==='string'&&HEX.test(s), iso=s=>typeof s==='string'&&safe(Date.parse(s))&&new Date(Date.parse(s)).toISOString()===s;
const utf8=new TextEncoder(), decoder=new TextDecoder('utf-8',{fatal:true});
export async function sha256(bytes){return Array.from(new Uint8Array(await globalThis.crypto.subtle.digest('SHA-256',bytes)),b=>b.toString(16).padStart(2,'0')).join('')}
function deepFreeze(x){if(obj(x)||Array.isArray(x)){Object.freeze(x);for(const v of Object.values(x))deepFreeze(v)}return x}
function parse(b){return JSON.parse(decoder.decode(b))}
function abort(signal){if(signal?.aborted)throw new DOMException('Отменено','AbortError')}
async function boundedStream(body,limit,signal){
 require(body&&typeof body.getReader==='function','Нет ограниченного потокового чтения');
 const reader=body.getReader(), chunks=[];let total=0;
 try{while(true){abort(signal);const {done,value}=await reader.read();if(done)break;abort(signal);require(value instanceof Uint8Array,'Недопустимый поток');total+=value.byteLength;require(total<=limit,'Превышен лимит байтов');chunks.push(value)}}
 catch(e){try{await reader.cancel()}catch{}throw e}finally{reader.releaseLock()}
 const joined=new Uint8Array(total);let off=0;for(const c of chunks){joined.set(c,off);off+=c.byteLength}return joined
}
async function fetchBounded(fetcher,url,limit,signal,exact=null){
 abort(signal);const r=await fetcher(url.href,{signal,cache:'no-cache',credentials:'same-origin',redirect:'error'});abort(signal);
 require(r.ok,'HTTP '+r.status);const n=r.headers.get('content-length');if(n!==null){require(/^\d+$/.test(n)&&Number(n)<=limit,'Превышен лимит HTTP');if(exact!==null)require(Number(n)===exact,'Неверный размер HTTP')}
 const bytes=await boundedStream(r.body,limit,signal);if(exact!==null)require(bytes.byteLength===exact,'Неверный размер чанка');return bytes
}
function coverage(c,epoch){
 require(obj(c),'Нет границ покрытия');for(const k of ['startModelMs','endModelMs','startUtcMs','endUtcMs'])require(safe(c[k]),'Некорректная граница покрытия');
 require(c.startModelMs<=c.endModelMs&&c.startUtcMs<=c.endUtcMs&&c.startModelMs>=epoch&&c.startUtcMs>=epoch,'Перевёрнутый диапазон');
 return c
}

function clockSegments(epoch,policy,id){
 require(obj(policy)&&policy.schema===1&&policy.id===id&&safe(policy.initialRate)&&policy.initialRate>=1&&policy.initialRate<=64&&Array.isArray(policy.changes),'Некорректная политика часов');
 const seg=[{utc:epoch,model:epoch,rate:policy.initialRate}];
 for(const c of policy.changes){
  require(obj(c)&&iso(c.utc)&&safe(c.rate)&&c.rate>=1&&c.rate<=64,'Некорректная смена темпа');
  const last=seg.at(-1),utc=Date.parse(c.utc),model=last.model+(utc-last.utc)*last.rate;
  require(utc>last.utc&&safe(model)&&model<=epoch+36525*DAY,'Некорректная граница темпа');seg.push({utc,model,rate:c.rate});
 }
 return seg
}
function firstUtc(seg,model){
 let s=seg[0];for(const v of seg){if(v.model>model)break;s=v}return s.utc+Math.ceil((model-s.model)/s.rate)
}
function checkClock(c,seg){require(c.startUtcMs===firstUtc(seg,c.startModelMs)&&c.endUtcMs===firstUtc(seg,c.endModelMs),'UTC не совпадает с политикой часов')}
const keys=['startModelMs','endModelMs','startUtcMs','endUtcMs'];
function sameCoverage(a,b){return keys.every(k=>a[k]===b[k])}
function extremes(ds){return {startModelMs:Math.min(...ds.map(x=>x.startModelMs)),endModelMs:Math.max(...ds.map(x=>x.endModelMs)),startUtcMs:Math.min(...ds.map(x=>x.startUtcMs)),endUtcMs:Math.max(...ds.map(x=>x.endUtcMs))}}
function chunkURL(base,href,sha){
 require(href==='chunks/'+sha+'.json.gz','Недопустимый адрес чанка');
 const u=new URL(href,base);require(u.origin===base.origin&&u.pathname.startsWith(new URL('.',base).pathname),'Чанк вне каталога');return u
}
export async function validateManifest(m,base,limits=DEFAULT_LIMITS){
 require(obj(m)&&m.schema==='living-mars-snapshots-v1','Неизвестный формат манифеста');require(obj(m.identity)&&hash(m.identitySha256),'Нет идентичности редакции');
 const i=m.identity;for(const k of ['worldId','historyRevision','clockId'])require(typeof i[k]==='string'&&i[k].length>0&&i[k].length<256,'Некорректная идентичность');
 for(const k of ['worldSha256','clockSha256','engineSha256','mathSha256'])require(hash(i[k]),'Некорректный отпечаток');
 require(iso(i.epoch)&&iso(m.generatedUtc),'Некорректное UTC');require(await sha256(utf8.encode(JSON.stringify(i)))===m.identitySha256,'Не совпадает идентичность редакции');
 const epoch=Date.parse(i.epoch),seg=clockSegments(epoch,m.clockPolicy,i.clockId);coverage(m.coverage,epoch);checkClock(m.coverage,seg);require(Array.isArray(m.tiers)&&m.tiers.length>0&&m.tiers.length<=2,'Нет уровней детализации');
 let total=0;const ids=new Set(),urls=new Set();
 for(const tier of m.tiers){
  require(obj(tier)&&['archive','recent'].includes(tier.id)&&!ids.has(tier.id),'Недопустимый уровень');ids.add(tier.id);coverage(tier.coverage,epoch);checkClock(tier.coverage,seg);
  require(tier.id==='archive'?(tier.cadenceUtcMs===null&&safe(tier.modelStrideDays)&&tier.modelStrideDays>0):(safe(tier.cadenceUtcMs)&&tier.cadenceUtcMs>0&&tier.modelStrideDays===null),'Неверная частота');require(Array.isArray(tier.chunks)&&tier.chunks.length>0,'Нет чанков');
  total+=tier.chunks.length;require(total<=limits.maxChunks,'Слишком много чанков');let prev=null;
  for(const d of tier.chunks){
   coverage(d,epoch);checkClock(d,seg);require(hash(d.sha256)&&hash(d.rawSha256),'Нет хешей чанка');chunkURL(base,d.href,d.sha256);require(!urls.has(d.href),'Повтор адреса чанка');urls.add(d.href);
   require(safe(d.bytes)&&d.bytes>0&&d.bytes<=limits.chunkBytes&&safe(d.rawBytes)&&d.rawBytes>0&&d.rawBytes<=limits.chunkRawBytes,'Размер чанка вне лимита');
   require(safe(d.count)&&d.count>=1&&d.count<=limits.maxRecords,'Недопустимое число снимков');
   if(prev){require(d.startModelMs===prev.endModelMs&&d.startUtcMs===prev.endUtcMs&&d.endModelMs>prev.endModelMs&&d.endUtcMs>prev.endUtcMs,'Непоследовательные чанки')}
   if(d.count===1)require(d.startModelMs===d.endModelMs&&d.startUtcMs===d.endUtcMs,'Неверная одиночная запись');
   else require(d.endModelMs>d.startModelMs&&d.endUtcMs>d.startUtcMs,'Пустой интервал чанка');prev=d;
  }
  require(safe(tier.count)&&tier.count===tier.chunks.reduce((sum,d)=>sum+d.count,0)-tier.chunks.length+1,'Неверное число кадров уровня');
  require(sameCoverage(extremes(tier.chunks),tier.coverage),'Границы уровня не совпадают');
 }
 require(sameCoverage(extremes(m.tiers.map(t=>t.coverage)),m.coverage),'Границы манифеста не совпадают');
 return deepFreeze(m)
}
function validateState(s,model,epoch){
 require(obj(s)&&safe(s.day)&&fin(s.age)&&s.day===Math.floor(s.age)&&Math.abs(s.age-(model-epoch)/DAY)<1e-10,'Неверная модельная дата снимка');
 for(const k of ['temp','pressure','oxygenPct','oxygenMbar','wet','living'])require(fin(s[k]),'Нет чисел снимка: '+k);
 require(s.pressure>0&&s.oxygenPct>=0&&s.oxygenPct<=100&&s.oxygenMbar>=0&&s.wet>=0&&s.wet<=1&&s.living>=0&&s.living<=1,'Физические показатели вне формата');
 require(Array.isArray(s.sites)&&s.sites.length===3&&Array.isArray(s.notes),'Нет регионов/журнала IX');
 for(const site of s.sites)require(obj(site)&&fin(site.water)&&site.water>=0&&site.water<=1&&fin(site.life)&&site.life>=0&&site.life<=1,'Некорректный регион');
 require(obj(s.hydrology)&&Array.isArray(s.hydrology.sites)&&s.hydrology.sites.length===3,'Нет фаз воды IX');
 for(const site of s.hydrology.sites)for(const k of ['ice','liquid','vapor'])require(fin(site[k])&&site[k]>=0,'Некорректная фаза воды');
}
export async function decodeChunk(bytes,d,tier,m,signal){
 require(bytes.byteLength===d.bytes&&await sha256(bytes)===d.sha256,'Повреждён сжатый чанк');abort(signal);
 require(typeof DecompressionStream==='function','Браузер без gzip-проигрывателя');
 const stream=new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'));
 const raw=await boundedStream(stream,d.rawBytes,signal);require(raw.byteLength===d.rawBytes&&await sha256(raw)===d.rawSha256,'Повреждён распакованный чанк');abort(signal);
 const x=parse(raw);require(obj(x)&&x.schema==='living-mars-snapshot-chunk-v1'&&x.identitySha256===m.identitySha256&&x.tier===tier.id,'Несовместимая редакция чанка');
 require(Array.isArray(x.records)&&x.records.length===d.count,'Неверное число снимков');let prev=null;const epoch=Date.parse(m.identity.epoch),seg=clockSegments(epoch,m.clockPolicy,m.identity.clockId);
 for(const r of x.records){
  require(obj(r)&&safe(r.modelMs)&&safe(r.utcMs)&&r.modelMs>=d.startModelMs&&r.modelMs<=d.endModelMs&&r.utcMs>=d.startUtcMs&&r.utcMs<=d.endUtcMs,'Некорректная отметка снимка');
  require(r.utcMs===firstUtc(seg,r.modelMs),'UTC кадра не совпадает с часами');
  if(prev)require(r.utcMs>prev.utcMs&&r.modelMs>prev.modelMs,'Непоследовательные снимки');
  validateState(r.s,r.modelMs,epoch);prev=r;
 }
 const a=x.records[0],z=x.records.at(-1);require(a.modelMs===d.startModelMs&&a.utcMs===d.startUtcMs&&z.modelMs===d.endModelMs&&z.utcMs===d.endUtcMs,'Границы чанка не совпадают');
 return deepFreeze(x.records)
}
// Nearest UTC within each tier: only one descriptor if inside, otherwise its neighbors.
// Each returned descriptor carries both end records => never interpolate or invent.
function candidates(t,utc){
 const ar=t.chunks;let lo=0,hi=ar.length;
 while(lo<hi){const md=(lo+hi)>>1;if(ar[md].endUtcMs<utc)lo=md+1;else hi=md}
 if(lo===ar.length)return [ar.at(-1)];if(utc>=ar[lo].startUtcMs)return [ar[lo]];
 return lo>0?[ar[lo-1],ar[lo]]:[ar[lo]]
}
function nearest(rows,utc){
 let lo=0,hi=rows.length;while(lo<hi){const md=(lo+hi)>>1;if(rows[md].utcMs<utc)lo=md+1;else hi=md}
 if(!lo)return rows[0];if(lo===rows.length)return rows.at(-1);return utc-rows[lo-1].utcMs<=rows[lo].utcMs-utc?rows[lo-1]:rows[lo]
}
function compareOverlap(a,b){
 if(a.identity!==b.identity)return;
 // Validate exact duplicates in any simultaneously loaded chunks, including tier joins.
 const first=b.rows[0].modelMs,last=b.rows.at(-1).modelMs;if(a.rows.at(-1).modelMs<first||a.rows[0].modelMs>last)return;
 const map=new Map(b.rows.map(r=>[r.modelMs,r]));
 for(const r of a.rows){const x=map.get(r.modelMs);if(x)require(r.utcMs===x.utcMs&&JSON.stringify(r.s)===JSON.stringify(x.s),'Несогласованный общий снимок')}
}
function sameFrame(a,b){return a&&b&&a.modelMs===b.modelMs&&a.utcMs===b.utcMs&&JSON.stringify(a.s)===JSON.stringify(b.s)}
export function createPlayback({manifestUrl,fetcher=globalThis.fetch,now=()=>Date.now(),limits={}}={}){
 const cap={...DEFAULT_LIMITS,...limits};for(const k in DEFAULT_LIMITS)require(safe(cap[k])&&cap[k]>0,'Неверный лимит проигрывателя');
 const base=new URL(manifestUrl,globalThis.location?.href??'http://localhost/');require(['http:','https:'].includes(base.protocol),'Нужен HTTP(S) статический источник');
 let active=null,last=null,requested=null,seq=0,controller=null,state='idle',error=null;const cache=new Map();let cacheRaw=0,cacheCompressed=0,transfers=0,gets=0;
 const key=(m,d)=>m.identitySha256+'/'+d.sha256;
 function putCache(k,x){
  if(cache.has(k))return; if(x.raw>cap.cacheRawBytes||x.bytes>cap.cacheCompressedBytes)return;
  while(cache.size&&(cache.size>=cap.cacheChunks||cacheRaw+x.raw>cap.cacheRawBytes||cacheCompressed+x.bytes>cap.cacheCompressedBytes)){
   const [old,v]=cache.entries().next().value;cache.delete(old);cacheRaw-=v.raw;cacheCompressed-=v.bytes;
  }cache.set(k,x);cacheRaw+=x.raw;cacheCompressed+=x.bytes
 }
 function getCache(k){const x=cache.get(k);if(x){cache.delete(k);cache.set(k,x)}return x}
 function begin(utc){require(safe(utc),'Неверный UTC курсор');controller?.abort();controller=new AbortController();const ticket=++seq;requested=utc;state='loading';error=null;return {ticket,signal:controller.signal,utc}}
 const isCurrent=c=>c.ticket===seq&&!c.signal.aborted;
 function ensureCurrent(c){abort(c.signal);require(c.ticket===seq,'Устаревший запрос')}
 function snapshot(){return Object.freeze({status:state,error,requestedUtcMs:requested,manifest:active,frame:last?.frame??null,frameTier:last?.tier??null,frameIdentity:last?.identity??null,selection:last?.selection??null,stats:Object.freeze({cacheChunks:cache.size,cacheRawBytes:cacheRaw,cacheCompressedBytes:cacheCompressed,receivedBytes:transfers,networkRequests:gets})})}
 async function fetchChunk(m,t,d,c,staged){
  const k=key(m,d);let v=staged.get(k)??getCache(k);
  if(!v){gets++;const bytes=await fetchBounded(fetcher,chunkURL(base,d.href,d.sha256),cap.chunkBytes,c.signal,d.bytes);transfers+=bytes.byteLength;ensureCurrent(c);
   const rows=await decodeChunk(bytes,d,t,m,c.signal);ensureCurrent(c);v={rows,identity:m.identitySha256,raw:d.rawBytes,bytes:d.bytes};
   for(const z of cache.values())compareOverlap(v,z);for(const z of staged.values())compareOverlap(v,z);staged.set(k,v);
  }return v;
 }
 async function pick(m,c,staged){
  const cov=m.coverage,utc=Math.max(cov.startUtcMs,Math.min(cov.endUtcMs,c.utc));let best=null;
  // Sequential bounded reads: no promise fanout; only descriptor neighbors of target.
  for(const t of m.tiers){for(const d of candidates(t,utc)){
   const v=await fetchChunk(m,t,d,c,staged);const r=nearest(v.rows,utc);const dist=Math.abs(r.utcMs-utc);
   if(best&&r.modelMs===best.frame.modelMs)require(sameFrame(r,best.frame),'Несогласованный снимок уровней');
   if(!best||dist<best.dist||(dist===best.dist&&(r.utcMs<best.frame.utcMs||(r.utcMs===best.frame.utcMs&&t.id==='recent'))))best={frame:r,tier:t.id,dist};
  }}
  require(best,'Нет снимка');
  return {...best,identity:m.identitySha256,selection:c.utc<cov.startUtcMs?'before-coverage':c.utc>cov.endUtcMs?'after-coverage':'covered'};
 }
 async function commit(m,c,staged,pick){
  ensureCurrent(c);const old=active;active=m;last=pick;
  // Drop obsolete revision cache only AFTER the candidate selected frame has been verified.
  if(old&&old.identitySha256!==m.identitySha256){cache.clear();cacheRaw=0;cacheCompressed=0;}
  for(const [k,v] of staged)putCache(k,v);
  state=pick.selection==='covered'?'ready':pick.selection;error=null;return snapshot()
 }
 function fail(e,c){if(!isCurrent(c))return Object.freeze({status:'stale'});state=last?'retained':'error';error=String(e?.message??e);return snapshot()}
 async function refresh(utc=now()){
  const c=begin(utc),staged=new Map();
  try{gets++;const bytes=await fetchBounded(fetcher,base,cap.manifestBytes,c.signal);transfers+=bytes.byteLength;ensureCurrent(c);const m=await validateManifest(parse(bytes),base,cap);ensureCurrent(c);
   if(active){require(Date.parse(m.generatedUtc)>=Date.parse(active.generatedUtc),'Получен устаревший манифест');if(m.identitySha256===active.identitySha256)require(m.coverage.startUtcMs<=active.coverage.startUtcMs&&m.coverage.endUtcMs>=active.coverage.endUtcMs,'Сокращено покрытие прежней редакции')}
   const result=await pick(m,c,staged);return await commit(m,c,staged,result)
  }catch(e){return fail(e,c)}
 }
 async function seek(utc){if(!active)return refresh(utc);const c=begin(utc),m=active,staged=new Map();
  try{const result=await pick(m,c,staged);return await commit(m,c,staged,result)}catch(e){return fail(e,c)}
 }
 async function step(direction=1){
  require(direction===1||direction===-1,'Некорректное направление');if(!active||!last)return refresh(now());
  const m=active,from=last.frame.utcMs,target=from+direction;
  if(target<m.coverage.startUtcMs||target>m.coverage.endUtcMs)return snapshot();
  const c=begin(target),staged=new Map();let best=null;
  try{
   for(const t of m.tiers)for(const d of candidates(t,target)){
    const v=await fetchChunk(m,t,d,c,staged);
    for(const r of v.rows){
     if(direction*(r.utcMs-from)<=0)continue;
     if(!best||direction*(r.utcMs-best.frame.utcMs)<0||(r.utcMs===best.frame.utcMs&&t.id==='recent'))best={frame:r,tier:t.id,identity:m.identitySha256,selection:'covered'};
    }
   }
   if(!best){ensureCurrent(c);state='ready';requested=from;return snapshot()}
   requested=best.frame.utcMs;return await commit(m,c,staged,best)
  }catch(e){return fail(e,c)}
 }
 function stop(){controller?.abort();++seq;state=last?'ready':'idle';error=null}
 return Object.freeze({refresh,seek,step,now:()=>seek(now()),snapshot,stop})
}
