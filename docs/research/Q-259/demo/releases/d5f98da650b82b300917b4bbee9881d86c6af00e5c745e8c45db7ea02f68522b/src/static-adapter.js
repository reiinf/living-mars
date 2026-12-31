import {createPlayback,sha256} from './playback.mjs';
import {openRollups} from './rollup-reader.mjs';
export {installInterval as staticRollupInterval} from './rollup-interval-view.js';
const DAY=86400000,$=id=>document.getElementById(id);
const initialURL=new URL('./data/snapshots/manifest.json',document.baseURI);
const params=new URLSearchParams(location.search),HEX=/^[a-f0-9]{64}$/;
const initialBinding={url:initialURL,manifest:params.get('manifest'),rollups:params.get('rollups')};
function boundFetch({url,manifest:pinnedManifest,rollups:pinnedRollups,signal}){
 if(!HEX.test(pinnedManifest||'')||!HEX.test(pinnedRollups||'')||url.origin!==location.origin)throw Error('Missing edition pins');
 const snapshots=new URL('.',url),pool=new URL('../../shared-chunks/',new URL('../../',url));
 return async (input,options={})=>{
  const candidate=new URL(input,location.href);if(candidate.origin!==url.origin||!candidate.pathname.startsWith(snapshots.pathname)||candidate.search||candidate.hash)throw Error('Outside edition');
  const relative=candidate.pathname.slice(snapshots.pathname.length),chunk=/^(?:rollups\/)?chunks\/[a-f0-9]{64}\.json\.gz$/.test(relative);
  const pin=relative==='manifest.json'?pinnedManifest:relative==='rollups/manifest.json'?pinnedRollups:null;
  if(!pin&&!chunk)throw Error('Unapproved data route');
  const signals=[options.signal,signal].filter(Boolean);const r=await fetch(chunk?new URL(relative.split('/').at(-1),pool):candidate,{...options,signal:signals.length?AbortSignal.any(signals):undefined,redirect:'error'});
  if(!pin||!r.ok)return r;
  const reader=r.body.getReader(),blocks=[];let n=0;
  try{for(;;){const {done,value}=await reader.read();if(done)break;n+=value.byteLength;if(n>768*1024)throw Error('Edition manifest budget');blocks.push(value);}}
  finally{try{await reader.cancel()}catch{}reader.releaseLock()}
  const bytes=new Uint8Array(n);let off=0;for(const b of blocks){bytes.set(b,off);off+=b.byteLength}
  if(await sha256(bytes)!==pin)throw Error('Edition manifest digest');
  return new Response(bytes,{status:200,headers:r.headers});
 };
}
const date=x=>new Date(x).toISOString();
export async function openStatic(worldBytes,clockBytes,binding=initialBinding){
 const url=new URL(binding.url),pinnedFetch=boundFetch({...binding,url});
 const p=createPlayback({manifestUrl:url,fetcher:pinnedFetch}),gen=await p.refresh(0);
 if(!gen.frame||gen.status!=='before-coverage')throw Error('Missing verified genesis: '+gen.error);
 const manifest=gen.manifest,epoch=Date.parse(manifest.identity.epoch);
 if(gen.frame.modelMs!==epoch)throw Error('Genesis mismatch');
 for(const [bytes,digest] of [[worldBytes,manifest.identity.worldSha256],[clockBytes,manifest.identity.clockSha256]]){
  if(!(bytes instanceof Uint8Array)||await sha256(bytes)!==digest)throw Error('Metadata identity mismatch');
 }
 const sidecar=await openRollups(manifest,url,{fetcher:pinnedFetch});let current=gen.frame,rollup=await sidecar.get(current),ticket=0;
 const world=Object.freeze({epoch,sample(ms){
  if(ms===epoch)return gen.frame.s;
  if(ms===current.modelMs)return current.s;
  throw Error('Exact record not resident: '+ms);
 }});
 let comparisonReader=null;
 return {world,manifest,async exact(ms,utc){
   if(!comparisonReader){comparisonReader=createPlayback({manifestUrl:url,fetcher:pinnedFetch});}
   const r=await comparisonReader.seek(utc);
   if(r.status!=='ready'||r.frame?.modelMs!==ms||r.frame.utcMs!==utc||r.manifest?.identitySha256!==manifest.identitySha256)throw Error('Точный снимок A/B недоступен');
   return {ms,s:r.frame.s};
 },report(ms){return rollup?.modelMs===ms?rollup.interval:null;},surface(ms,i,span){return rollup?.modelMs===ms?rollup.windows[span][i]:null;},async select(utc){
  const t=++ticket,next=await p.seek(utc);
  if(['ready','before-coverage','after-coverage'].includes(next.status)&&next.frame){const r=await sidecar.get(next.frame);if(t!==ticket)return {status:'stale'};current=next.frame;rollup=r;}
  return next;
 }};
}
export function showStatus(s,target){
 const el=$('static-status');
 const frame=s.frame;
 el.textContent='Q204 · только готовые снимки · запрос '+date(target)+(frame?' · кадр '+date(frame.utcMs)+' · '+s.frameTier+(frame.utcMs>Date.now()?' · предварительный кадр будущего':''):'')+
  (s.status==='retained'||s.status==='error'?' · загрузка не удалась; оставлены прежние данные':s.status==='after-coverage'?' · покрытие закончилось, показан последний кадр':s.status==='before-coverage'?' · показан первый кадр':frame&&frame.utcMs!==target?' · ближайший опубликованный кадр':'');
}
export function degrade(id,msg){
 const el=$(id);if(!el)return;
 const head=el.querySelector(':scope > summary');
 // Preserve descendants for other modules' existing DOM lookups but disable interaction.
 for(const node of [...el.children]){if(node!==head)node.hidden=true;}
 const p=document.createElement('p');p.textContent=msg;el.append(p);el.dataset.staticUnavailable='true';
}
