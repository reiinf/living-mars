import {createPlayback,sha256} from './playback.mjs';
const DAY=86400000,$=id=>document.getElementById(id);
const url=new URL('./data/snapshots/manifest.json',document.baseURI);
const date=x=>new Date(x).toISOString();
export async function openStatic(worldBytes,clockBytes){
 const p=createPlayback({manifestUrl:url}),gen=await p.refresh(0);
 if(!gen.frame||gen.status!=='before-coverage')throw Error('Missing verified genesis: '+gen.error);
 const manifest=gen.manifest,epoch=Date.parse(manifest.identity.epoch);
 if(gen.frame.modelMs!==epoch)throw Error('Genesis mismatch');
 for(const [bytes,digest] of [[worldBytes,manifest.identity.worldSha256],[clockBytes,manifest.identity.clockSha256]]){
  if(!(bytes instanceof Uint8Array)||await sha256(bytes)!==digest)throw Error('Metadata identity mismatch');
 }
 let current=gen.frame;
 const world=Object.freeze({epoch,sample(ms){
  if(ms===epoch)return gen.frame.s;
  if(ms===current.modelMs)return current.s;
  throw Error('Exact record not resident: '+ms);
 }});
 return {world,manifest,async select(utc){
  const next=await p.seek(utc);
  if(['ready','before-coverage','after-coverage'].includes(next.status)&&next.frame)current=next.frame;
  return next;
 }};
}
export function showStatus(s,target){
 const el=$('static-status');
 const frame=s.frame;
 el.textContent='Q198 · только готовые снимки · запрос '+date(target)+(frame?' · кадр '+date(frame.utcMs)+' · '+s.frameTier+(frame.utcMs>Date.now()?' · предварительный кадр будущего':''):'')+
  (s.status==='retained'||s.status==='error'?' · загрузка не удалась; оставлены прежние данные':s.status==='after-coverage'?' · покрытие закончилось, показан последний кадр':s.status==='before-coverage'?' · показан первый кадр':frame&&frame.utcMs!==target?' · ближайший опубликованный кадр':'');
}
export function degrade(id,msg){
 const el=$(id);if(!el)return;
 const head=el.querySelector(':scope > summary');
 // Preserve descendants for other modules' existing DOM lookups but disable interaction.
 for(const node of [...el.children]){if(node!==head)node.hidden=true;}
 const p=document.createElement('p');p.textContent=msg;el.append(p);el.dataset.staticUnavailable='true';
}
export function staticInterval(source,clock){
 const playback=createPlayback({manifestUrl:url});const el=$('interval');let selected=null,seq=0;
 const set=(id,x)=>$(id).textContent=x;
 const hide=id=>set(id,'Не рассчитано по двум записям.');
 const f=(x,n=4)=>Number.isFinite(x)?x.toLocaleString('ru-RU',{maximumFractionDigits:n}):'—';
 async function render(){
  if(!selected||!el.open)return;
  const {ms,s}=selected,id=++seq,end=clock.firstUtc(ms),target=end-DAY;
  set('interval-status','Проверяем точную начальную запись…');$('interval-readings').hidden=true;
  const before=await playback.seek(target);if(id!==seq)return;
  if(before.status!=='ready'||before.frame?.utcMs!==target){set('interval-status','Точные данные за 24 земных часа недоступны: нет начальной записи '+date(target)+'. Без интерполяции, без расчёта на устройстве.');return;}
  const a=before.frame.s;
  $('interval-readings').hidden=false;
  set('interval-status','Два точных опубликованных кадра: только чистая разность. Потоки, экстремумы и баланс по промежуточным шагам недоступны.');
  set('interval-start',date(target));set('interval-end',date(end));set('interval-age','24 земных часа');
  set('interval-air-net','Δ давления '+f(s.pressure-a.pressure)+' мбар; Δ O₂ '+f(s.oxygenPct-a.oxygenPct,6)+' п.п.');
  set('interval-heat','Δ температуры '+f(s.temp-a.temp)+' °C');
  for(const key of ['interval-air-bal','interval-gases','interval-water-range','interval-water-flow'])hide(key);
  const i=Number($('interval-site').value),x=a.hydrology?.sites[i],y=s.hydrology?.sites[i];
  set('interval-water-net',x&&y?'Δ льда '+f(y.ice-x.ice)+'; Δ жидкости '+f(y.liquid-x.liquid)+'; Δ пара '+f(y.vapor-x.vapor)+' кг/м²':'Фазы не доступны в обоих кадрах.');
 }
 el.addEventListener('toggle',render);$('interval-site').onchange=render;
 return {sync(ms,s){if(selected?.ms===ms)return;selected={ms,s};render();}};
}
