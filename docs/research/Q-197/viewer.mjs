import {createPlayback} from './playback.mjs';
const $=id=>document.getElementById(id);
const fmt=(x,n)=>Number.isFinite(x)?x.toLocaleString('ru-RU',{minimumFractionDigits:n,maximumFractionDigits:n}).replace('-','−'):'—';
const mass=x=>Number.isFinite(x)?x.toLocaleString('ru-RU',{maximumSignificantDigits:9}).replace('-','−'):'—';
const stamp=x=>Number.isSafeInteger(x)?new Date(x).toISOString().replace('T',' ').replace('Z',' UTC'):'—';
const shortStamp=x=>Number.isSafeInteger(x)?new Date(x).toISOString().slice(0,16).replace('T',' ')+' UTC':'—';
const put=(id,value)=>{$(id).textContent=value};
const make=(tag,text,cls)=>{const e=document.createElement(tag);if(text!==undefined)e.textContent=text;if(cls)e.className=cls;return e};
const siteNames=['Долины Маринер','Равнина Эллада','Гора Олимп']; // Existing IX region display order, never import world.js.
const phases=[['ice','Лёд'],['liquid','Жидкость'],['vapor','Пар']];
const edition=new URLSearchParams(location.search).get('edition')==='node'?'fixture':'chrome-fixture';
const p=createPlayback({manifestUrl:new URL('../Q-196/'+edition+'/manifest.json',import.meta.url)});
let mode='live',playing=false,busy=false,timer=null,debounce=null,version=0;
function tickClock(){put('clock',stamp(Date.now()));const s=p.snapshot();put('liveBadge',mode==='live'?'СИНХРОНИЗАЦИЯ С UTC':playing?'ВОСПРОИЗВЕДЕНИЕ АРХИВА':'АРХИВНЫЙ КУРСОР');if(s.manifest){const left=s.manifest.coverage.endUtcMs-Date.now();$('clock').title=left>=0?'Есть рассчитанные будущие записи':'Текущая дата вне рассчитанного покрытия'}}
function statusText(s){
 if(s.status==='loading')return 'Загрузка проверенного снимка…';
 if(s.status==='retained')return 'Не удалось обновить · сохранён последний проверенный кадр: '+s.error;
 if(s.status==='error')return 'Нет проверенного снимка: '+s.error;
 if(s.status==='before-coverage')return 'Дата до покрытия · показан первый доступный кадр';
 if(s.status==='after-coverage')return 'Расчёт ещё не дошёл до даты · показан последний доступный кадр';
 return s.status==='ready'?'Проверенный кадр · статические данные':'Ожидание данных';
}
function renderRegions(s){
 const root=$('regions');root.replaceChildren();
 for(let i=0;i<siteNames.length;i++){
  const h=s.hydrology.sites[i],site=s.sites[i],article=make('article',undefined,'region'),title=make('h3',siteNames[i]),bar=make('div',undefined,'phasebar'),list=make('dl',undefined,'phase-list');
  const total=h.ice+h.liquid+h.vapor;
  for(const [key,label] of phases){const x=h[key],segment=make('span',undefined,key);segment.style.width=total>0?Math.max(0,Math.min(100,x/total*100))+'%':'0%';segment.title=label+': '+mass(x)+' кг/м²';bar.append(segment);list.append(make('dt',label));const dd=make('dd',mass(x));dd.dataset.raw=String(x);dd.title=String(x)+' кг/м²';list.append(dd)}
  list.append(make('dt','Влажная площадь'),make('dd',fmt(site.water*100,2)+'%'));article.append(title,bar,list);root.append(article)
 }
}
function renderNotes(notes){
 const root=$('notes');root.replaceChildren();
 for(const n of notes.slice(-10).reverse()){const card=make('article',undefined,'note');card.append(make('small','ДЕНЬ '+String(n.day+1)),make('h3',String(n.title)),make('p',String(n.text)));root.append(card)}
 if(!notes.length)root.append(make('p','Записей пока нет.'));
}
function setControls(s){
 const has=!!s.manifest;for(const id of ['range','first','last','prev','next','play','now','date'])$(id).disabled=!has;
 if(has){
  const c=s.manifest.coverage;const range=$('range');range.min=String(c.startUtcMs);range.max=String(c.endUtcMs);range.value=String(Math.max(c.startUtcMs,Math.min(c.endUtcMs,s.requestedUtcMs)));
  range.setAttribute('aria-valuetext',stamp(s.requestedUtcMs));put('start',shortStamp(c.startUtcMs));put('end',shortStamp(c.endUtcMs));
  if(document.activeElement!==$('date'))$('date').value=new Date(s.requestedUtcMs).toISOString().slice(0,19);
  $('prev').disabled=!s.frame||s.frame.utcMs<=c.startUtcMs;
  $('next').disabled=!s.frame||s.frame.utcMs>=c.endUtcMs;
 }
}
function render(s=p.snapshot()){
 if(s.status==='stale')return;document.body.dataset.status=s.status;put('status',statusText(s));setControls(s);tickClock();
 put('requested',stamp(s.requestedUtcMs));put('cache','Кэш: '+s.stats.cacheChunks+' чанка · '+fmt(s.stats.cacheRawBytes/1024,1)+' КиБ распакованных данных · '+fmt(s.stats.receivedBytes/1024,1)+' КиБ получено');
 if(!s.manifest||!s.frame)return;
 const r=s.frame,data=r.s;put('frameTime',stamp(r.utcMs));$('frameTime').dateTime=new Date(r.utcMs).toISOString();$('frameTime').dataset.modelMs=String(r.modelMs);$('frameTime').dataset.utcMs=String(r.utcMs);
 const d=r.utcMs-s.requestedUtcMs;put('delta',d===0?'Точное совпадение':'Кадр '+(d<0?'раньше ':'позже ')+fmt(Math.abs(d)/1000,3)+' с');
 put('modelDay','День '+String(data.day+1));put('tier',(s.frameTier==='recent'?'Детальный ряд':'Суточный архив')+' · '+(r.utcMs>Date.now()?'будущая дата':'прошедшая или текущая дата'));
 for(const [id,value,n] of [['temp',data.temp,2],['pressure',data.pressure,3],['oxygen',data.oxygenPct,4],['wet',data.wet*100,2],['life',data.living*100,2]]){put(id,fmt(value,n));$(id).dataset.raw=String(value)}
 put('revision','Редакция '+s.manifest.identity.historyRevision+' · '+s.manifest.identity.clockId+' · '+s.frameIdentity.slice(0,12));
 renderRegions(data);renderNotes(data.notes);document.documentElement.dataset.ready='true';
}
function setPlaying(v){playing=v;clearInterval(timer);timer=null;$('play').textContent=v?'❚❚ Пауза':'▶ Воспроизвести';
 if(v){mode='archive';timer=setInterval(async()=>{if(busy)return;const s=p.snapshot();if(!s.manifest||!s.frame||s.frame.utcMs>=s.manifest.coverage.endUtcMs){setPlaying(false);return}
  await action(()=>p.step(1));if(p.snapshot().status==='retained'||p.snapshot().status==='error')setPlaying(false)
 },400)}tickClock()}
async function action(fn){const my=++version;busy=true;const promise=fn();render();const result=await promise;if(my===version){busy=false;render(result)}return result}
function stopPlay(){if(playing)setPlaying(false);clearTimeout(debounce);debounce=null}
$('first').onclick=()=>{stopPlay();mode='archive';const s=p.snapshot();if(s.manifest)action(()=>p.seek(s.manifest.coverage.startUtcMs))};
$('last').onclick=()=>{stopPlay();mode='archive';const s=p.snapshot();if(s.manifest)action(()=>p.seek(s.manifest.coverage.endUtcMs))};
$('prev').onclick=()=>{stopPlay();mode='archive';action(()=>p.step(-1))};
$('next').onclick=()=>{stopPlay();mode='archive';action(()=>p.step(1))};
$('now').onclick=()=>{stopPlay();mode='live';action(()=>p.now())};
$('refresh').onclick=()=>{stopPlay();action(()=>p.refresh(mode==='live'?Date.now():p.snapshot().requestedUtcMs??Date.now()))};
$('play').onclick=()=>setPlaying(!playing);
$('range').addEventListener('input',()=>{stopPlay();mode='archive';const v=Number($('range').value);put('requested',stamp(v));debounce=setTimeout(()=>action(()=>p.seek(v)),80)});
$('dateForm').onsubmit=e=>{e.preventDefault();stopPlay();mode='archive';const v=Date.parse($('date').value+'Z');if(Number.isSafeInteger(v))action(()=>p.seek(v))};
setInterval(()=>{tickClock();if(!busy&&mode==='live'){const s=p.snapshot();if(s.manifest)action(()=>p.now())}},5000);
setInterval(()=>{if(!busy&&mode==='live')action(()=>p.refresh(Date.now()))},60000);
render();action(()=>p.refresh(Date.now()));
