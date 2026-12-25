import {createWorld,DAY,STAGES,SITES} from './world.js';
import {makeGlobe,MIN_ZOOM,MAX_ZOOM} from './globe.js';
import {createTimeline} from './timeline.js';
import {causeView,signed} from './causes.js';
import {OBSERVATION_FIELDS,POLAR_TARGETS,observation} from './observation.js';
import {estimateTemperature,solarTimeText,coordinateText,sunlight} from './solar.js';
const $=id=>document.getElementById(id);
const fmt=(x,n)=>x.toLocaleString('ru-RU',{minimumFractionDigits:n,maximumFractionDigits:n}).replace('-','−');
const two=x=>String(x).padStart(2,'0');
const places=[...document.querySelectorAll('.place')];
const defaultHelp='Наведите или коснитесь точки. Тяните для вращения, приближайте колесом или двумя пальцами.';
function installFullscreen(){
 const box=$('planet-observer'),btn=$('fullscreen'),path=btn.querySelector('path');let fallback=false,expanded=false,returnFocus=null;
 function sync(){
  const now=fallback||document.fullscreenElement===box;
  if(now===expanded)return;expanded=now;
  box.classList.toggle('is-expanded',fallback);document.body.classList.toggle('mars-fullscreen',fallback);
  if(now){box.setAttribute('role','dialog');box.setAttribute('aria-label','Полноэкранный глобус Марса');if(fallback)box.setAttribute('aria-modal','true');}
  else{box.removeAttribute('role');box.removeAttribute('aria-label');box.removeAttribute('aria-modal');}
  btn.setAttribute('aria-pressed',String(now));btn.setAttribute('aria-label',now?'Выйти из полноэкранного режима':'На весь экран');btn.title=now?'Выйти из полноэкранного режима (Esc)':'На весь экран';
  path.setAttribute('d',now?'M10 4v6H4m16 0h-6V4m0 16v-6h6m-16 0h6v6':'M4 10V4h6m4 0h6v6m0 4v6h-6m-4 0H4v-6');
  if(now)$('globe').focus({preventScroll:true});else{(returnFocus||btn).focus({preventScroll:true});returnFocus=null;}globe?.clearProbe();globe?.refresh();
 }
 async function exit(){
  if(fallback){fallback=false;sync();}
  else if(document.fullscreenElement===box){try{await document.exitFullscreen();}catch{}sync();}
 }
 async function enter(){
  returnFocus=document.activeElement||btn;
  if(typeof box.requestFullscreen==='function'&&document.fullscreenEnabled!==false){
   try{await box.requestFullscreen();if(document.fullscreenElement===box){sync();return;}}catch{}
  }
  fallback=true;sync();
 }
 btn.disabled=false;btn.addEventListener('click',()=>expanded?exit():enter());
 document.addEventListener('fullscreenchange',sync);
 document.addEventListener('keydown',e=>{
  if(!expanded)return;
  if(e.key==='Escape'){e.preventDefault();exit();}
  if(e.key==='Tab'&&fallback){const els=[...box.querySelectorAll('button:not(:disabled),canvas[tabindex],input:not(:disabled),select:not(:disabled)')].filter(el=>el.getClientRects().length>0);if(!els.length)return;
   if(e.shiftKey&&document.activeElement===els[0]){e.preventDefault();els.at(-1).focus();}
   else if(!e.shiftKey&&document.activeElement===els.at(-1)){e.preventDefault();els[0].focus();}}
 });
}
let world,globe,timeline,activeSite=-1,lastJournal='',causeRegion=1,lastRefresh=0;
let layer='world',environmentField='temperature',inspectRegion=0,poleFocus=null,lastView=null,lastLegend='';
let heightMapState='new',detailState='global',lastPinnedAnnouncement='';
function detailLabel(){
 const tag=$('map-detail');
 if(layer==='elevation'){tag.textContent=heightMapState==='ready'?'MOLA / ВЫСОТЫ':heightMapState==='error'?'MOLA / НЕДОСТУПНО':'MOLA / ЗАГРУЗКА';}
 else tag.textContent={global:'VIKING / ОБЗОР',loading:'РЕЛЬЕФ / ЗАГРУЗКА',ready:'MDIM 2.1 / РЕЛЬЕФ',partial:'РЕЛЬЕФ / ЧАСТИЧНО'}[detailState];
 tag.dataset.state=detailState;tag.dataset.height=heightMapState;
}
function updateSun(sun,centerTime){
 const label='СОЛ '+two(sun.sol)+' · '+solarTimeText(centerTime);
 if($('sun-clock').textContent!==label)$('sun-clock').textContent=label;
 $('sun-clock').title='Условное местное солнечное время центра диска. Подсолнечная точка: '+coordinateText(sun.lat,sun.lon)+'. Сол длится 24 ч 39 мин 35 с.';
}
function renderProbe(point){
 const box=$('probe-info'),target=$('probe-target');
 if(!point||!lastView){if(!box.hidden){box.hidden=true;box.dataset.pinned='false';target.hidden=true;}if(lastPinnedAnnouncement)$('probe-announcement').textContent='';lastPinnedAnnouncement='';return;}
 const s=lastView.s,t=estimateTemperature(s,point.lat,point.lon,point.sun);
 box.hidden=false;box.dataset.pinned=String(point.pinned);box.dataset.phase=t.phase;
 box.dataset.lat=String(point.lat);box.dataset.lon=String(point.lon);box.dataset.instant=String(point.instant);
 $('probe-coord').textContent=coordinateText(point.lat,point.lon)+(point.visible?'':' · вне кадра');
 $('probe-clear').hidden=!point.pinned;$('probe-temp').textContent='≈ '+fmt(Math.round(t.temperature),0)+' °C';
 $('probe-day').textContent={day:'Дневная сторона',night:'Ночная сторона',twilight:'Сумерки'}[t.phase];
 $('probe-local').textContent='Местное время сола '+solarTimeText(t.localTime);
 $('probe-height').textContent=Number.isFinite(point.height)?'Высота MOLA ≈ '+(point.height>0?'+':'')+fmt(point.height/1000,1)+' км':point.heightStatus==='error'?'Высота недоступна':'Загрузка высот MOLA…';
 $('probe-basis').textContent='Средняя '+fmt(s.temp,1)+'°; широта '+signed(t.latitudePart,1)+'°; свет '+signed(t.lightPart,1)+'°.';
 let nearest=-1,dist=2.5;
 for(let i=0;i<SITES.length;i++){const a=Math.acos(sunlight(point.lat,point.lon,SITES[i]))*180/Math.PI;if(a<dist){dist=a;nearest=i;}}
 if(nearest>=0){const r=observation(s,nearest);$('probe-near').textContent='Рядом точка «'+r.name+'»: T шага '+r.temperatureText+', вода '+r.waterText+', жизнь '+r.lifeText+'.';}
 else $('probe-near').textContent='Вне расчётных точек: вода и жизнь не определены.';
 const scope=$('scope'),w=scope.clientWidth,h=scope.clientHeight,pw=box.offsetWidth,ph=box.offsetHeight,clamp=(n,a,b)=>Math.max(a,Math.min(n,b));
 const left=point.visible?clamp(point.x+15+pw>w-6?point.x-pw-15:point.x+15,5,Math.max(5,w-pw-5)):6;
 const top=point.visible?clamp(point.y+13+ph>h-6?point.y-ph-13:point.y+13,32,Math.max(5,h-ph-5)):32;
 box.style.left=left+'px';box.style.top=top+'px';
 target.hidden=!point.visible;target.classList.toggle('pinned',point.pinned);target.style.left=point.x+'px';target.style.top=point.y+'px';
 const announcement=point.pinned?coordinateText(point.lat,point.lon):'';
 if(announcement&&announcement!==lastPinnedAnnouncement)$('probe-announcement').textContent='Закреплена точка '+announcement+', температура около '+Math.round(t.temperature)+' градусов. '+$('probe-local').textContent;
 lastPinnedAnnouncement=announcement;
}

const modelPoints=[...document.querySelectorAll('.model-point')],layerButtons=[...document.querySelectorAll('#layer-switch button')];
function renderLegend(){
 if(lastLegend===environmentField)return;lastLegend=environmentField;
 const frag=document.createDocumentFragment(),definition=OBSERVATION_FIELDS[environmentField];
 for(const item of definition.legend){const span=document.createElement('span'),dot=document.createElement('i');span.className='legend-item';span.dataset.tone=item.tone;dot.setAttribute('aria-hidden','true');span.append(dot,document.createTextNode(item.label));frag.append(span);}
 $('layer-legend').replaceChildren(frag);
 $('layer-description').textContent=definition.note+' Только три точки наблюдения, не глобальная карта.';
}
function renderObservation(s,v){
 lastView={s,v};if(layer!=='environment')return;
 renderLegend();$('layer-moment').textContent='ДЕНЬ '+two(v.day+1)+' · '+(v.mode==='live'?'СЕЙЧАС':'АРХИВ')+' · 3 РАЙОНА';
 for(const [i,point] of modelPoints.entries()){
  const info=observation(s,i,environmentField);point.dataset.tone=info.tone;point.querySelector('.point-val').textContent=info.valueText;
  const label=info.name+': '+OBSERVATION_FIELDS[environmentField].label+' '+info.valueText;
  point.setAttribute('aria-label',label);point.title=label;point.setAttribute('aria-pressed',String(i===inspectRegion));
 }
 const info=observation(s,inspectRegion,environmentField);
 $('inspect-region').value=String(inspectRegion);$('inspect-name').textContent=info.name;
 $('inspect-temp').textContent='T '+info.temperatureText;$('inspect-water').textContent='Вода '+info.waterText;$('inspect-life').textContent='Жизнь '+info.lifeText;
 $('inspect-cause').textContent=environmentField==='temperature'?'Расчётный шаг: '+info.temperatureText+'; '+info.waterCause:
  environmentField==='water'?'Вода '+signed(info.waterRate)+' п.п./сут. '+info.waterCause:
  'Живой покров '+signed(info.lifeRate)+' п.п./сут. '+info.lifeCause;
}
function placeModelPoints(points){
 if(layer!=='environment')return;const w=$('scope').clientWidth;
 points.forEach((p,i)=>{const el=modelPoints[i];el.hidden=!p.visible;el.style.left=p.x+'px';el.style.top=p.y+'px';el.dataset.align=p.x>w*.67?'left':'right';});
}
function clearPole(){
 poleFocus=null;for(const id of ['pole-north','pole-south'])$(id).setAttribute('aria-pressed','false');
 $('pole-note').hidden=true;
}
function selectSite(i,scroll=false){
 if(!SITES[i])return;activeSite=i;causeRegion=inspectRegion=i;$('cause-region').value=String(i);$('inspect-region').value=String(i);
 clearPole();places.forEach((q,j)=>q.setAttribute('aria-pressed',String(j===i)));$('region-detail').hidden=false;showState();
 $('globe-help').textContent=SITES[i].description;globe.focus(i);
 if(scroll)$('viewport').scrollIntoView({block:'center',behavior:matchMedia('(prefers-reduced-motion: reduce)').matches?'instant':'smooth'});
}
function selectLayer(next){
 if(!['world','elevation','environment'].includes(next)||!globe)return;layer=next;
 for(const b of layerButtons)b.setAttribute('aria-pressed',String(b.dataset.layer===layer));
 $('height-tools').hidden=layer!=='elevation';$('environment-tools').hidden=layer!=='environment';$('model-points').hidden=layer!=='environment';
 if(layer==='environment'&&activeSite>=0)inspectRegion=activeSite;
 globe.setLayer(layer);detailLabel();if(lastView)renderObservation(lastView.s,lastView.v);globe.refresh();
}
function installObservation(){
 for(const button of layerButtons){button.disabled=false;button.onclick=()=>selectLayer(button.dataset.layer);}
 $('environment-field').disabled=false;$('environment-field').onchange=e=>{environmentField=e.target.value;if(lastView)renderObservation(lastView.s,lastView.v);};
 $('inspect-region').disabled=false;$('inspect-region').value=String(inspectRegion);$('inspect-region').onchange=e=>selectSite(Number(e.target.value));
 modelPoints.forEach((b,i)=>{b.disabled=false;b.onclick=()=>selectSite(i);});
 for(const key of ['north','south']){
  const b=$('pole-'+key);b.disabled=false;b.onclick=()=>{
   activeSite=-1;places.forEach(p=>p.setAttribute('aria-pressed','false'));$('region-detail').hidden=true;
   clearPole();poleFocus=key;b.setAttribute('aria-pressed','true');$('pole-note').hidden=false;
   $('pole-note').textContent=POLAR_TARGETS[key].name+' — географический ориентир. Высота статична; запасы и таяние льда в этой версии не рассчитываются.';
   $('globe-help').textContent=defaultHelp;globe.focusAt(POLAR_TARGETS[key],1.7);
  };
 }
}

const stampFormat=new Intl.DateTimeFormat('ru-RU',{day:'2-digit',month:'2-digit',year:'numeric',hour:'2-digit',minute:'2-digit',timeZone:'UTC'});
function timestamp(ms){return stampFormat.format(ms)+' UTC';}
function clock(age){const sec=Math.min(86399,Math.max(0,Math.floor((age-Math.floor(age))*86400)));
 return two(Math.floor(sec/3600))+':'+two(Math.floor(sec/60)%60)+':'+two(sec%60);}
function timelineView(v){
 const archive=v.mode!=='live',range=$('archive-range'),maxSec=Math.max(0,Math.floor(v.total/1000));
 range.max=String(maxSec);range.value=String(Math.min(maxSec,Math.floor(v.age/1000)));range.setAttribute('aria-valuetext','День '+two(v.day+1)+' · '+timestamp(v.ms));
 range.disabled=maxSec===0;
 $('archive-time').textContent='ДЕНЬ '+two(v.day+1)+' · '+timestamp(v.ms);
 $('archive-age').textContent=v.total>=DAY?'ДЕНЬ '+two(v.lastDay+1):'СЕЙЧАС';
 const input=$('archive-day');input.max=String(v.lastDay+1);if(document.activeElement!==input)input.value=String(v.day+1);
 $('archive-prev').disabled=v.age<=0;$('archive-next').disabled=v.age>=v.total-1;
 $('archive-now').disabled=!archive;$('archive-play').disabled=v.total<=1;
 $('archive-play-text').textContent=v.playing?'Ⅱ Пауза':'▶ История';
 $('archive-play').setAttribute('aria-label',v.playing?'Пауза таймлапса':'Воспроизвести историю');
 $('archive-dot').classList.toggle('archive',archive);$('timeline').dataset.archive=String(archive);
 $('mode-label').dataset.archive=String(archive);
 $('origin').setAttribute('aria-pressed',String(archive&&v.age===0));$('live').setAttribute('aria-pressed',String(!archive));
}
function showState(v=timeline.view(Date.now(),performance.now())){
 timelineView(v);const s=world.sample(v.ms),stage=STAGES[s.stage],archive=v.mode!=='live';lastRefresh=performance.now();
 $('stage-title').textContent=stage.name;$('stage-description').textContent=s.stage===0&&s.geology?(s.geology.gas===0&&s.geology.heat===0?'Глубинные запасы исчерпаны. Заметный живой покров утрачен или не сформировался.':'Заметного живого покрова пока нет. Изменения зависят от остатка глубинных запасов.'):stage.subtitle;$('chapter-index').textContent=stage.code;
 $('epoch-label').textContent=archive?'ЭПОХА НА СНИМКЕ':'ТЕКУЩАЯ ЭПОХА';
 $('temperature').textContent=fmt(s.temp,2);$('pressure').textContent=fmt(s.pressure,3);$('water').textContent=fmt(100*s.wet,2);$('life').textContent=fmt(100*s.living,2);$('oxygen').textContent=fmt(s.oxygenPct,4);
 $('temperature-delta').textContent=signed(s.daily.temperature)+' °C/сут';$('pressure-delta').textContent=signed(s.daily.pressure)+' мбар/сут';
 $('water-delta').textContent=signed(s.daily.waterPp)+' п.п./сут';$('life-delta').textContent=signed(s.daily.lifePp)+' п.п./сут';$('oxygen-delta').textContent=signed(s.daily.oxygenPct,6)+' п.п./сут';
 $('mini-temp').textContent=fmt(s.temp,2)+' °C';$('mini-pressure').textContent=fmt(s.pressure,3)+' мбар';$('mini-water').textContent='Вода '+fmt(100*s.wet,2)+'%';$('mini-life').textContent='Жизнь '+fmt(100*s.living,2)+'%';$('mini-oxygen').textContent='O₂ '+fmt(s.oxygenPct,4)+'%';
 $('day-label').textContent='ДЕНЬ '+two(1+s.day);$('mode-label').textContent=archive?'АРХИВ':'СЕЙЧАС';
 $('clock').textContent=clock(s.age);globe?.update(s.sites);
 causeView(s,causeRegion);renderObservation(s,v);globe?.setInstant(v.ms);
 const key=s.notes.map(n=>n.key).join('|');if(key!==lastJournal){
   const fragment=document.createDocumentFragment();
   for(const e of [...s.notes].reverse()){
     const li=document.createElement('li'),date=document.createElement('time'),title=document.createElement('h3'),p=document.createElement('p');
     const when=world.epoch+e.day*DAY;date.dateTime=new Date(when).toISOString();date.textContent='ДЕНЬ '+two(e.day+1)+'   /   '+timestamp(when);
     title.textContent=e.title;p.textContent=e.text;li.append(date,title,p);fragment.append(li);
   }$('entries').replaceChildren(fragment);lastJournal=key;
 }
 if(activeSite>=0){const site=SITES[activeSite],v=s.sites[activeSite];$('region-detail').textContent=site.description+' Местная вода: '+fmt(100*v.water,2)+'%. Живой покров: '+fmt(100*v.life,2)+'%.';}
 return s;
}
function installTimeline(){
 const update=action=>{action(Date.now(),performance.now());showState();};
 for(const id of ['origin','live','archive-play','archive-speed','archive-day','cause-region'])$(id).disabled=false;
 $('origin').onclick=()=>update(now=>timeline.seek(world.epoch,now));
 $('live').onclick=$('archive-now').onclick=()=>update(now=>timeline.live(now));
 $('archive-range').oninput=e=>update(now=>timeline.seek(world.epoch+Number(e.target.value)*1000,now));
 $('archive-prev').onclick=()=>update((now,p)=>timeline.stepDay(-1,now,p));
 $('archive-next').onclick=()=>update((now,p)=>timeline.stepDay(1,now,p));
 $('archive-play').onclick=()=>update((now,p)=>{if(timeline.view(now,p).playing)timeline.pause(now,p);else timeline.play(now,p);});
 $('archive-speed').onchange=e=>update((now,p)=>timeline.setSpeed(Number(e.target.value),now,p));
 const input=$('archive-day');
 const jump=()=>{const n=Number(input.value);if(!Number.isFinite(n)||n<1){input.value=String(timeline.view(Date.now(),performance.now()).day+1);return;}update(now=>timeline.jumpDay(n-1,now));input.value=String(timeline.view(Date.now(),performance.now()).day+1);};
 input.onchange=jump;input.onkeydown=e=>{if(e.key==='Enter'){e.preventDefault();jump();}};
 $('cause-region').onchange=e=>{causeRegion=Number(e.target.value);showState();};
}
async function main(){
 const r=await fetch('./data/world.json',{cache:'no-cache'});if(!r.ok)throw Error('Не удалось получить историю мира');
 world=createWorld(await r.json());timeline=createTimeline(world.epoch);$('epoch').textContent=timestamp(world.epoch);$('epoch').dateTime=new Date(world.epoch).toISOString();
 installTimeline();const s=showState();let wasPlaying=false;
 window.setInterval(()=>{if(document.hidden)return;const perf=performance.now(),v=timeline.view(Date.now(),perf);
  if(v.playing||wasPlaying||perf-lastRefresh>=1000)showState(v);wasPlaying=v.playing;
 },100);
 document.addEventListener('visibilitychange',()=>{if(document.hidden)timeline.pause(Date.now(),performance.now());else showState();});
 try{
   globe=await makeGlobe({canvas:$('globe'),marker:$('marker'),coord:$('coord'),name:$('marker-name'),initialSites:s.sites,epoch:world.epoch,instant:lastView.v.ms,
    onRotation:on=>{$('rotate').setAttribute('aria-pressed',String(on));$('rotate-icon').textContent=on?'Ⅱ':'▷';$('rotate-text').textContent=on?'Пауза':'Вращать';$('rotate').title=on?'Остановить вращение':'Продолжить вращение';},
    onZoom:z=>{$('zoom').textContent=Math.round(z*100)+'%';$('minus').disabled=z<=MIN_ZOOM+.001;$('plus').disabled=z>=MAX_ZOOM-.001;},
    onDetail:state=>{detailState=state;detailLabel();},onPoints:placeModelPoints,onSun:updateSun,onProbe:renderProbe,
    onHeight:state=>{heightMapState=state;$('height-status').textContent=state==='ready'?'MOLA · СЕТКА 0,5°':state==='error'?'MOLA · ДАННЫЕ НЕДОСТУПНЫ':'MOLA · ЗАГРУЗКА';detailLabel();}});
   const clear=()=>{activeSite=-1;clearPole();places.forEach(p=>p.setAttribute('aria-pressed','false'));$('region-detail').hidden=true;$('globe-help').textContent=defaultHelp;};
   $('globe').addEventListener('atlas-drag',clear);
   places.forEach((b,i)=>{b.disabled=false;b.setAttribute('aria-pressed','false');b.onclick=()=>selectSite(i,true);});
   installObservation();$('probe-clear').onclick=()=>globe.clearProbe();
   $('minus').onclick=()=>globe.zoom(-1);$('plus').onclick=()=>globe.zoom(1);$('rotate').disabled=false;$('rotate').onclick=()=>globe.spin();
   $('reset').disabled=false;$('reset').onclick=()=>{clear();globe.reset();};installFullscreen();document.documentElement.dataset.ready='true';
 }catch(e){fallback('Глобус не удалось отрисовать. Телеметрия и журнал доступны.');document.documentElement.dataset.ready='limited';}
}
function fallback(msg){const p=$('globe-help');p.classList.add('error');p.replaceChildren(document.createTextNode(msg+' '));const a=document.createElement('a');a.href='./assets/mars-viking.jpg';a.textContent='Открыть карту Viking';p.append(a);}
main().catch(()=>{fallback('Не удалось загрузить модель. Обновите страницу.');$('mode-label').textContent='НЕТ ДАННЫХ';});

