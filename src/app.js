import {createWorld,DAY,STAGES,SITES} from './world.js';
import {makeGlobe,MIN_ZOOM,MAX_ZOOM} from './globe.js';
const $=id=>document.getElementById(id);
const fmt=(x,n)=>x.toLocaleString('ru-RU',{minimumFractionDigits:n,maximumFractionDigits:n}).replace('-','−');
const two=x=>String(x).padStart(2,'0');
const places=[...document.querySelectorAll('.place')];
const defaultHelp='Тяните планету для осмотра, приближайте колесом, кнопками или двумя пальцами.';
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
  if(now)$('globe').focus({preventScroll:true});else{(returnFocus||btn).focus({preventScroll:true});returnFocus=null;}globe?.refresh();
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
  if(e.key==='Tab'&&fallback){const els=[...box.querySelectorAll('button:not(:disabled),canvas[tabindex]')];if(!els.length)return;
   if(e.shiftKey&&document.activeElement===els[0]){e.preventDefault();els.at(-1).focus();}
   else if(!e.shiftKey&&document.activeElement===els.at(-1)){e.preventDefault();els[0].focus();}}
 });
}
let world,globe,historyMode=false,activeSite=-1,lastJournal='';
function timestamp(ms){return new Intl.DateTimeFormat('ru-RU',{day:'2-digit',month:'2-digit',year:'numeric',hour:'2-digit',minute:'2-digit',timeZone:'UTC'}).format(ms)+' UTC';}
function showState(){
 const now=historyMode?world.epoch:Date.now(),s=world.sample(now),stage=STAGES[s.stage];
 $('stage-title').textContent=stage.name;$('stage-description').textContent=stage.subtitle;$('chapter-index').textContent=stage.code;
 $('temperature').textContent=fmt(s.temp,1);$('pressure').textContent=fmt(s.pressure,2);$('water').textContent=fmt(100*s.wet,1);$('life').textContent=fmt(100*s.living,1);
 $('day-label').textContent='ДЕНЬ '+two(1+s.day);$('mode-label').textContent=historyMode?'АРХИВ':'СЕЙЧАС';
 const sec=Math.floor((s.age-s.day)*86400);
 $('clock').textContent=two(Math.floor(sec/3600))+':'+two(Math.floor(sec/60)%60)+':'+two(sec%60);
 $('origin').setAttribute('aria-pressed',String(historyMode));$('live').setAttribute('aria-pressed',String(!historyMode));globe?.update(s.sites);
 const key=s.notes.map(n=>n.key).join('|');if(key!==lastJournal){
   const fragment=document.createDocumentFragment();
   for(const e of [...s.notes].reverse()){
     const li=document.createElement('li'),date=document.createElement('time'),title=document.createElement('h3'),p=document.createElement('p');
     const when=world.epoch+e.day*DAY;date.dateTime=new Date(when).toISOString();date.textContent='ДЕНЬ '+two(e.day+1)+'   /   '+timestamp(when);
     title.textContent=e.title;p.textContent=e.text;li.append(date,title,p);fragment.append(li);
   }$('entries').replaceChildren(fragment);lastJournal=key;
 }
 if(activeSite>=0){const site=SITES[activeSite],v=s.sites[activeSite];$('region-detail').textContent=site.description+' Местная вода: '+fmt(100*v.water,1)+'%. Живой покров: '+fmt(100*v.life,1)+'%.';}
 return s;
}
async function main(){
 const r=await fetch('./data/world.json',{cache:'no-cache'});if(!r.ok)throw Error('Не удалось получить историю мира');
 world=createWorld(await r.json());$('epoch').textContent=timestamp(world.epoch);$('epoch').dateTime=new Date(world.epoch).toISOString();
 const s=showState();for(const id of ['origin','live']){$(id).disabled=false;$(id).onclick=()=>{historyMode=id==='origin';showState();};}
 window.setInterval(()=>{if(!document.hidden&&!historyMode)showState();},1000);
 document.addEventListener('visibilitychange',()=>{if(!document.hidden)showState();});
 try{
   globe=await makeGlobe({canvas:$('globe'),marker:$('marker'),coord:$('coord'),name:$('marker-name'),initialSites:s.sites,
    onRotation:on=>{$('rotate').setAttribute('aria-pressed',String(on));$('rotate-icon').textContent=on?'Ⅱ':'▷';$('rotate-text').textContent=on?'Пауза':'Вращать';$('rotate').title=on?'Остановить вращение':'Продолжить вращение';},
    onZoom:z=>{$('zoom').textContent=Math.round(z*100)+'%';$('minus').disabled=z<=MIN_ZOOM+.001;$('plus').disabled=z>=MAX_ZOOM-.001;},
    onDetail:state=>{$('map-detail').textContent={global:'VIKING / ОБЗОР',loading:'РЕЛЬЕФ / ЗАГРУЗКА',ready:'MDIM 2.1 / РЕЛЬЕФ',partial:'РЕЛЬЕФ / ЧАСТИЧНО'}[state];$('map-detail').dataset.state=state;}});
   const clear=()=>{activeSite=-1;places.forEach(p=>p.setAttribute('aria-pressed','false'));$('region-detail').hidden=true;$('globe-help').textContent=defaultHelp;};
   $('globe').addEventListener('atlas-drag',clear);
   places.forEach((b,i)=>{b.disabled=false;b.setAttribute('aria-pressed','false');b.onclick=()=>{
     activeSite=i;places.forEach((q,j)=>q.setAttribute('aria-pressed',String(j===i)));$('region-detail').hidden=false;showState();
     $('globe-help').textContent=SITES[i].description;globe.focus(i);
     $('viewport').scrollIntoView({block:'center',behavior:matchMedia('(prefers-reduced-motion: reduce)').matches?'instant':'smooth'});
   };});
   $('minus').onclick=()=>globe.zoom(-1);$('plus').onclick=()=>globe.zoom(1);$('rotate').disabled=false;$('rotate').onclick=()=>globe.spin();
   $('reset').disabled=false;$('reset').onclick=()=>{clear();globe.reset();};installFullscreen();document.documentElement.dataset.ready='true';
 }catch(e){fallback('Глобус не удалось отрисовать. Телеметрия и журнал доступны.');document.documentElement.dataset.ready='limited';}
}
function fallback(msg){const p=$('globe-help');p.classList.add('error');p.replaceChildren(document.createTextNode(msg+' '));const a=document.createElement('a');a.href='./assets/mars-viking.jpg';a.textContent='Открыть карту Viking';p.append(a);}
main().catch(()=>{fallback('Не удалось загрузить модель. Обновите страницу.');$('mode-label').textContent='НЕТ ДАННЫХ';});

