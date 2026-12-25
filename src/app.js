import {createWorld,DAY,STAGES,SITES} from './world.js';
import {makeGlobe} from './globe.js';
const $=id=>document.getElementById(id);
const fmt=(x,n)=>x.toLocaleString('ru-RU',{minimumFractionDigits:n,maximumFractionDigits:n}).replace('-','−');
const two=x=>String(x).padStart(2,'0');
const places=[...document.querySelectorAll('.place')];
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
    onZoom:z=>{$('zoom').textContent=Math.round(z*100)+'%';$('minus').disabled=z<=.781;$('plus').disabled=z>=1.579;}});
   const clear=()=>{activeSite=-1;places.forEach(p=>p.setAttribute('aria-pressed','false'));$('region-detail').hidden=true;$('globe-help').textContent='Поверните планету указателем или выберите район ниже.';};
   $('globe').addEventListener('atlas-drag',clear);
   places.forEach((b,i)=>{b.disabled=false;b.setAttribute('aria-pressed','false');b.onclick=()=>{
     activeSite=i;places.forEach((q,j)=>q.setAttribute('aria-pressed',String(j===i)));$('region-detail').hidden=false;showState();
     $('globe-help').textContent=SITES[i].description;globe.focus(i);
     $('viewport').scrollIntoView({block:'center',behavior:matchMedia('(prefers-reduced-motion: reduce)').matches?'instant':'smooth'});
   };});
   $('minus').onclick=()=>globe.zoom(-.13);$('plus').onclick=()=>globe.zoom(.13);$('rotate').disabled=false;$('rotate').onclick=()=>globe.spin();
   $('reset').disabled=false;$('reset').onclick=()=>{clear();globe.reset();};document.documentElement.dataset.ready='true';
 }catch(e){fallback('Глобус не удалось отрисовать. Телеметрия и журнал доступны.');document.documentElement.dataset.ready='limited';}
}
function fallback(msg){const p=$('globe-help');p.classList.add('error');p.replaceChildren(document.createTextNode(msg+' '));const a=document.createElement('a');a.href='./assets/mars-viking.jpg';a.textContent='Открыть карту Viking';p.append(a);}
main().catch(()=>{fallback('Не удалось загрузить модель. Обновите страницу.');$('mode-label').textContent='НЕТ ДАННЫХ';});

