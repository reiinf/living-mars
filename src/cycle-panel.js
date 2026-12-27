// A separate read-only observer. No world/timeline object enters this module.
import {cycleSample,archiveLabel} from './cycles/input.js';
import {polarFrostDiagnostic} from './cycles/polar.js';
const $=id=>document.getElementById(id);
const put=(id,t)=>{const el=$(id);if(el.textContent!==t)el.textContent=t;};
const nf=(n,max=2)=>Number.isFinite(n)?Number(n).toLocaleString('ru-RU',{useGrouping:false,maximumFractionDigits:max}).replace('-','−'):'—';
const mfmt=n=>n.toLocaleString('ru-RU',{useGrouping:false,maximumSignificantDigits:4});
const instantMass=n=>!Number.isFinite(n)||n<0?'—':n===0?'0 г':n>=1?mfmt(n)+' кг':n>=.001?mfmt(n*1e3)+' г':n>=.000000001?mfmt(n*1e6)+' мг':'<0,001 мг';
const extent=(min,max)=>nf(min-273.15,0)+'…'+nf(max-273.15,0)+' °C';
const pair=(node,a,b)=>{const row=document.createElement('div'),dt=document.createElement('dt'),dd=document.createElement('dd');dt.textContent=a;dd.textContent=b;row.append(dt,dd);node.append(row);return row;};
const same=(a,b)=>a&&b&&a.ms===b.ms&&a.region===b.region&&a.days===b.days;
const direction={mixed:'порог внутри диапазона','all-warm':'теплее порога','all-cold':'холоднее порога'};
export function installCyclePanel(sites){
 const panel=$('cycles'),out=$('cycle-result'),run=$('cycle-run'),region=$('cycle-region'),duration=$('cycle-duration'),cache=new Map();
 let frame=null,lastKey=null,lastRendered=null,worker=null,seq=0,pending=null,runs=0,timer=null;
 const request=()=>frame?{ms:frame.v.ms,region:Number(region.value),days:Number(duration.value),mode:frame.v.mode}:null;
 const setStatus=(state,msg)=>{panel.dataset.state=state;put('cycle-state',msg);};
 function cancel(){seq++;worker?.terminate();worker=null;pending=null;clearTimeout(timer);timer=null;}
 function reset(msg){cancel();out.hidden=true;setStatus('ready',msg);}
 function facts(){
  if(!frame)return;
  const r=request(),f=cycleSample(frame.s,r.region),p=polarFrostDiagnostic(f.polar),h=f.water;
  panel.dataset.selectedMs=String(r.ms);
  put('cycle-frame',(r.mode==='live'?'Сейчас':'Архив')+' · '+archiveLabel(frame.s.age));
  put('cycle-pressure',Number.isFinite(p.pCO2Mbar)?nf(p.pCO2Mbar,3)+' мбар':'не оценено');
  put('cycle-frost',p.frostK==null?'не оценён':nf(p.frostK-273.15,1)+' °C');
  const vals=p.bands.filter(b=>b.id.endsWith('75-90'));
  const bandKey=vals.map(b=>b.id+extent(b.minK,b.maxK)+b.relation+nf(b.minK,1)+nf(b.maxK,1)).join(':')+nf(p.frostK,1);
  if(bandKey!==lastRendered){const frag=document.createDocumentFragment(),all=[p.frostK,...vals.flatMap(b=>[b.minK,b.maxK])];
   const lo=Math.min(...all)-3,hi=Math.max(...all)+3,pos=k=>100*(k-lo)/(hi-lo)+'%';
   for(const b of vals){const row=pair(frag,b.hemisphere==='north'?'Север · 75–90°':'Юг · 75–90°',extent(b.minK,b.maxK)+' · '+direction[b.relation]);
    const track=document.createElement('span');track.className='cycle-track';track.dataset.range=b.relation;track.setAttribute('aria-hidden','true');
    track.style.setProperty('--from',pos(b.minK));track.style.setProperty('--to',pos(b.maxK));track.style.setProperty('--frost',pos(p.frostK));row.append(track);}
   $('cycle-bands').replaceChildren(frag);$('cycle-key').hidden=!vals.length;lastRendered=bandKey;}
  put('cycle-polar-note',p.status==='ok'?'Диапазон показывает, до какой температуры могла бы дойти сухая поверхность, если освещение выбранного дня сохранится. Это не измерение и не температура самого льда. Масса шапок не вычисляется, воздух мира не меняется.':
   p.status==='threshold-only'?'Порог известен, но для этого снимка диапазон условий на полюсах не рассчитан. Запас сухого льда неизвестен.':'Для этого снимка нет подходящего парциального давления CO₂. Неизвестный порог не означает отсутствия инея.');
  for(const k of ['ice','liquid','vapor'])put('cycle-'+k,h?instantMass(h[k]):'не оценено');
  put('cycle-boundary',h?'Температура воздуха '+nf(h.t,1)+' °C · местное давление '+nf(h.p,2)+' мбар. Это колонка, не весь район.':'Для этого снимка фазовые запасы и граничные условия неизвестны.');
  run.disabled=!h;return f;
 }
 function row(frag,id,label,a,b){
  const tr=document.createElement('tr');tr.dataset.measure=id;
  const th=document.createElement('th');th.scope='row';th.textContent=label;tr.append(th);
  for(const v of [a,b]){const td=document.createElement('td');td.textContent=instantMass(v);tr.append(td);}
  frag.append(tr);
 }
 function finish(r,data){
  if(!panel.open||!frame||r.region!==Number(region.value)||r.days!==Number(duration.value)||r.mode!==frame.v.mode||r.mode!=='live'&&r.ms!==frame.v.ms)return;
  pending=null;out.hidden=false;out.dataset.baseMs=String(r.ms);out.dataset.region=String(r.region);out.dataset.days=String(r.days);
  const a=data.withWind,b=data.withoutWind,z=document.createDocumentFragment();
  row(z,'ns','Пар: с севера на юг',a.toSouthKg,b.toSouthKg);row(z,'sn','Пар: с юга на север',a.toNorthKg,b.toNorthKg);
  row(z,'north-ice','Лёд в конце · северный склон',a.retainedIceKg[0],b.retainedIceKg[0]);
  row(z,'south-ice','Лёд в конце · южный склон',a.retainedIceKg[1],b.retainedIceKg[1]);
  const total=(x,k)=>x.closing[0][k]+x.closing[1][k];
  row(z,'liquid','Жидкость в конце · оба склона',total(a,'liquidKg'),total(b,'liquidKg'));
  row(z,'vapor','Пар в конце · оба склона',total(a,'vaporKg'),total(b,'vaporKg'));
  row(z,'all','Вся H₂O в конце',a.totalClosingKg,b.totalClosingKg);$('cycle-numbers').replaceChildren(z);
  put('cycle-base',sites[r.region].name+' · от снимка «'+archiveLabel(data.archivedAge)+'» · '+nf(data.durationEarthDays,0)+' сут.');
  put('cycle-held','На старте в обеих ветвях '+instantMass(data.startingWaterKg)+' воды. Воздух '+nf(data.heldTempC,1)+' °C; давление '+nf(data.heldLocalPressureMbar,2)+' мбар удержаны постоянными.');
  const net=a.netToSouthKg;
  put('cycle-takeaway',(net===0?'Итогового переноса нет.':'За весь опыт перевес '+(net>0?'к южному':'к северному')+' склону: '+instantMass(Math.abs(net))+'.')+' Вода может пересекать границу не один раз: оборот не равен новому запасу.');
  setStatus('done',r.mode==='live'?'Опыт зафиксирован в указанном снимке. Кнопка возьмёт новые показания.':'Результат относится к выбранному архивному снимку, не к будущему мира.');
 }
 function calculate(){
  const r=request();if(!r||!panel.open)return;
  const f=cycleSample(frame.s,r.region);if(!f.water){reset('Не рассчитано: нет фазовых запасов выбранного снимка.');return;}
  if(same(pending,r))return;
  cancel();pending=r;out.hidden=true;
  const key=[r.ms,r.region,r.days].join('|');
  if(cache.has(key)){finish(r,cache.get(key));return;}
  setStatus('running','Считаю два варианта от одного и того же снимка…');
  const id=++seq,site={id:sites[r.region].id,lat:sites[r.region].lat};
  function failed(){if(id!==seq)return;cancel();out.hidden=true;setStatus('error','Не рассчитано для этого снимка. Архив мира не изменён.');}
  try{
   worker=new Worker(new URL('./cycles/worker.js',import.meta.url),{type:'module',name:'living-mars-cycle'});
   panel.dataset.runs=String(++runs);
   worker.onerror=failed;
   worker.onmessage=e=>{if(id!==seq||e.data?.id!==id)return;if(e.data.error||!e.data.result){failed();return;}
    worker.terminate();worker=null;cache.set(key,e.data.result);if(cache.size>8)cache.delete(cache.keys().next().value);finish(r,e.data.result);};
   worker.postMessage({id,site,snapshot:f.water,days:r.days});
  }catch{failed();}
 }
 function choose(){if(!frame||!panel.open)return;lastKey=request();facts();calculate();}
 region.onchange=choose;duration.onchange=choose;run.onclick=calculate;
 function sync(s,v){
  const previous=frame;frame={s,v};if(!panel.open)return;
  const r=request();if(lastKey&&same(lastKey,r)&&lastKey.mode===r.mode)return;
  lastKey=r;facts();
  if(previous&&(v.mode!==previous.v.mode||v.mode!=='live'&&v.ms!==previous.v.ms)){
   reset(v.playing?'Показания следуют за архивом. Остановите его для опыта.':'Начальный снимок изменился. Можно рассчитать новый опыт.');
   // Short horizons may follow a SETTLED archive selection. A 687-day run starts
   // only on explicit duration change or button press, never on a clock tick.
   if(!v.playing&&v.mode!=='live'&&r.days<=30&&!run.disabled)timer=setTimeout(calculate,300);
  }
  if(run.disabled&&(!out.hidden||pending))reset('Не рассчитано: нет запасов для этого снимка.');
 }

 panel.addEventListener('toggle',()=>{
  if(!panel.open){cancel();out.hidden=true;lastKey=null;panel.dataset.state='closed';return;}
  lastKey=request();facts();reset('Нажмите «Рассчитать», чтобы сравнить одинаковый запас воды.');
  if(frame&&!frame.v.playing&&!run.disabled&&Number(duration.value)<=30)calculate();
 });
 function anchor(){if(location.hash==='#cycles'){panel.open=true;}}
 $('cycle-shortcut').addEventListener('click',()=>{panel.open=true;});addEventListener('hashchange',anchor);anchor();
 return {sync};
}
