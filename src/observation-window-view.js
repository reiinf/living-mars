import {DAY} from './world.js';
import {createIntervalObserver} from './observation-window.js';
import {MAX_MODEL_AGE_MS} from './observation-clock.js';

const gasNames={co2:'CO₂',n2:'N₂',ar:'Ar',o2:'O₂',co:'CO',other:'прочие'};
const labels={melt:'таяние',freeze:'замерзание',sublimation:'сублимация',deposition:'осаждение инея',evaporation:'испарение',condensation:'конденсация'};
const nf=new Intl.NumberFormat('ru-RU',{maximumSignificantDigits:3,useGrouping:false});
const hour=new Intl.NumberFormat('ru-RU',{maximumFractionDigits:2,useGrouping:false});
const dt=new Intl.DateTimeFormat('ru-RU',{timeZone:'UTC',day:'2-digit',month:'2-digit',year:'numeric',hour:'2-digit',minute:'2-digit',second:'2-digit'});
const number=(n,sign=false)=>Number.isFinite(n)?(n<0?'−':n>0&&sign?'+':'')+(Math.abs(n)>0&&Math.abs(n)<.00001?Math.abs(n).toExponential(2).replace('.',',').replace('e-','·10^−'):nf.format(Math.abs(n))):'—';
const named=(map,key,n,sign=false)=>map[key]+' '+number(n,sign);
const day=(m,e)=>'день '+String(1+Math.floor((m-e)/DAY)).padStart(2,'0');
const modelTime=(m,e)=>{const min=Math.floor(((m-e)%DAY)/60000);return day(m,e)+', '+String(Math.floor(min/60)).padStart(2,'0')+':'+String(min%60).padStart(2,'0');};
const $=id=>document.getElementById(id);
function put(id,v){const el=$(id);if(el.textContent!==v)el.textContent=v;}
function time(id,utc,model){const el=$(id);el.dateTime=new Date(utc).toISOString();el.title=el.dateTime;
 el.dataset.modelMs=String(model);if(el.textContent!==dt.format(utc))el.textContent=dt.format(utc);}
export function installInterval(world,clock){
 const panel=$('interval'),reader=createIntervalObserver(world,clock);
 let last=null,key='',detail=null;
 function render(){
  if(!last)return;
  const {ms,s,now,live}=last,open=panel.open;
  const k=[ms,open,live,now<world.epoch,ms===world.epoch+MAX_MODEL_AGE_MS?now:0].join('/');
  if(k===key&&(!open||detail)){if(open)renderWater(detail);return;}
  key=k;
  const r=reader(ms,now,{detail:open,selectedSnapshot:s,live});detail=open?r:null;
  if(!r){put('interval-preview','Отсчёт ещё не начался');put('interval-status','До начального снимка прошедшего интервала нет.');$('interval-readings').hidden=true;return;}
  panel.dataset.startModelMs=String(r.start);panel.dataset.endModelMs=String(r.end);
  const scope=r.clipped?'С начала наблюдений':'За 24 ч UTC';
  put('interval-preview',r.modelMs?scope+': температура '+number(r.global.temp,true)+' °C · давление '+number(r.global.pressure,true)+' мбар':r.atHorizon?'За 24 часа новых модельных кадров нет':'Начальный снимок: сравнивать ещё не с чем');
  if(!open)return;
  put('interval-status',!r.modelMs?(r.atHorizon?'Достигнут предел расчёта. Это отсутствие новых кадров, а не физическая остановка планеты.':'Это исходный снимок. Расчётных изменений ещё нет.'):r.clipped?'Миру ещё нет 24 реальных часов: сравниваем с началом отсчёта.':'Сводка за 24 реальных часа до выбранного снимка.');
  $('interval-readings').hidden=!r.modelMs;if(!r.modelMs)return;
  time('interval-start',r.utcStart,r.start);time('interval-end',r.utcEnd,r.end);
  put('interval-age','В модели: '+modelTime(r.start,world.epoch)+' → '+modelTime(r.end,world.epoch)+' · прошло '+hour.format(r.modelMs/(DAY/24))+' модельных ч.');
  const g=r.global,h=r.heat;
  put('interval-air-net','Изменения: температура '+number(g.temp,true)+' °C; давление '+number(g.pressure,true)+' мбар; парциальное давление O₂ '+number(g.oxygen,true)+' мбар.');
  put('interval-heat','Вклад в температуру (°C): тепло недр '+number(h.source,true)+', атмосфера '+number(h.greenhouse,true)+', теплообмен с фоном '+number(h.relaxation,true)+'.');
  let why=r.early?'В раннем учёте газ из недр дал '+number(r.early.gasAdded,true)+' мбар; уход и связывание отдельно не считались. ':'';
  if(r.gas){
   const a=r.gas,from=a.from>r.start?'С начала раздельного учёта ('+day(a.from,world.epoch)+')':'За интервал';
   why+=from+': из недр '+number(a.supplied)+'; в космос '+number(a.escaped)+'; в грунт '+number(a.bound)+' мбар-экв. ';
   const parts=a.escapeParts;
   if(parts){
    why+=(parts.uniform.modelMs?'Уход по прежнему общему правилу: '+number(parts.uniform.escaped)+'; по новому выборочному: '+number(parts.selective.escaped)+' мбар-экв. Это части одного интервала, не две оценки одного шага. ':'Уход только по учтённым каналам: '+number(parts.selective.escaped)+' мбар-экв. ')+
     'Для O₂: в грунт '+number(a.oxygenBound)+' мбар-экв.; '+(parts.uniform.modelMs?'в космос по прежнему правилу '+number(parts.uniform.oxygen)+' мбар-экв.; ':'')+'в новом правиле прямой уход O₂ не рассчитан. Уход горячих O и C не вычитается из запасов.';
   }else why+='Для O₂: в грунт '+number(a.oxygenBound)+', в космос '+number(a.oxygenEscaped)+' мбар-экв.; его парциальное давление зависит также от смеси газов.';
   put('interval-gases',from+', изменение парциальных давлений (мбар): '+Object.entries(gasNames).map(([k])=>named(gasNames,k,a.partial[k],true)).join(' · ')+'.');
  }else put('interval-gases','Изменения отдельных газов, кроме pO₂: —. Для этой пары снимков ещё нет двух раздельных измерений состава модели.');
  put('interval-air-bal',why);renderWater(r);
 }
 function renderWater(r){
  if(!r?.modelMs||!panel.open)return;
  const w=r.water;
  if(!w){put('interval-water-net','Изменение масс: —. Нет двух сопоставимых снимков фазового баланса.');put('interval-water-range','');put('interval-water-flow','');return;}
  const j=Number($('interval-site').value),c=w.columns[j],p=c.phases,part=w.from>r.start?'С начала фазового учёта ('+day(w.from,world.epoch)+')':'За интервал';
  put('interval-water-net',part+' в колонке 1 м² (кг/м²): лёд '+number(p.ice.end-p.ice.start,true)+', жидкость '+number(p.liquid.end-p.liquid.start,true)+', пар '+number(p.vapor.end-p.vapor.start,true)+'.');
  put('interval-water-range','Жидкость: минимум '+number(p.liquid.min)+', максимум '+number(p.liquid.max)+' кг/м²'+(p.liquid.max>p.liquid.min?' ('+modelTime(p.liquid.maxAt,world.epoch)+')':'')+'. Это запас на снимках и их линейной интерполяции, не внутрисуточный пик.');
  const moving=Object.entries(c.flows).filter(([,n])=>n>0);
  put('interval-water-flow',w.fullSteps?'Полных суточных шагов: '+w.fullSteps+'. '+(moving.length?'Оборот фаз (кг/м²): '+moving.map(([k,n])=>named(labels,k,n)).join(' · ')+'.':'Фазовых переносов на полных шагах не было.')+(w.fullSteps*DAY<r.end-w.from?' Неполные края в оборот не включены.':''):'Полных суточных шагов внутри нет. Оборот фаз для части шага неизвестен.');
 }
 panel.addEventListener('toggle',render);
 $('interval-site').addEventListener('change',()=>renderWater(detail));
 return {sync(ms,s,mode){last={ms,s,now:Date.now(),live:mode==='live'};render();}};
}
