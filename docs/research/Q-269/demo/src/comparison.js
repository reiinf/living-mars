// A comparison is two immutable observation cursors, not a second world clock.
// Every value comes from the same world.sample/availability policy as the atlas.
import {DAY,SITES} from './static-constants.js';
import {scenarioPreview} from './laboratory.js';
import {COLUMN_HEIGHT_M,nearSurfacePressure} from './static-constants.js';

const reading=(n,source='model')=>({n:Number.isFinite(n)?n:null,source:Number.isFinite(n)?source:'unknown'});
export const compareInstant=(ms,epoch,now)=>Math.min(Math.max(epoch,Number.isFinite(now)?now:epoch),Math.max(epoch,Number.isFinite(ms)?ms:epoch));

function row(id,label,unit,a,b,{deltaUnit=unit,compatible=true,reason=''}={}){
 const known=a.n!==null&&b.n!==null;
 const comparable=known&&compatible&&a.source===b.source&&a.source!=='assumption';
 const status=!known?'unknown':!comparable?'incomparable':['estimate','reconstruction'].includes(a.source)?'estimated':'comparable';
 return {id,label,unit,deltaUnit,a,b,delta:comparable?b.n-a.n:null,status,reason};
}
const r=reading;
const core=(a,b)=>[
 row('temp','Средняя температура','°C',r(a.temp),r(b.temp)),
 row('pressure','Общее давление','мбар',r(a.pressure),r(b.pressure)),
 row('oxygen-partial','Парциальное давление O₂','мбар',r(a.oxygenMbar),r(b.oxygenMbar)),
 row('oxygen-share','Молярная доля O₂','%',r(a.oxygenPct),r(b.oxygenPct),{deltaUnit:'п.п.'}),
 row('wet','Влажная площадь','%',r(100*a.wet),r(100*b.wet),{deltaUnit:'п.п.',compatible:Boolean(a.hydrology)===Boolean(b.hydrology),reason:'До фазового учёта это доля модельных районов; после перехода — средняя доля открытой влажной площади трёх колонок по 1 м². Их нельзя вычитать как один показатель.'}),
 row('life','Живой покров модели','%',r(100*a.living),r(100*b.living),{deltaUnit:'п.п.',compatible:Boolean(a.hydrology)===Boolean(b.hydrology),reason:'Ранняя модель учитывала условный покров; новая глава не выводит жизнь из воды и температуры. Разность разных способов учёта не означает возникновение или исчезновение организмов.'}),
 row('gas','Остаток газа в недрах','мбар-экв.',r(a.geology?.gas),r(b.geology?.gas)),
 row('heat','Остаток теплового запаса','°C-экв.',r(a.geology?.heat),r(b.geology?.heat))
];
const gasNames={co2:'CO₂ · Углекислый газ',n2:'N₂ · Азот',ar:'Ar · Аргон',co:'CO · Угарный газ'};
function gasReading(s,p,id){return s.atmosphere?r(s.atmosphere.diagnostics.species[id]?.partialMbar):r(p?.species[id]?.partialMbar,'estimate');}
function waterReading(s,p,i,field,retro){
 const h=s.hydrology?.sites[i],site=SITES[i];
 if(h){return r(field==='salt'?h.diagnostics.saltTotal:field==='pressure'?h.diagnostics.localPressureMbar:h[field]);}
 if(retro)return r(field==='salt'?retro.diagnostics.saltTotal:field==='pressure'?retro.diagnostics.localPressureMbar:retro[field],'reconstruction');
 if(!p)return r(null);
 const q=p.columns[site.id];
 if(field==='ice'||field==='salt')return r(q[field==='ice'?'iceKgM2':'saltKgM2'],'assumption');
 if(field==='pressure')return r(nearSurfacePressure(s.pressure,s.temp,COLUMN_HEIGHT_M[site.id],p.meanMolarMass),'estimate');
 return r(null);
}
const gasReason='Сценарная оценка и раздельный учёт газов используют разные методы. Численная разность между ними не означает изменение массы газа.';
const waterReason='Начальный запас — сценарное допущение, а не измеренный запас этого момента. До фазового учёта разность масс не определена.';
const replayReason='Ретроспективный расчёт первого дня не передавался основному балансу; его разность со снимком дня 02 и позднее не является физическим переносом.';
export function compareObservations(a,msA,b,msB,region=1,waterReplay=null){
 const i=Math.max(0,Math.min(SITES.length-1,Number.isInteger(region)?region:1));
 const pa=scenarioPreview(a,{ms:msA}),pb=scenarioPreview(b,{ms:msB});
 const ra=waterReplay?.column(a,i),rb=waterReplay?.column(b,i);
 const gas=Object.entries(gasNames).map(([id,label])=>row(id,label,'мбар',gasReading(a,pa,id),gasReading(b,pb,id),{reason:gasReason}));
 const water=Object.entries({ice:'Лёд',liquid:'Жидкая H₂O',vapor:'Водяной пар',salt:'Суммарная соль',pressure:'Давление у поверхности'}).map(([id,label])=>row(id,label,id==='pressure'?'мбар':'кг/м²',waterReading(a,pa,i,id,ra),waterReading(b,pb,i,id,rb),{reason:ra||rb?replayReason:id==='pressure'?'До фазового учёта доступна только сценарная барометрическая оценка. Методы не смешиваются.':waterReason}));
 return {msA,msB,elapsedMs:msB-msA,region:i,core:core(a,b),gas,water,
  airA:a.atmosphere?.escapeMethod?'учёт видов · выборочная утечка':a.atmosphere?'учёт видов':pa?'начальная оценка':'неразделённая проба',airB:b.atmosphere?.escapeMethod?'учёт видов · выборочная утечка':b.atmosphere?'учёт видов':pb?'начальная оценка':'неразделённая проба',
  waterA:a.hydrology?'баланс':ra?'≈ ретроспективный расчёт':pa?'исходное допущение':'данных о массах нет',waterB:b.hydrology?'баланс':rb?'≈ ретроспективный расчёт':pb?'исходное допущение':'данных о массах нет'};
}

const nf=new Intl.NumberFormat('ru-RU',{maximumSignificantDigits:6,useGrouping:false});
const date=new Intl.DateTimeFormat('ru-RU',{day:'2-digit',month:'2-digit',year:'numeric',hour:'2-digit',minute:'2-digit',second:'2-digit',timeZone:'UTC'});
const superDigit=d=>({'-':'⁻',0:'⁰',1:'¹',2:'²',3:'³',4:'⁴',5:'⁵',6:'⁶',7:'⁷',8:'⁸',9:'⁹'})[d];
export function compareNumber(n,signed=false){
 if(!Number.isFinite(n))return '—';if(n===0)return '0';
 const abs=Math.abs(n),sign=n<0?'−':signed?'+':'';
 if(abs<.00001){const [m,e]=abs.toExponential(3).split('e');return sign+m.replace('.',',')+'×10'+[...String(Number(e))].map(superDigit).join('');}
 return sign+nf.format(abs);
}
function instantText(ms,epoch,toUtc){return 'День '+String(Math.floor((ms-epoch)/DAY)+1).padStart(2,'0')+' · '+date.format(toUtc(ms))+' UTC';}
function elapsedText(ms){
 const p=Math.abs(Math.trunc(ms));if(p===0)return 'Один момент · Δ = 0';
 const seconds=Math.floor(p/1000),d=Math.floor(seconds/86400),h=Math.floor(seconds/3600)%24,m=Math.floor(seconds/60)%60,s=seconds%60;
 const parts=[d?d+' д.':'',h?h+' ч.':'',m?m+' мин.':'',s?s+' с.':''].filter(Boolean);
 if(!parts.length)parts.push(p+' мс');
 return (ms<0?'B раньше A на ':'B позже A на ')+parts.join(' ')+' · Δ = B − A';
}
const $=id=>document.getElementById(id);
function setTime(id,ms,epoch,toUtc){const el=$(id);el.textContent=instantText(ms,epoch,toUtc);el.dateTime=new Date(toUtc(ms)).toISOString();el.title=el.dateTime;el.dataset.ms=String(ms);}
function tableRows(id,rows){
 const body=$(id).querySelector('tbody'),frag=document.createDocumentFragment();
 for(const x of rows){
  const tr=document.createElement('tr');tr.dataset.field=x.id;tr.dataset.status=x.status;
  const th=document.createElement('th');th.scope='row';th.textContent=x.label;
  const u=document.createElement('small');u.textContent=x.deltaUnit===x.unit?x.unit:x.unit+' · Δ '+x.deltaUnit;th.append(u);tr.append(th);
  for(const key of ['a','b','delta']){
   const td=document.createElement('td');td.dataset.col=key;
   if(key==='delta'){
    td.textContent=x.delta===null?(x.status==='incomparable'?'н/с':'—'):(x.status==='estimated'?'≈':'')+compareNumber(x.delta,true);
    td.dataset.sign=x.delta===null||x.delta===0?'neutral':x.delta>0?'positive':'negative';
    if(x.delta===null)td.title=x.status==='incomparable'?x.reason||'Несопоставимые методы расчёта.':'Недостаточно данных в одном или обоих снимках.';
   }else{
    const value=x[key];td.dataset.source=value.source;td.textContent=(['estimate','assumption','reconstruction'].includes(value.source)?'≈':'')+compareNumber(value.n);
    if(value.source==='unknown')td.title='Не оценено на этом снимке.';
    if(value.source==='reconstruction')td.title='Ретроспективный расчёт первого дня по сохранённой погоде.';
    if(value.source==='assumption')td.title='Исходное допущение, не учтённый запас этого снимка.';
   }
   tr.append(td);
  }
  frag.append(tr);
 }
 body.replaceChildren(frag);
}

export function installComparison({world,waterReplay=null,getSelected,seek,now=()=>Date.now(),toUtc=ms=>ms,asOfUtc=ms=>ms}){
 const panel=$('comparison'),epoch=world.epoch;let frames=null,region=1;
 const bounded=ms=>compareInstant(ms,epoch,now());
 const chosen=()=>bounded(getSelected());
 const frame=ms=>({ms,s:world.sample(ms)});
 function render(){
  if(!frames)return;
  const data=compareObservations(frames.a.s,asOfUtc(frames.a.ms),frames.b.s,asOfUtc(frames.b.ms),region,waterReplay);
  for(const key of ['a','b'])setTime('compare-'+key+'-time',frames[key].ms,epoch,toUtc);
  const modelSpan=frames.b.ms-frames.a.ms,utcSpan=toUtc(frames.b.ms)-toUtc(frames.a.ms);
  $('compare-span').textContent=elapsedText(modelSpan)+(modelSpan===0?'':(' · по часам модели; между наблюдениями UTC: '+elapsedText(utcSpan).split(' · ')[0]));
  const [a,b]=[frames.a.s.atmosphere,frames.b.s.atmosphere];
  $('compare-air-method').textContent='A: '+data.airA+' · B: '+data.airB+
   (a&&b&&Boolean(a.escapeMethod)!==Boolean(b.escapeMethod)?'. Правило ухода различается, но единицы и учёт запасов те же: давления сопоставимы.':'');
  $('compare-water-method').textContent='A: '+data.waterA+' · B: '+data.waterB;
  tableRows('compare-table',data.core);tableRows('compare-gases',data.gas);tableRows('compare-water',data.water);
  $('compare-wet-note').hidden=!data.core.some(x=>['wet','life'].includes(x.id)&&x.status==='incomparable');
 }
 function initialize(){if(!frames){frames={a:frame(epoch),b:frame(chosen())};render();}}
 function sync(ms=getSelected()){
  if(!panel.open)return;
  // Defensive clamp if the device's wall clock moved backwards since capture.
  if(frames){let changed=false;for(const key of ['a','b']){const limit=bounded(frames[key].ms);if(limit!==frames[key].ms){frames[key]=frame(limit);changed=true;}}if(changed)render();}
  const selected=bounded(ms),el=$('compare-selected');if(el.dataset.ms!==String(selected))setTime('compare-selected',selected,epoch,toUtc);
 }
 function open(){panel.open=true;initialize();sync();}
 panel.addEventListener('toggle',()=>{if(panel.open){initialize();sync();}});
 for(const key of ['a','b']){
  $('compare-'+key+'-capture').onclick=()=>{initialize();frames[key]=frame(chosen());render();sync();};
  $('compare-'+key+'-open').onclick=()=>{initialize();seek(bounded(frames[key].ms));sync();};
 }
 $('compare-swap').onclick=()=>{initialize();[frames.a,frames.b]=[frames.b,frames.a];render();sync();};
 $('compare-region').onchange=e=>{region=Number(e.target.value);initialize();render();};
 $('compare-shortcut').onclick=e=>{e.preventDefault();open();panel.scrollIntoView({block:'start',behavior:'instant'});panel.querySelector('summary').focus({preventScroll:true});};
 if(panel.open)open();
 return {sync,capture(){return {region,frames:frames?{a:{ms:frames.a.ms,s:frames.a.s},b:{ms:frames.b.ms,s:frames.b.s}}:null};},
  async restore(saved,loadExact){
   if(!saved||!Number.isInteger(saved.region)||saved.region<0||saved.region>=SITES.length)throw Error('Invalid comparison state');
   region=saved.region;$('compare-region').value=String(region);
   if(saved.frames){
    const a=await loadExact(saved.frames.a.ms),b=await loadExact(saved.frames.b.ms);
    if(JSON.stringify(a.s)!==JSON.stringify(saved.frames.a.s)||JSON.stringify(b.s)!==JSON.stringify(saved.frames.b.s))throw Error('Снимки сравнения изменились');
    frames={a,b};render();sync();
   }
  }};
}
