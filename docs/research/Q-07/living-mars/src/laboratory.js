// Read-only instruments. The selected frame is their only state source; a missing
// reservoir is an unknown quantity, never a zero reconstructed from later chapters.
import {SITES} from './world.js';
import {openAtmosphere,diagnoseAtmosphere} from './atmosphere.js';
import {HYDROLOGY_SITES} from './hydrology.js';
import {startingGates} from './water-basis.js';
import {chemistryInventoryContext} from './chemistry-scenarios.js';
// First published informational estimate: 0.7.1 commit 2fd2f5a46907e80d2f858d33836e871ef17a277f
// (GitHub commit timestamp, not an asserted GitHub Pages deployment instant).
// This is an observation-availability boundary, not a physical chapter change.
// The same selected moment has the same knowledge in live, archive and playback.
export const ESTIMATE_AVAILABLE_FROM=Date.parse('2026-12-26T04:42:17Z');
export function scenarioPreview(s,v){
 const utcMs=v?.utcMs??v?.ms;
 if(!Number.isFinite(utcMs)||utcMs<ESTIMATE_AVAILABLE_FROM||s.day!==0||s.daily.engine!=='climate-v1'||!s.geology||s.atmosphere||s.hydrology)return null;
 const {species,meanMolarMass}=diagnoseAtmosphere(openAtmosphere(s.pressure,s.oxygenMbar,s.geology.gas));
 return {species,meanMolarMass,columns:HYDROLOGY_SITES};
}
const $=id=>document.getElementById(id);
const put=(id,t)=>set($(id),t);
const set=(el,text)=>{if(el.textContent!==text)el.textContent=text;};
const nf=new Intl.NumberFormat('ru-RU',{maximumSignificantDigits:5});
const fixed=new Intl.NumberFormat('ru-RU',{minimumFractionDigits:2,maximumFractionDigits:4});
const superscript=n=>String(n).replace(/[-0-9]/g,k=>({'-':'⁻',0:'⁰',1:'¹',2:'²',3:'³',4:'⁴',5:'⁵',6:'⁶',7:'⁷',8:'⁸',9:'⁹'})[k]);
const num=x=>!Number.isFinite(x)?'—':x===0?'0':Math.abs(x)<.00001?(()=>{const [m,e]=Math.abs(x).toExponential(2).split('e');return (x<0?'−':'')+m.replace('.',',')+'×10'+superscript(Number(e));})():nf.format(x).replace('-','−');
const unit=(x,u)=>Number.isFinite(x)?num(x)+' '+u:'не оценено';
const signed=x=>Number.isFinite(x)&&x>0?'+'+num(x):num(x);
const sum=o=>Object.values(o||{}).reduce((a,b)=>a+b,0);
const pct=x=>Number.isFinite(x)?num(x)+'%':'—';
const moment=v=>'ДЕНЬ '+String(v.day+1).padStart(2,'0')+' · '+(v.mode==='live'?'СЕЙЧАС':'АРХИВ');
const GASES={co2:['CO₂','Углекислый газ','#d6ae77'],n2:['N₂','Азот','#889eaa'],ar:['Ar','Аргон','#b6c1a8'],o2:['O₂','Кислород','#4dacc0'],co:['CO','Угарный газ','#d28a75'],other:['—','Неразрешённые газы','#8b8b7b'],unknown:['—','Остальные газы (не разделены)','#8b8b7b'],h2o:['H₂O','Водяной пар','#5cafa3']};
const species=['co2','n2','ar','o2','co','other'];
const elem=(tag,text,klass)=>{const n=document.createElement(tag);if(text!=null)n.textContent=text;if(klass)n.className=klass;return n;};
// Keep table and definition nodes stable while live readings update. No live-region
// announcements for the clock and no interactive nodes replaced during playback.
const structures=new WeakMap();
function table(id,headers,rows,kind='generic'){
 const panel=$(id),keys=rows.map(r=>r.id).join('|'),key=JSON.stringify(headers)+keys+kind;
 let model=structures.get(panel);
 if(model?.key!==key){const head=elem('div',null,'lab-table-row lab-table-head');head.setAttribute('role','row');
  for(const name of headers){const n=elem('span',name);n.setAttribute('role','columnheader');head.append(n);}
  model={key,rows:rows.map(r=>{const row=elem('div',null,'lab-table-row');row.setAttribute('role','row');const label=elem('span',null,'lab-row-name');label.setAttribute('role','rowheader');
   if(kind==='gas'){const chip=elem('i');chip.style.background=GASES[r.id][2];chip.setAttribute('aria-hidden','true');label.append(chip,elem('span',r.name));}else set(label,r.name);
   const cells=r.cells.map(()=>{const n=elem('span');n.setAttribute('role','cell');row.append(n);return n;});row.prepend(label);return {row,cells};})};
  panel.replaceChildren(head,...model.rows.map(r=>r.row));structures.set(panel,model);
 }
 rows.forEach((r,i)=>r.cells.forEach((c,j)=>set(model.rows[i].cells[j],c)));
}
function dl(id,pairs){const el=$(id),key=pairs.map(p=>p[0]).join('|');let model=structures.get(el);
 if(model?.key!==key){model={key,rows:pairs.map(([label])=>{const row=elem('div'),dd=elem('dd');row.append(elem('dt',label),dd);return {row,dd};})};el.replaceChildren(...model.rows.map(r=>r.row));structures.set(el,model);}
 pairs.forEach((p,i)=>set(model.rows[i].dd,p[1]));
}
function clear(ids){for(const id of ids){const el=$(id);if(el.childNodes.length)el.replaceChildren();structures.delete(el);}}
function mix(rows){const el=$('air-mix'),key=rows.map(r=>r.id).join('|');let m=structures.get(el);
 if(m?.key!==key){m={key,parts:rows.map(r=>{const seg=elem('i');seg.style.background=GASES[r.id][2];return seg;})};el.replaceChildren(...m.parts);structures.set(el,m);}
 rows.forEach((r,i)=>{const seg=m.parts[i];seg.style.width=Math.max(0,Math.min(100,r.share))+'%';seg.title=r.name+' · '+(r.estimate?'≈':'')+pct(r.share);});
}
function budget(pairs){const el=$('air-budget'),key=pairs.map(p=>p[0]).join('|');let m=structures.get(el);
 if(m?.key!==key){m={key,rows:pairs.map(([label])=>{const row=elem('div',null,'air-budget-row'),bar=elem('span',null,'air-budget-bar'),fill=elem('i'),text=elem('strong');bar.setAttribute('aria-hidden','true');bar.append(fill);row.append(elem('span',label),bar,text);return {row,fill,text};})};el.replaceChildren(...m.rows.map(r=>r.row));structures.set(el,m);}
 const max=Math.max(0,...pairs.filter(p=>Number.isFinite(p[1])).map(p=>Math.abs(p[1])));pairs.forEach((p,i)=>{const r=m.rows[i];set(r.text,signed(p[1]));r.row.dataset.sign=!Number.isFinite(p[1])?'unknown':p[1]<0?'neg':p[1]>0?'pos':'zero';r.fill.style.width=(max>0&&Number.isFinite(p[1])?100*Math.abs(p[1])/max:0)+'%';});
}
function reasonForOxygen(d){
 if(d.engine==='climate-v1')return 'Доля O₂ меняется от разбавления. Его парциальное давление в ранней формуле постоянно.';
 const dp=d.oxygenMbar,share=d.oxygenPct;
 if(dp===0&&share===0)return 'Оба показателя остаются неизменными за расчётные сутки.';
 if(dp===0)return 'Парциальное давление O₂ не изменяется. Доля меняется из-за изменения общего давления.';
 if(dp<0&&share>0)return 'Парциальное давление кислорода падает, но его доля растёт: общее давление смеси убывает ещё быстрее.';
 if(dp>0&&share<0)return 'Парциальное давление кислорода растёт, но доля падает: давление всей смеси увеличивается быстрее.';
 if(dp<0)return 'Давление O₂ падает; одно разбавление этого не объясняет.';
 return 'Парциальное давление O₂ увеличивается. Это не само по себе свидетельство возникновения живых организмов.';
}
export function renderAtmosphere(s,v){
 const atm=s.atmosphere,d=s.daily,a=atm?.diagnostics?.species,preview=scenarioPreview(s,v),mixSpecies=a||preview?.species;
 const record=a?'species':preview?'estimate':'partial';$('atmosphere').dataset.record=record;put('air-time',moment(v));
 put('air-total',fixed.format(s.pressure));
 put('air-preview',a?'РАЗДЕЛЬНЫЙ УЧЁТ ГАЗОВ':preview?'≈ СЦЕНАРНАЯ ОЦЕНКА':'ОТДЕЛЬНО УЧТЁН ТОЛЬКО O₂');
 // Do not mix the unresolved whole of the non-O₂ air on day 1 with five individual gases.
 // The final row is ONLY the part not allocated above. A dash for trace species is not a measured zero.
 const unresolved=!mixSpecies?{partial:s.pressure-s.oxygenMbar,share:100-s.oxygenPct}:
   mixSpecies.other?.partialMbar>0?{partial:mixSpecies.other.partialMbar,share:100*mixSpecies.other.moleFraction}:{};
 const rows=species.map(id=>{
  if(id==='other')return {id,name:'Остальные газы · без разбивки',...unresolved};
  const item=mixSpecies?.[id];return {id,name:GASES[id][0]+' · '+GASES[id][1],
   partial:id==='o2'?s.oxygenMbar:item?.partialMbar,share:id==='o2'?s.oxygenPct:item?100*item.moleFraction:undefined,estimate:Boolean(preview&&id!=='o2')};
 });
 mix(rows.filter(r=>Number.isFinite(r.share)));table('air-composition',['Газ','мбар','Молярная доля'],rows.map(r=>({...r,cells:[(r.estimate?'≈':'')+num(r.partial),(r.estimate?'≈':'')+pct(r.share)]})),'gas');
 put('air-note',a?(atm.fromDay===0?'Состав задан моделью от начала, по референсным соотношениям газов, а не измерениям этой планеты. ':'')+'Пять газов учитываются раздельно. Следовые газы отдельно не определены. Средняя молярная масса смеси: '+unit(atm.diagnostics.meanMolarMass,'г/моль')+'.':preview?'O₂ и общее давление взяты из снимка. Знаком ≈ отмечена начальная оценка состава от 26.12, 04:42 UTC; отдельных потоков этих газов ещё нет.':'Известны только O₂ и суммарный остаток. Прочерк означает, что для этого газа нет отдельной оценки, а не что его не было.');
 put('air-o2-partial',num(s.oxygenMbar));put('air-o2-percent',num(s.oxygenPct));
 put('air-o2-delta',signed(d.oxygenMbar)+' мбар/сут');put('air-o2-percent-delta',signed(d.oxygenPct)+' п.п./сут · '+signed(d.oxygenPct*10000)+' ppm/сут');
 put('air-oxygen-reason','На полном шаге дня '+(s.day+1)+': '+reasonForOxygen(d)+(a?' На него влияет и состав смеси.':''));
 const legacy=d.engine==='climate-v1',escape=d.pressureEscape,selective=Boolean(atm?.escapeMethod);
 budget([['Выход из недр',a?sum(atm.flows.degassed):d.volatiles],
  ['Связывание грунтом',a?-sum(atm.flows.bound):legacy?undefined:-(d.pressureLoss-(escape??0))],
  [selective?'Уход в космос (учтённая часть)':'Уход в космос',a?-sum(atm.flows.escaped):Number.isFinite(escape)?-escape:undefined]]);
 put('air-net',signed(d.pressure)+' мбар/сут');
 put('air-ledger-note','Полный расчётный шаг дня '+(s.day+1)+' (24 ч модели), не расход за уже прошедшие часы. Запасы ниже — выбранный момент. Мбар-экв. массы не равен парциальному давлению газа. Прочерк: поток не разделён.');
 const totals=atm?.diagnostics?.totals,stock=x=>Number.isFinite(x)?unit(x,'мбар-экв.'):'—';
 dl('air-reservoirs',[['Остаток в недрах',stock(s.geology?.gas??totals?.deep)],['Связано в грунте',stock(totals?.bound)],['Ушло в космос',stock(totals?.escaped)],['Остаток способности связывать O₂',stock(atm?.diagnostics?.oxygenBindingRemainingMbarEq)]]);
 put('air-reserve-note',a?(atm.fromDay===0?'Накопленные связывание и учтённая утечка отсчитываются от исходного снимка модели (не от физического рождения Марса).':'Накопленные связывание и утечка отсчитываются с открытия их раздельного баланса, не с рождения планеты.'):'Остаток в недрах восстановлен по начальному запасу и прошедшей дегазации. Накопленные потери этой главой не записаны.');
 const flowSpecies=species.filter(id=>id!=='other'||a?.other?.weightMbarEq>0);
 table('air-flow-table',['Газ','Из недр','Связано','Ушло'],flowSpecies.map(id=>({id,name:GASES[id][0],cells:a?[signed(atm.flows.degassed[id]),signed(-atm.flows.bound[id]),selective&&['o2','other'].includes(id)?'не рассчитан':signed(-atm.flows.escaped[id])]:['—','—','—']})));
 put('air-flow-note',selective?'Перенос на полный расчётный шаг, мбар-экв. массы. Учтена только часть мировых потерь: выход из запасов CO₂, CO, N₂ и Ar. Уход горячих атомов O и C и водорода здесь не рассчитан. Это не измерение всей утечки и не нулевой уход кислорода. Учтённый глобальный поток: '+unit(atm.escapeMethod.diagnostics.actualKgS,'кг/с')+'.':a?'Потоки в мбар-экв. массы на полный расчётный шаг; знак указывает перенос в атмосферу или из неё.':'Суммарная дегазация известна. Её разбивки и суточных потерь каждого газа в этом снимке нет.');
 const warm=x=>Number.isFinite(x)?unit(x,'мбар'):'—';
 dl('air-warming-table',[['CO₂ в выбранный момент',mixSpecies?.co2?(preview?'≈ ':'')+warm(mixSpecies.co2.partialMbar):'—'],['CO₂ в условии суточного расчёта',warm(d.greenhouseCO2Mbar)],['Исходный эталон CO₂',warm(d.greenhouseReferenceCO2Mbar)],['Тепловой вклад за сутки',signed(d.greenhouse)+' °C']]);
 put('air-warming-note',a?'Тепловой вклад здесь зависит от расчётного парциального давления CO₂. Отдельные тепловые коэффициенты азота и аргона не заданы.':'Здесь тепловой вклад зависел от общего давления, а не от раздельных газов. Оценка состава не меняет старое уравнение.');
}
const gates=[['Жидкая среда','Вода или другой растворитель делает возможной подвижность реагентов.'],['Доступные вещества','Нужны строительные элементы; наличия газов и минералов недостаточно.'],['Свободная энергия','Тепло, свет и химический градиент различаются ещё и возможностью совершать полезную работу.'],['Воспроизводящаяся линия','Нужен механизм устойчивой передачи наследуемых признаков.']];
function factors(details){const el=$('chem-factors');let m=structures.get(el);if(!m){m=gates.map(([title,note],i)=>{const row=elem('article',null,'chem-factor'),head=elem('span',String(i+1).padStart(2,'0'),'factor-index'),name=elem('h4',title),status=elem('strong',null,'factor-status'),p=elem('p');row.append(head,name,status,p);return {row,status,p,note};});el.replaceChildren(...m.map(q=>q.row));structures.set(el,m);}
 details.forEach((d,i)=>{m[i].row.dataset.result=d[0];set(m[i].status,d[1]);set(m[i].p,d[2]||m[i].note);});
}
const elementNames={C:'Углерод',N:'Азот',P:'Фосфор',S:'Сера',Fe:'Железо',H:'Водород',O:'Кислород'};
// The references do not belong to a date. Keep links/focus; only the local
// observation changes as the archive cursor or the selected column moves.
let chemReferenceKey='',chemReferenceRows;
function renderChemReference(c,i){
 const q=chemistryInventoryContext(c),key=i+':'+JSON.stringify(q.rows.map(x=>x.localGasSpecies));
 $('chem-reference').dataset.localObserved=String(q.observed);
 if(key===chemReferenceKey)return;chemReferenceKey=key;
 if(!chemReferenceRows){
  const frag=document.createDocumentFragment();chemReferenceRows=new Map();
  for(const x of q.rows){
   const article=elem('article',null,'chem-reference-row');article.dataset.element=x.element;
   const label=elem('h4',x.element+' · '+x.label),p=elem('p',x.realMarsCarrier+'. '+x.limitation),link=elem('a',x.sourceTitle+' ↗');link.href=x.sourceUrl;
   const state=elem('p','','chem-local-unknown');article.append(label,p,link,state);frag.append(article);chemReferenceRows.set(x.element,state);
  }
  $('chem-reference-rows').replaceChildren(frag);
 }
 for(const x of q.rows){
  const local=x.localGasSpecies===null?'Носители в газах выбранного снимка не разделены.':x.localGasSpecies.length?'Газовые формы модели: '+x.localGasSpecies.map(g=>GASES[g]?.[0]||g).join(', ')+'.':'Из известных газов выбранного снимка носитель не выделен; другие формы неизвестны.';
  set(chemReferenceRows.get(x.element),local+' Доступность местного вещества не установлена.');
 }
}
export function renderChemistry(s,v,i,initial=null,retro=null){
 const h=s.hydrology?.sites?.[i],c=s.geochemistry?.sites?.[i],r=h?.readiness,ph=c?.photons;
 const initiallyDry=!h&&startingGates(initial,s.sites[i])[1]===false;
 $('chemistry').dataset.record=c?'chemistry':h?'water':'profile';put('chem-region',SITES[i].name);put('chem-time',moment(v));
 const dry=h&&h.liquid===0;
 put('chem-intro','Для жизни недостаточно воды и тепла. У каждого из четырёх условий свой ответ, и одно выполненное условие не доказывает остальные.');
 factors([
  retro?['absent','Нет жидкой H₂O','По ретроспективному расчёту лёд сублимирует без появления раствора.']:initiallyDry?['absent','Нет жидкой H₂O','На старте вся вода задана льдом; дневного расчёта фаз ещё нет.']:!h?['unknown','Не оценена','В расчёте этой главы не определена масса жидкого растворителя.']:dry?['absent','Нет жидкой H₂O','Вода может сохраняться в виде льда или пара, но раствора сейчас нет.']:['present',r?.waterPresent?'Обнаружена в модели':'Следовая жидкая фаза',unit(h.liquid,'кг/м²')+' жидкой воды; пригодность раствора не следует из его массы.'],
  ['unknown','Не оценены','Газ или минерал может содержать элемент, не отдавая его в раствор.'],
  ['unknown','Не оценена','Падающий свет не равен энергии, доступной для химических реакций.'],
  ['unknown','Нет подтверждения',s.living>0&&!c?'В ранней модели записан живой покров, но механизм наследования и воспроизведения не моделировался.':'Признаков наследования в снимке нет. Одна жидкая вода не доказывает жизнь.']
 ]);
 put('chem-verdict',s.living>0&&!c?'Сохранённое значение живого покрова не подтверждает воспроизводящуюся линию.':'Обитаемость не установлена. Наличие воды, элементов и света не доказывает возникновения жизни.');
 renderChemReference(c,i);
 const el=c?.elements??{};
 table('chem-stocks',['Элемент','Доступность'],['C','H','N','O','P','S','Fe'].map(id=>({id,name:id+' · '+elementNames[id],cells:['Не оценена']})));
 const gasName=g=>GASES[g]?.[0]||g;
 dl('chem-carriers',['C','H','N','O','P','S','Fe'].map(id=>[id+' · '+elementNames[id],!el[id]?'не оценено':el[id].gasSpecies?.length?el[id].gasSpecies.map(gasName).join(', '):'не выделены']));
 put('chem-stock-note','Носитель элемента ещё не делает его доступным для питания. Доступная масса для этой колонки не рассчитана.');
 put('chem-energy-note','Поток света указан над атмосферой; он не равен полезной энергии в порах. Прочерк: оценки для этого снимка нет.');
 const reading=(x,u)=>Number.isFinite(x)?unit(x,u):'—';
 dl('chem-energy',[['Падающий поток света',reading(ph?.upperWm2,'Вт/м²')],['На поверхности',reading(ph?.surfaceWm2,'Вт/м²')],['В порах грунта',reading(ph?.poreWm2,'Вт/м²')],['Химическая свободная энергия','не оценена']]);
 put('chem-flows-note',c?'Соль — условный аналог NaCl. Местное давление газа не показывает, сколько его доступно для реакции.':retro?'Для первого дня пересчитаны только фазы H₂O. Состав местных газов и раствора эта оценка не восстанавливает.':initiallyDry?'На старте жидкость и пар заданы нулём. Прочерки ниже: химического расчёта для выбранного часа нет.':'Состав раствора и парциальные давления местных газов в этой главе отдельно не рассчитаны.');
 const eff=(x,u)=>Number.isFinite(x)?num(x)+(u?' '+u:''):!c?'—':dry?'нет раствора':'не оценено';
 const gasKeys=['co2','n2','ar','o2','co',...(c?.gasPartialsMbar?.other>0?['other']:[]),'h2o'];
 dl('chem-flows',[['Жидкая вода',retro?'≈ '+reading(retro.liquid,'кг/м²')+' · ретроспективно':initiallyDry?'0 кг/м² · на старте':reading(h?.liquid,'кг/м²')],['Состояние жидкой фазы',retro?'нет раствора по оценке':initiallyDry?'нет раствора на старте':!c?'—':c.liquidState==='absent'?'нет раствора':c.liquidState==='can-retain'?'условно устойчива':'равновесие не подтверждено'],['Активность воды',eff(c?.waterActivity,'')],['Доля соли в растворе',Number.isFinite(c?.saltMassFraction)?pct(100*c.saltMassFraction):!c?'—':dry?'нет раствора':'не оценено'],['Соль на кг воды',eff(c?.saltMolKgWater,'моль/кг')],['Растворённая соль',reading(c?.dissolvedSaltKgM2,'кг/м²')],['Кислотность pH',Number.isFinite(c?.pH)?num(c.pH):'не оценена'],...gasKeys.map(id=>[(GASES[id]?.[0]||id)+' · парциальное давление',reading(c?.gasPartialsMbar?.[id],'мбар')])]);
}
