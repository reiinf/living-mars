// Read-only instruments. The selected frame is their only state source; a missing
// reservoir is an unknown quantity, never a zero reconstructed from later chapters.
import {SITES} from './world.js';
import {openAtmosphere,diagnoseAtmosphere} from './atmosphere.js';
import {HYDROLOGY_SITES} from './hydrology.js';
import {chemistryInventoryContext} from './chemistry-scenarios.js';
// First published informational estimate: 0.7.1 commit 2fd2f5a46907e80d2f858d33836e871ef17a277f
// (GitHub commit timestamp, not an asserted GitHub Pages deployment instant).
// This is an observation-availability boundary, not a physical chapter change.
// The same selected moment has the same knowledge in live, archive and playback.
export const ESTIMATE_AVAILABLE_FROM=Date.parse('2026-12-26T04:42:17Z');
export function scenarioPreview(s,v){
 if(!Number.isFinite(v?.ms)||v.ms<ESTIMATE_AVAILABLE_FROM||s.day!==0||s.daily.engine!=='climate-v1'||!s.geology||s.atmosphere||s.hydrology)return null;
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
 const max=Math.max(0,...pairs.map(p=>Math.abs(p[1])));pairs.forEach((p,i)=>{const r=m.rows[i];set(r.text,signed(p[1]));r.row.dataset.sign=p[1]<0?'neg':p[1]>0?'pos':'zero';r.fill.style.width=(max>0?100*Math.abs(p[1])/max:0)+'%';});
}
function reasonForOxygen(d){
 if(d.engine==='climate-v1')return 'В этой главе парциальное давление O₂ постоянно: его доля меняется лишь потому, что меняется общее давление.';
 const dp=d.oxygenMbar,share=d.oxygenPct;
 if(dp===0&&share===0)return 'Оба показателя остаются неизменными за расчётные сутки.';
 if(dp===0)return 'Парциальное давление O₂ не изменяется. Доля меняется из-за изменения общего давления.';
 if(dp<0&&share>0)return 'Парциальное давление кислорода падает, но его доля растёт: общее давление смеси убывает ещё быстрее.';
 if(dp>0&&share<0)return 'Парциальное давление кислорода растёт, но доля падает: давление всей смеси увеличивается быстрее.';
 if(dp<0)return 'Парциальное давление O₂ уменьшается. Это не просто изменение процента: меняется и его вклад в давление.';
 return 'Парциальное давление O₂ увеличивается. Это не само по себе свидетельство возникновения живых организмов.';
}
export function renderAtmosphere(s,v){
 const atm=s.atmosphere,d=s.daily,a=atm?.diagnostics?.species,preview=scenarioPreview(s,v),mixSpecies=a||preview?.species;
 const panel=$('atmosphere');panel.dataset.record=a?'species':preview?'estimate':'partial';put('air-time',moment(v));
 put('air-total',fixed.format(s.pressure));put('air-mode',a?'Состав газовой смеси':preview?'Начальная оценка состава':'Что известно в этой главе');
 $('air-preview').hidden=!preview;
 const rows=mixSpecies?species.filter(k=>k!=='other'||mixSpecies[k]?.partialMbar>0).map(id=>({id,name:GASES[id][0]+' · '+GASES[id][1],partial:id==='o2'?s.oxygenMbar:mixSpecies[id].partialMbar,share:id==='o2'?s.oxygenPct:100*mixSpecies[id].moleFraction,estimate:Boolean(preview&&id!=='o2')})): [
  {id:'o2',name:'O₂ · Кислород',partial:s.oxygenMbar,share:s.oxygenPct},
  {id:'unknown',name:GASES.unknown[1],partial:Math.max(0,s.pressure-s.oxygenMbar),share:Math.max(0,100-s.oxygenPct)}];
 mix(rows);table('air-composition',['Газ','мбар','Молярная доля'],rows.map(r=>({...r,cells:[(r.estimate?'≈':'')+num(r.partial),(r.estimate?'≈':'')+pct(r.share)]})),'gas');
 put('air-note',a?'Разбиение смеси — расчётное приближение, основанное на исследованных газах Марса. Неучтённые следовые газы не восстановлены. Средняя молярная масса: '+unit(atm.diagnostics.meanMolarMass,'г/моль')+'.':preview?'Общее давление и парциальное давление O₂ взяты из выбранного снимка. Знак ≈ означает начальное допущение: остальные газы разделены по относительным долям исследованных газов настоящего Марса с сохранением общего давления. Оценка доступна с 26.12.2026 04:42:17 UTC (момент фиксации версии 0.7.1); это не раздельный учёт запасов или потоков.':'Здесь O₂ учитывается отдельно. Остаток нельзя разложить на CO₂, N₂ и другие газы задним числом: их запасы эта глава не различала. Остальные газы — известный общий вклад, а не известный состав.');
 put('air-o2-partial',num(s.oxygenMbar));put('air-o2-percent',num(s.oxygenPct));
 put('air-o2-delta',signed(d.oxygenMbar)+' мбар/сут');put('air-o2-percent-delta',signed(d.oxygenPct)+' п.п./сут · '+signed(d.oxygenPct*10000)+' ppm/сут');
 put('air-oxygen-reason',reasonForOxygen(d)+(a?' Изменение парциального давления в этой модели включает изменение молярной массы всей смеси; это не прямое измерение массы O₂.':''));
 const escape=d.pressureEscape??0;
 let pairs=a?[
  ['Выход из недр',sum(atm.flows.degassed)],['Связывание грунтом',-sum(atm.flows.bound)],['Уход в космос',-sum(atm.flows.escaped)]
 ]:[['Выход из недр',d.volatiles],['Поглощение грунтом',-(d.pressureLoss-escape)],...(d.pressureEscape===undefined?[]:[['Уход в космос',-escape]])];
 budget(pairs);put('air-net',signed(d.pressure)+' мбар/сут');
 put('air-ledger-note',a?'Строки: изменение массы столба газа в мбар-экв. за сутки. Сумма равна изменению общего давления. Для отдельного газа мбар-экв. массы не равен парциальному давлению.':preview?'Показаны действующие потоки давления за полные сутки. Оценка состава выше пока не разделяет эти суточные потоки по газам.':'Показаны потоки в уравнениях этой главы за полные сутки. Неизвестный состав не позволяет разделить их по газам.');
 $('air-fluxes').hidden=$('air-reservoirs').hidden=$('air-retention').hidden=!a;
 if(!a){clear(['air-flow-table','air-reservoirs','air-warming-table','air-warming-note']);return;}
 dl('air-reservoirs',[[ 'Остаток в недрах',unit(atm.diagnostics.totals.deep,'мбар-экв.')],['Связано в грунте',unit(atm.diagnostics.totals.bound,'мбар-экв.')],['Ушло в космос',unit(atm.diagnostics.totals.escaped,'мбар-экв.')],['Остаток способности связывать O₂',unit(atm.diagnostics.oxygenBindingRemainingMbarEq,'мбар-экв.')]]);
 table('air-flow-table',['Газ','Из недр','Связано','Ушло'],species.filter(id=>id!=='other'||(a[id]?.weightMbarEq>0)).map(id=>({id,name:GASES[id][0],cells:[signed(atm.flows.degassed[id]),signed(-atm.flows.bound[id]),signed(-atm.flows.escaped[id])]})));
 dl('air-warming-table',[[ 'CO₂ в выбранный момент',unit(a.co2.partialMbar,'мбар')],['CO₂ в условии суточного расчёта',unit(d.greenhouseCO2Mbar,'мбар')],['Исходный эталон CO₂',unit(d.greenhouseReferenceCO2Mbar,'мбар')],['Тепловой вклад за сутки',signed(d.greenhouse)+' °C']]);
 put('air-warming-note','В этой главе только парциальное давление CO₂ определяет условную прибавку тепла. Азот и аргон вносят вклад в давление, но отдельные тепловые коэффициенты для них не рассчитаны. Это приближение, не радиационный расчёт атмосферы с облаками и спектром поглощения.');
}
const gates=[['Жидкая среда','Вода или другой растворитель делает возможной подвижность реагентов.'],['Доступные вещества','Нужны строительные элементы; наличия газов и минералов недостаточно.'],['Свободная энергия','Тепло, свет и химический градиент различаются ещё и возможностью совершать полезную работу.'],['Воспроизводящаяся линия','Нужен механизм устойчивой передачи наследуемых признаков.']];
function factors(details){const el=$('chem-factors');let m=structures.get(el);if(!m){m=gates.map(([title,note],i)=>{const row=elem('article',null,'chem-factor'),head=elem('span',String(i+1).padStart(2,'0'),'factor-index'),name=elem('h4',title),status=elem('strong',null,'factor-status'),p=elem('p');row.append(head,name,status,p);return {row,status,p,note};});el.replaceChildren(...m.map(q=>q.row));structures.set(el,m);}
 details.forEach((d,i)=>{m[i].row.dataset.result=d[0];set(m[i].status,d[1]);set(m[i].p,d[2]||m[i].note);});
}
const elementNames={C:'Углерод',N:'Азот',P:'Фосфор',S:'Сера',Fe:'Железо',H:'Водород',O:'Кислород'};
let chemReferenceKey='';
function renderChemReference(c,i){
 const q=chemistryInventoryContext(c),key=i+':'+JSON.stringify(q.rows.map(x=>x.localGasSpecies));
 $('chem-reference').dataset.localObserved=String(q.observed);
 if(key===chemReferenceKey)return;chemReferenceKey=key;
 const frag=document.createDocumentFragment();
 for(const x of q.rows){
  const article=elem('article',null,'chem-reference-row');article.dataset.element=x.element;
  const label=elem('h4',x.element+' · '+x.label),p=elem('p',x.realMarsCarrier+'. '+x.limitation),link=elem('a',x.sourceTitle+' ↗');link.href=x.sourceUrl;
  const local=x.localGasSpecies===null?'Носители в газах выбранного снимка не разделены.':x.localGasSpecies.length?'Газовые формы модели: '+x.localGasSpecies.map(g=>GASES[g]?.[0]||g).join(', ')+'.':'Из известных газов выбранного снимка носитель не выделен; другие формы неизвестны.';
  const state=elem('p',local+' Доступность местного вещества не установлена.','chem-local-unknown');
  article.append(label,p,link,state);frag.append(article);
 }
 $('chem-reference-rows').replaceChildren(frag);
}
export function renderChemistry(s,v,i){
 const h=s.hydrology?.sites?.[i],c=s.geochemistry?.sites?.[i],r=h?.readiness,ph=c?.photons;
 $('chemistry').dataset.record=c?'chemistry':h?'water':'profile';put('chem-region',SITES[i].name);put('chem-time',moment(v));
 const dry=h&&h.liquid===0;
 put('chem-intro',c?'Диагностика состава и физических ограничений в выбранной точке. Количества веществ в газах и жидкости не дают автоматической оценки, доступны ли они живому организму.':'Для жизни недостаточно нагреть грунт и найти воду. Нужны доступные вещества, источник свободной энергии и переход к самовоспроизведению.');
 factors([
  !h?['unknown','Не оценена','В расчёте этой главы не определена масса жидкого растворителя.']:dry?['absent','Нет жидкой H₂O','Вода может сохраняться в виде льда или пара, но раствора сейчас нет.']:['present',r?.waterPresent?'Обнаружена в модели':'Следовая жидкая фаза',unit(h.liquid,'кг/м²')+' жидкой воды; пригодность раствора не следует из его массы.'],
  ['unknown','Не оценены',c?'Углерод, азот, фосфор, сера и другие элементы не считаются доступными без модели химического обмена.':null],
  ['unknown','Не оценена',c?'Прямой падающий солнечный поток вычислен, но его поглощение, доступный химический градиент и полезная работа ещё не рассчитаны.':null],
  ['unknown','Нет подтверждения',s.living>0&&!c?'В ранней модели записан живой покров, но механизм наследования и воспроизведения не моделировался.':'Модель этой области не подтверждает зарождение или воспроизведение линии. Жидкая вода сама по себе этого не доказывает.']
 ]);
 $('chem-active').hidden=!c;
 put('chem-verdict',c?'Обитаемость остаётся неопределённой. Эта диагностика не присваивает балл жизни и не предсказывает дату её зарождения.':h?'Запасы воды учтены. Питательная среда и полезная энергия для химических реакций пока не оценены.':(s.living>0?'Ранний расчёт живого покрова сохранился. ':'Живой покров в этом снимке отсутствует. ')+'Химический паспорт и расчёт доступной энергии в этой главе отсутствуют.');
 renderChemReference(c,i);
 if(!c){clear(['chem-stocks','chem-energy','chem-flows','chem-stock-note','chem-energy-note','chem-flows-note']);return;}
 put('chem-stock-note','Рассчитаны условные носители элементов, но не доли, доступные метаболизму. Минералы могут оставаться нерастворимыми, а реакции — энергетически недоступными.');
 const el=Object.entries(c.elements||{});table('chem-stocks',['Элемент','Доступность'],el.map(([id,e])=>({id,name:id+' · '+(elementNames[id]||e.label||id),cells:[(e.status==='unknown'?'Не оценена. ':'Не установлена. ')+(e.reason||'')+(e.gasSpecies?.length?' Газовые формы в модели: '+e.gasSpecies.map(g=>GASES[g]?.[0]||g).join(', ')+'.':'')]})));
 put('chem-energy-note','Солнечный поток — геометрическая оценка прямого света на горизонтальную поверхность на верхней границе атмосферы, на среднем расстоянии Марса от Солнца. Это не энергия, доступная реакциям в грунте.');
 dl('chem-energy',[[ 'Падающий поток света',unit(ph?.upperWm2,'Вт/м²')],['На поверхности',unit(ph?.surfaceWm2,'Вт/м²')],['В порах грунта',unit(ph?.poreWm2,'Вт/м²')],['Химическая свободная энергия','не оценена']]);
 put('chem-flows-note','Соль — условный эквивалент NaCl, не измеренный состав марсианской соли. Местные парциальные давления основаны на смешении сухих газов и водяного пара; они не описывают газовые запасы, доступные реакциям.');
 const eff=(x,u)=>Number.isFinite(x)?num(x)+(u?' '+u:''):dry?'нет раствора':'не оценено';
 dl('chem-flows',[[ 'Жидкая вода',unit(h?.liquid,'кг/м²')],['Состояние жидкой фазы',c.liquidState==='absent'?'нет раствора':c.liquidState==='can-retain'?'условно устойчива':'равновесие не подтверждено'],['Активность воды',eff(c.waterActivity,'')],['Доля соли в растворе',Number.isFinite(c.saltMassFraction)?pct(100*c.saltMassFraction):dry?'нет раствора':'не оценено'],['Соль на кг воды',eff(c.saltMolKgWater,'моль/кг')],['Растворённая соль',unit(c.dissolvedSaltKgM2,'кг/м²')],['Кислотность pH',num(c.pH)==='—'?'не оценена':num(c.pH)],...Object.entries(c.gasPartialsMbar||{}).filter(([id,x])=>x>0||id!=='other').map(([id,x])=>[(GASES[id]?.[0]||id)+' · парциальное давление',unit(x,'мбар')])]);
}
