// Presentation of the exact current step returned by world.sample(). No simulation here.
import {startingGates} from './water-basis.js';
const fmt=(x,n)=>x.toLocaleString('ru-RU',{minimumFractionDigits:n,maximumFractionDigits:n}).replace('-','−');
export function signed(value,digits=4){
 if(!Number.isFinite(value))return '—';
 if(Object.is(value,-0)||value===0)return '0';
 const abs=Math.abs(value);
 digits=Math.min(8,Math.max(digits,Math.ceil(-Math.log10(abs))+1));
 const small=10**(-digits);
 if(abs<small)return (value<0?'−':'+')+'<'+fmt(small,digits);
 return (value<0?'−':'+')+fmt(abs,digits);
}
export function causeView(s,region,root=document,initial=null){
 const $=id=>root.getElementById(id),set=(id,text)=>{$(id).textContent=text;};
 const rate=(id,x,digits=4)=>{
   const sharp=['climate-v6','climate-v7','climate-v8','climate-v9'].includes(s.daily.engine)&&Number.isFinite(x)&&Math.abs(x)>0&&Math.abs(x)<1e-8;
   const sf=n=>String(n).replace(/[-0-9]/g,k=>({'-':'⁻',0:'⁰',1:'¹',2:'²',3:'³',4:'⁴',5:'⁵',6:'⁶',7:'⁷',8:'⁸',9:'⁹'})[k]);
   const [mantissa,exponent]=sharp?Math.abs(x).toExponential(2).split('e'):[];
   set(id,sharp?(x<0?'−':'+')+mantissa.replace('.',',')+'×10'+sf(Number(exponent)):signed(x,digits));$(id).dataset.sign=!Number.isFinite(x)?'unknown':x>0?'pos':x<0?'neg':'zero';
 };
 const gate=(id,pass,origin)=>{const label=origin??(pass==null?'Не оценено':pass?'Подтверждено моделью':'Не подтверждено моделью');$(id).dataset.pass=pass==null?'unknown':String(pass);$(id).title=label;$(id).setAttribute('aria-label',$(id).textContent+': '+label);};
 const d=s.daily,r=d.regions[region],legacy=d.engine==='climate-v1',selective=['climate-v6','climate-v7','climate-v8','climate-v9'].includes(d.engine),resolved=d.engine==='climate-v5'||selective,waterModel=resolved||d.engine==='climate-v4',deep=waterModel||d.engine==='climate-v3';
 set('causal-step-label','Полный расчётный шаг дня '+(s.day+1)+' (24 ч модели), а не накопленный итог прошедших часов.');
 const stockText=(x,digits)=>!Number.isFinite(x)?'—':x>0&&x<10**(-digits)?'<'+fmt(10**(-digits),digits):fmt(x,digits);
 set('pressure-current',stockText(s.pressure,2)+' мбар');
 set('temperature-current',stockText(s.temp,1)+' °C');
 set('oxygen-current',stockText(s.oxygenPct*10000,2));
 set('rule-tag',d.engine==='climate-v9'?'Модель IX · тепло и фазы воды':d.engine==='climate-v8'?'Модель VIII · CO₂ и связывание O₂':d.engine==='climate-v7'?'Модель VII · раствор NaCl с начала':selective?(s.atmosphere.fromDay===0?'Модель VI · с начала':'Модель VI · выборочная утечка'):resolved?'Модель V · состав атмосферы':waterModel?'Модель IV · водные колонки':legacy?'Модель I · начальная':deep?'Модель III · недра':'Модель II · циклы среды');
 const origin=$('origin-card');origin.hidden=!s.geology;
 if(s.geology){
   const g=s.geology;
   const stock=(key,value,max,flow,unit,activity)=>{
     const f=max>0?value/max:0,bar=$(key+'-bar');
     bar.max=max||1;bar.value=value;bar.setAttribute('aria-valuetext',fmt(100*f,2)+'% осталось');
     set(key+'-reserve',(value>0&&value<.01?'<0,01':fmt(value,2))+' / '+fmt(max,0)+' '+unit);
     set(key+'-ledger','На полный шаг: '+signed(-flow,3)+' '+unit+' · осталось на снимке '+fmt(100*f,2)+'%\nАктивность в начале шага: '+(deep?fmt(100*activity,1)+'%':'—'));
     bar.parentElement.dataset.empty=String(value===0);
   };
   stock('gas',g.gas,g.initialGas,d.volatiles,'мбар-экв.',d.gasActivity);
   stock('heat',g.heat,g.initialHeat,d.heat,'°C-экв.',d.heatActivity);
   set('geology-status',!deep?'Ранняя запись: расход восстановлен по сохранённым суточным потокам; остатки тогда ещё не ограничивали формулу.':
    g.gas===0&&g.heat===0?'Оба запаса иссякли. Дальнейшие условия определяют оставшаяся атмосфера, охлаждение и потери газа.':
    'Извлечение ограничено остатком. При остатке 25% доступность источника снижается до 50%. Давление также тормозит выход газа. Запасы не пополняются.');
 }
 rate('rate-pressure',d.pressure); rate('rate-volatiles',d.volatiles);rate('rate-pressure-loss',legacy?undefined:-(d.pressureLoss-(d.pressureEscape??0)));
 set('pressure-escape-label',selective?'Уход в космос: учтённые каналы':'Уход газа в космос');
 set('oxygen-escape-label',selective?'Вклад утечки других газов в pO₂':'Уход O₂ в космос');
 rate('rate-pressure-escape',deep?-d.pressureEscape:undefined);
 $('greenhouse-label').textContent=['climate-v8','climate-v9'].includes(d.engine)?'Отклик на CO₂, '+(d.greenhouseCO2Mbar>=6 && d.greenhouseCO2Mbar<=100?'в диапазоне расчёта':'вне диапазона: прежний наклон'):'Удержание тепла атмосферой';
 rate('rate-temp',d.temperature);rate('rate-heat',d.heat);rate('rate-greenhouse',d.greenhouse);rate('rate-cooling',d.cooling);
 rate('rate-oxygen',d.oxygenMbar,7);rate('rate-oxygen-source',d.oxygenSource,7);rate('rate-oxygen-sink',legacy?undefined:-(d.oxygenSink-(d.oxygenEscape??0)),7);
 rate('rate-oxygen-escape',deep?-d.oxygenEscape:undefined,7);rate('rate-oxygen-share',d.oxygenPct,6);
 rate('rate-oxygen-mixing',resolved?d.oxygenMixingDelta:undefined,7);
 if(selective){
   set('pressure-reason','Выход газа зависит от остатка в недрах и замедляется возле 198 мбар. Грунт связывает O₂. Для космоса учитывается лишь часть каналов утечки: CO₂, CO, N₂ и Ar, а не процент от всей атмосферы.');
   set('oxygen-reason',['climate-v8','climate-v9'].includes(d.engine)?'Связывание O₂ использует прежний условный сухой коэффициент (1,5% доступного запаса за сутки), а не среднюю влажность трёх местных колонок. Это не измеренная скорость. Прямой уход молекул O₂ не рассчитан.':'Прямой уход из запаса O₂ не рассчитан. Минералы продолжают связывать O₂. Его парциальное давление меняется также при изменении состава смеси, даже если молекула O₂ никуда не ушла.');
 }else if(resolved){
   set('pressure-reason','В этой главе из недр выходит конечный запас. Грунт связывает O₂; в космос за модельные сутки передаётся по 0,045% остатка каждого газа после дегазации и связывания. Это старое сценарное правило, а не наблюдение.');
   set('oxygen-reason','Грунт связывает часть O₂. Остаток участвует в общем правиле утечки; на парциальное давление влияет и меняющийся состав смеси.');
 }else if(legacy){
   set('pressure-reason',s.geology?.gas===0?'Запас в недрах исчерпан; нового газа оттуда нет.':'Глава I прибавляла только газ из недр. Связывание и утечка не входили в её баланс. Дата первого числа — начало учёта, а не событие на планете.');
   set('oxygen-reason','O₂ задан с начала. В главе I его парциальное давление сохранялось, а доля падала от разбавления. Отдельные потери появились в расчёте, не обязательно на самой планете.');
 }else{
   set('pressure-reason',deep?(s.geology.gas===0?'Очаг исчерпан: выход газа равен нулю.':'Выход газа зависит от остатка в недрах и ослабевает при приближении к 198 мбар.')+' Грунт связывает O₂; в космос уходит 0,045% атмосферы за сутки.':'Выход газа повышает давление; окисление грунта удаляет часть газа из атмосферы. Приток ослабевает с приближением к 198 мбар.');
   set('oxygen-reason',waterModel?'Источника O₂ нет. Грунт связывает кислород, часть уходит вместе с атмосферой. Водяной пар местной колонки сюда не суммируется.':(d.oxygenSource>0?'Модель влажного живого покрова преобразует часть других газов в O₂.':'Нет активного влажного живого покрова: биологический источник равен нулю.')+' Грунт связывает часть кислорода.'+(deep?' Часть O₂ также уходит вместе с атмосферой.':''));
 }
 set('oxygen-stock','Парциальное давление: '+stockText(s.oxygenMbar,6)+' мбар. Молярная доля: '+stockText(s.oxygenPct,6)+'% (ppm — миллионные доли).');
 set('oxygen-formula-text',(legacy||resolved)?'Фототрофы не добавляют O₂ в этом расчёте: источник равен нулю. Прочерк у потерь означает, что отдельного расчёта не было.':waterModel?'Жидкая H₂O и следовой O₂ — разные запасы. В четвёртой главе биогенный приток равен нулю: механика воспроизводящейся линии ещё не включена.':
 '0,012 мбар/сут × '+fmt(100*d.wetLife,4)+'% влажного живого покрова × '+fmt(d.weather,4)+' коэффициент погоды → '+signed(d.oxygenSource,7)+' мбар O₂/сут. Источник дополнительно ограничен запасом других газов.');

 // Highlight observed states, never the closing state of the not-yet-completed daily step.
 $('flow-water').dataset.active=String(s.wet>0);$('flow-life').dataset.active=String(s.living>0);$('flow-oxygen').dataset.active=String(s.living>0&&s.wet>0&&d.oxygenSource>0);
 const col=s.hydrology?.sites[region];
 set('water-current',col?'Открытая влажная площадь колонки: '+stockText(100*col.coverage,2)+'%.':'Влажная площадь района: '+stockText(100*s.sites[region].water,2)+'% (ранняя модель площади).');
 const c=col?.diagnostics;
 set('water-phases-current',col?'Жидкий раствор: '+stockText(col.liquid,4)+' кг/м² · в порах: '+stockText(c.poreRetainedKgM2,4)+' · вне пор: '+stockText(c.exposedLiquidKgM2,4)+' кг/м².':'Массы жидкой воды по фазам не рассчитаны.');
 set('regional-condition',col?'В выбранный момент у колонки ≈ '+fmt(col.diagnostics.localPressureMbar,2)+' мбар · среда '+fmt(col.diagnostics.localTempC,1)+' °C.'+(col.numericalBoundary?' Тепло и фазы рассчитаны до этого момента при постоянной границе суток: '+fmt(col.numericalBoundary.temperatureC,1)+' °C, '+fmt(col.numericalBoundary.pressureMbar,2)+' мбар.':''):'На снимке по планете '+fmt(s.pressure,2)+' мбар · T района на шаге '+fmt(r.localTemp,1)+' °C.');
 // The questions stay put. Old area thresholds are not evidence of solvent mass
 // or a replicator; their historical values remain in the explanation below.
 const ids=['gate-pressure','gate-warmth','gate-wet','gate-life-temp'];
 const fields=['Запас H₂O','Жидкая фаза','Жидкая среда','Воспроизводящаяся линия'];
 const checks=col?[col.ice+col.liquid+col.vapor>0,col.readiness.waterPresent,col.readiness.waterPresent,col.readiness.replicatorObserved]:startingGates(initial,s.sites[region]);
 const why=!col&&initial?['Исходный запас H₂O задан сценарием','На старте жидкость не задана; это не измерение на дату','На старте жидкая среда не задана; это не измерение на дату','Признаков самовоспроизведения нет']:null;
 for(let i=0;i<ids.length;i++){set(ids[i],fields[i]);gate(ids[i],checks[i],checks[i]!=null?why?.[i]:null);}
 rate('rate-water',r.waterPp);rate('rate-water-gain',r.waterGainPp);rate('rate-water-loss',-r.waterLossPp);
 rate('rate-life',r.lifePp);rate('rate-seed',r.seedPp);rate('rate-population',r.growthPp);rate('rate-life-loss',-r.lossPp);
 if(col){
   set('water-reason','Суточная скорость выше относится к открытой площади колонки; отметка «Жидкая фаза» учитывает также раствор в порах. '+col.diagnostics.reason);
   set('life-reason',(col.readiness.waterPresent?'Есть жидкая фаза, но это не доказательство жизни. ':'Жидкой фазы выше порога учёта сейчас нет. ')+
     'Условия для метаболизма и воспроизводства ещё не рассчитаны. Модель не создаёт организм, когда появляется вода.');
   return;
 }
 if(initial&&s.sites[region].water===0&&s.sites[region].life===0){
   set('water-reason','Исходный запас: '+initial.ice+' кг/м² льда. Жидкость и пар на старте равны нулю. Эта глава считала влажную площадь, не массы фаз по дням.');
   set('life-reason','Живой покров равен нулю. Ни жидкая среда на старте, ни воспроизводящаяся линия не подтверждены. Один запас льда не означает, что появилась жизнь.');
   return;
 }
 const waterBlocks=[];if(d.pressureAfter<=12)waterBlocks.push('атмосфера слишком разрежена');if(r.localTemp<=-26)waterBlocks.push('район слишком холодный');
 set('water-reason',waterBlocks.length?'Ранняя модель площади: нужны более 12 мбар и −26 °C. На расчётном шаге '+waterBlocks.join(', ')+'. Массы фаз не считались.':
 'Условная вместимость района '+fmt(100*r.waterCap,2)+'%. Вода приближается к ней; при ухудшении условий жидкий покров сокращается; отдельный запас льда пока не рассчитан.');
 const lifeBlocks=[];if(r.waterAfter<=.08)lifeBlocks.push('воды недостаточно ('+fmt(100*r.waterAfter,2)+'%)');if(r.localTemp<=-13)lifeBlocks.push('слишком холодно');
 set('life-reason',lifeBlocks.length?'По раннему правилу нужны влажная площадь выше 8% и температура выше −13 °C. На расчётном шаге '+lifeBlocks.join(', ')+'.'+(deep?' Холод и сухость могут сокращать живой покров и устойчивость поселений.':''):
 'Оба порога пройдены. Есть вклад первичного возникновения и роста существующих сообществ; сухость уменьшает выживший покров.'+(deep?' При охлаждении и высыхании возможны утрата покрова и поселений.':''));
}
