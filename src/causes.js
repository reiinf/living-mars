// Presentation of the exact current step returned by world.sample(). No simulation here.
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
export function causeView(s,region,root=document){
 const $=id=>root.getElementById(id),set=(id,text)=>{$(id).textContent=text;};
 const rate=(id,x,digits=4)=>{
   set(id,signed(x,digits));$(id).dataset.sign=x>0?'pos':x<0?'neg':'zero';
 };
 const gate=(id,pass)=>{$(id).dataset.pass=String(pass);$(id).setAttribute('aria-label',(pass?'Условие выполнено: ':'Условие не выполнено: ')+$(id).textContent);};
 const d=s.daily,r=d.regions[region],legacy=d.engine==='climate-v1',resolved=d.engine==='climate-v5',waterModel=resolved||d.engine==='climate-v4',deep=waterModel||d.engine==='climate-v3';
 set('rule-tag',resolved?'Модель V · состав атмосферы':waterModel?'Модель IV · водные колонки':legacy?'Модель I · начальная':deep?'Модель III · недра':'Модель II · циклы среды');
 const origin=$('origin-card');origin.hidden=!s.geology;
 if(s.geology){
   const g=s.geology;
   const stock=(key,value,max,flow,unit,activity)=>{
     const f=max>0?value/max:0,bar=$(key+'-bar');
     bar.max=max||1;bar.value=value;bar.setAttribute('aria-valuetext',fmt(100*f,2)+'% осталось');
     set(key+'-reserve',(value>0&&value<.01?'<0,01':fmt(value,2))+' / '+fmt(max,0)+' '+unit);
     set(key+'-ledger','За сутки: '+signed(-flow,3)+' '+unit+' · осталось '+fmt(100*f,2)+'%'+(deep?' · активность '+fmt(100*activity,1)+'%':''));
     bar.parentElement.dataset.empty=String(value===0);
   };
   stock('gas',g.gas,g.initialGas,d.volatiles,'мбар-экв.',d.gasActivity);
   stock('heat',g.heat,g.initialHeat,d.heat,'°C-экв.',d.heatActivity);
   set('geology-status',!deep?'Ранняя запись: расход восстановлен по сохранённым суточным потокам; остатки тогда ещё не ограничивали формулу.':
    g.gas===0&&g.heat===0?'Оба запаса иссякли. Дальнейшие условия определяют оставшаяся атмосфера, охлаждение и потери газа.':
    'Извлечение ограничено остатком. При остатке 25% доступность источника снижается до 50%. Давление также тормозит выход газа. Запасы не пополняются.');
 }
 rate('rate-pressure',d.pressure); rate('rate-volatiles',d.volatiles);rate('rate-pressure-loss',-(d.pressureLoss-(d.pressureEscape??0)));
 $('pressure-escape-row').hidden=!deep;rate('rate-pressure-escape',-(d.pressureEscape??0));
 $('greenhouse-label').textContent=resolved?'Условный вклад CO₂':'Вклад плотной атмосферы';
 rate('rate-temp',d.temperature);rate('rate-heat',d.heat);rate('rate-greenhouse',d.greenhouse);rate('rate-cooling',d.cooling);
 rate('rate-oxygen',d.oxygenMbar,7);rate('rate-oxygen-source',d.oxygenSource,7);rate('rate-oxygen-sink',-(d.oxygenSink-(d.oxygenEscape??0)),7);
 $('oxygen-escape-row').hidden=!deep;rate('rate-oxygen-escape',-(d.oxygenEscape??0),7);rate('rate-oxygen-share',d.oxygenPct,6);
 $('oxygen-mixing-row').hidden=!resolved;rate('rate-oxygen-mixing',d.oxygenMixingDelta??0,7);
 if(legacy){set('rate-oxygen-source','—');set('rate-oxygen-sink','—');}
 set('pressure-reason',legacy?'Ранний расчёт: выход газа из очага, без газовых реакций грунта.':
 deep?(s.geology.gas===0?'Очаг исчерпан: выход газа равен нулю.':'Выход газа зависит от остатка в недрах и ослабевает при приближении к 198 мбар.')+' Грунт связывает O₂; в космос уходит 0,045% атмосферы за сутки.':
 'Выход газа повышает давление; окисление грунта удаляет часть газа из атмосферы. В ранней модели приток ослабевает с приближением к 198 мбар.');
 set('oxygen-reason',legacy?'В ранней главе цикл кислорода ещё не рассчитывается. Парциальное давление зафиксировано на исходном уровне, поэтому доля O₂ меняется только из-за общего давления.':
 (d.oxygenSource>0?'Жизнь в увлажнённых районах преобразует часть других газов в O₂. Вклад зависит от площади живого покрова × доступной воды. Грунт поглощает часть кислорода.':'Пока нет активных влажных живых сообществ, биологический источник равен нулю. Грунт связывает часть имеющегося кислорода.')+(deep?' Часть O₂ также уходит вместе с атмосферой.':''));
 if(resolved)set('pressure-reason','Вес всей газовой смеси меняется только от переноса массы из конечных недр, связывания O₂ в грунте и выхода в космос. Уравнение теплового вклада теперь зависит от парциального давления CO₂, а не всего газа.');
 if(waterModel)set('oxygen-reason','Без подтверждённой биологии нет источника O₂. Грунт связывает следовой кислород, часть уходит вместе с атмосферой. Водяной пар местной колонки сюда не суммируется.');
 if(resolved)set('oxygen-reason','Биологического источника нет. O₂ связывается в конечном минеральном запасе и уходит в модельный внешний накопитель; при изменении молярной массы смеси меняется и его парциальное давление. Это три разных процесса.');
 set('oxygen-stock','Парциальное давление: '+fmt(s.oxygenMbar,6)+' мбар. Доля: '+fmt(s.oxygenPct,5)+(resolved?'% (мольная доля сухой смеси).':'% (O₂ / давление атмосферы).'));
 set('oxygen-formula-text',resolved?'Учёт O₂ различает вес газа в столбе и парциальное давление. Слагаемые в этой карточке — изменения парциального давления за полный шаг; масса связанного и ушедшего газа видна отдельно в составе атмосферы.':waterModel?'Жидкая H₂O и следовой O₂ — разные запасы. В четвёртой главе биогенный приток равен нулю: механика воспроизводящейся линии ещё не включена.':legacy?'В этом сохранённом раннем шаге биологический источник ещё не входит в уравнение.':
 '0,012 мбар/сут × '+fmt(100*d.wetLife,4)+'% влажного живого покрова × '+fmt(d.weather,4)+' коэффициент погоды → '+signed(d.oxygenSource,7)+' мбар O₂/сут. Источник дополнительно ограничен запасом других газов.');

 $('flow-water').dataset.active=String(s.wet>0||d.waterPp>0);$('flow-life').dataset.active=String(s.living>0||d.lifePp>0);$('flow-oxygen').dataset.active=String(d.oxygenSource>0);
 const col=s.hydrology?.sites[region];
 set('regional-condition',col?'Шаг колонки: у поверхности ≈ '+fmt(r.localPressureMbar,2)+' мбар · воздух района '+fmt(r.localTemp,1)+' °C.':
   'На расчётном шаге: '+fmt(d.pressureAfter,2)+' мбар · '+fmt(r.localTemp,1)+' °C в районе.');
 const labels=col?['Есть запас H₂O','Есть жидкая фаза','Найдена жидкая H₂O','Есть подтверждённая линия']:
   ['Давление > 12 мбар','Температура > −26 °C','Вода > 8%','Температура > −13 °C'];
 for(const [i,id] of ['gate-pressure','gate-warmth','gate-wet','gate-life-temp'].entries())set(id,labels[i]);
 if(col){
   gate('gate-pressure',col.ice+col.liquid+col.vapor>0);gate('gate-warmth',col.readiness.waterPresent);
   gate('gate-wet',col.readiness.waterPresent);gate('gate-life-temp',col.readiness.replicatorObserved);
 }else{
   gate('gate-pressure',d.pressureAfter>12);gate('gate-warmth',r.localTemp>-26);gate('gate-wet',r.waterAfter>.08);gate('gate-life-temp',r.localTemp>-13);
 }
 rate('rate-water',r.waterPp);rate('rate-water-gain',r.waterGainPp);rate('rate-water-loss',-r.waterLossPp);
 rate('rate-life',r.lifePp);rate('rate-seed',r.seedPp);rate('rate-population',r.growthPp);rate('rate-life-loss',-r.lossPp);
 if(col){
   set('water-reason','Покров описывает открытую жидкость, а не весь запас в порах. На выбранном снимке: '+col.diagnostics.reason);
   set('life-reason',(col.readiness.waterPresent?'Есть жидкая фаза, но это не доказательство жизни. ':'Жидкой фазы выше порога учёта сейчас нет. ')+
     'Условия для метаболизма и воспроизводства ещё не рассчитаны. Модель не создаёт организм, когда появляется вода.');
   return;
 }
 const waterBlocks=[];if(d.pressureAfter<=12)waterBlocks.push('атмосфера слишком разрежена');if(r.localTemp<=-26)waterBlocks.push('район слишком холодный');
 set('water-reason',waterBlocks.length?'Новое накопление равно нулю: '+waterBlocks.join(', ')+'.':
 'Условная вместимость района '+fmt(100*r.waterCap,2)+'%. Вода приближается к ней; при ухудшении условий жидкий покров сокращается; отдельный запас льда пока не рассчитан.');
 const lifeBlocks=[];if(r.waterAfter<=.08)lifeBlocks.push('воды недостаточно ('+fmt(100*r.waterAfter,2)+'%)');if(r.localTemp<=-13)lifeBlocks.push('слишком холодно');
 set('life-reason',lifeBlocks.length?'Рост равен нулю: '+lifeBlocks.join(', ')+'.'+(deep?' Холод и сухость могут сокращать живой покров и устойчивость поселений.':''):
 'Оба порога пройдены. Есть вклад первичного возникновения и роста существующих сообществ; сухость уменьшает выживший покров.'+(deep?' При охлаждении и высыхании возможны утрата покрова и поселений.':''));
}
