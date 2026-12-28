// One public world; no per-visitor state and no server ticks. Read README before extending.
import {atmosphere,localStep,oxygenAt,mean} from './climate.js';
import {volcanicAtmosphere,volcanicLocalStep,spendGeology} from './geology.js';
import {openingColumn,localWaterStep,observeWater,LIQUID_REPORT_FLOOR} from './hydroclimate.js';
import {resolvedAirStep} from './airclimate.js';
import {openAtmosphere,observeAtmosphere} from './atmosphere.js';
import {diagnoseGeochemistry} from './geochemistry.js';
import {solarAt} from './solar.js';
export const DAY = 86_400_000;
export const clamp = (x, a, b) => Math.min(b, Math.max(a, x));
export const mix = (a,b,f) => a+(b-a)*f;
export const SITES = Object.freeze([
  {id:'valles', name:'Долины Маринер', kind:'Система каньонов', lat:-13.9, lon:-58.6, warmth:18, basin:.73, numeral:'01', description:'На экваторе кора разошлась на тысячи километров. В модели стены каньонов укрывают первые влажные ниши.', source:'https://planetarynames.wr.usgs.gov/Feature/6288'},
  {id:'hellas', name:'Равнина Эллада', kind:'Ударная впадина', lat:-42.4, lon:70.5, warmth:22, basin:1, numeral:'02', description:'Дно древней ударной впадины лежит глубже окружающих равнин. Здесь модели легче удержать воду.', source:'https://planetarynames.wr.usgs.gov/Feature/2432'},
  {id:'olympus', name:'Гора Олимп', kind:'Щитовой вулкан', lat:18.4, lon:-134, warmth:-12, basin:.14, numeral:'03', description:'Вулкан поднимается над плато Фарсида. Его холодные склоны дольше остаются сухими, даже когда низины уже меняются.', source:'https://planetarynames.wr.usgs.gov/Feature/4453'}
]);
export const GENESIS_ENTRY = {day:0,key:'genesis',title:'Начало отсчёта',text:'Исходный снимок: холодная сухая поверхность, полярный лёд и тонкая атмосфера. У модели пока нет биосферы.'};
export const STAGES = [
  {code:'I',name:'Минеральная эпоха',subtitle:'На поверхности нет жизни. Первой меняется атмосфера.'},
  {code:'II',name:'Эпоха оттепели',subtitle:'В защищённых низинах вода начинает задерживаться на поверхности.'},
  {code:'III',name:'Живая кромка',subtitle:'Там, где сохраняется влага, возникли первые внеземные сообщества.'},
  {code:'IV',name:'Эпоха связей',subtitle:'Сообщества образуют устойчивые поселения. Архитектуру этой жизни ещё предстоит узнать.'}
];
const stageOf=sites=>sites.some(x=>x.settled)?3:sites.some(x=>x.life>=.01)?2:sites.some(x=>x.water>=.025)?1:0;
const noise=(seed,day,i)=>{let n=Math.imul(seed+day*101+i*113,0x45d9f3b); n=Math.imul(n^(n>>>16),0x45d9f3b); return ((n^(n>>>16))>>>0)/4294967296;};
function check(w) {
  if(w?.schema!==1 || typeof w.worldId!=='string' || !Number.isInteger(w.seed) || !Number.isFinite(Date.parse(w.epoch)) ||
    !w.epoch.endsWith('Z') || !Number.isFinite(w.genesis?.temperatureC) || !Number.isFinite(w.genesis.pressureMbar) || w.genesis.pressureMbar<=0 ||
    !Array.isArray(w.chapters) || w.chapters[0]?.fromDay!==0) throw Error('Некорректная запись мира');
  const revisionEngine={'resolved-genesis-v1':'climate-v6','nacl-genesis-v1':'climate-v7','co2-dry-reference-genesis-v1':'climate-v8'};
  if(w.chapters.some(c=>c.engine==='climate-v8') && (w.historyRevision!=='co2-dry-reference-genesis-v1' || w.chapters.length!==1))throw Error('Для VIII нужен единый расчёт с начала');
  if((w.historyRevision!==undefined&&(!Object.hasOwn(revisionEngine,w.historyRevision)||revisionEngine[w.historyRevision]!==w.chapters[0]?.engine))||(w.chapters.some(c=>c.engine==='climate-v7')&&(w.historyRevision!=='nacl-genesis-v1'||w.chapters.length!==1)))throw Error('Некорректная редакция архива');
  const engines=['climate-v1','climate-v2','climate-v3','climate-v4','climate-v5','climate-v6','climate-v7','climate-v8'];
  let last=-1, revision=0,previous=null; const ids=new Set();
  if(w.geology&&![w.geology.gasMbarEq,w.geology.heatDegreeEq].every(x=>Number.isFinite(x)&&x>=0))throw Error('Некорректный запас недр');
  for(const c of w.chapters){
    const v=engines.indexOf(c.engine);
    // VI either starts from genesis or makes a forward-only V5 handoff with the same sources.
    const unsafeHandoff=v===5&&previous&&(previous.engine!=='climate-v5'||c.heat!==previous.heat||c.volatiles!==previous.volatiles);
    if(!c.id||ids.has(c.id)||v<revision||unsafeHandoff||(v>=2&&!w.geology)||!Number.isInteger(c.fromDay)||c.fromDay<=last ||
    ![c.heat,c.volatiles].every(k=>Number.isFinite(k)&&k>=0&&k<=3))throw Error('Некорректная глава');ids.add(c.id);last=c.fromDay;revision=v;previous=c;}
}
export function createWorld(spec){
  check(spec);
  const w=JSON.parse(JSON.stringify(spec)), epoch=Date.parse(w.epoch);
  const start={day:0,temp:w.genesis.temperatureC,pressure:w.genesis.pressureMbar,oxygenMbar:w.genesis.pressureMbar*.0013,sites:SITES.map(()=>({water:0,life:0,complexity:0,settled:false})),stage:0};
  if(w.geology)start.geology={gas:w.geology.gasMbarEq,heat:w.geology.heatDegreeEq};
  // Opening stocks of the recalculated canonical world are assigned exactly once.
  // The original scalar genesis, scenario ice, salt and geological budgets are unchanged.
  // In legacy worlds with a later ledger the old migration path remains untouched.
  if(['climate-v6','climate-v7','climate-v8'].includes(w.chapters[0].engine)){
    start.gasState=openAtmosphere(start.pressure,start.oxygenMbar,start.geology.gas);
    start.sites=start.sites.map((s,i)=>({...s,column:openingColumn(s,SITES[i],0,start.temp)}));
  }
  const frames=[start],notes=[GENESIS_ENTRY],seen=new Set(['genesis']);
  function record(day,key,title,text){if(!seen.has(key)){notes.push({day,key,title,text});seen.add(key);}}
  const chapter=day=>w.chapters.filter(c=>c.fromDay<=day).at(-1);
  const dailyWeather=d=>.88+.16*noise(w.seed,d,4)+.04*Math.sin(d*.27);
  const isResolved=c=>['climate-v5','climate-v6','climate-v7','climate-v8'].includes(c.engine),isWater=c=>c.engine==='climate-v4'||isResolved(c),isDeep=c=>c.engine==='climate-v3'||isWater(c);
  const waterFrom=w.chapters.find(isWater)?.fromDay,atmosphereFrom=w.chapters.find(isResolved)?.fromDay;
  const airStep=(s,c,weather)=>isResolved(c)?resolvedAirStep(s,c,weather,w.geology):isDeep(c)?volcanicAtmosphere(s,c,weather,w.geology):atmosphere(s,c,weather);
  const habitat=(c,s,i,temp,pressure,meanMolarMass)=>isWater(c)?
    localWaterStep(s.sites[i],SITES[i],s.day,s.temp,temp,pressure,meanMolarMass,(c.engine==='climate-v7'||c.engine==='climate-v8')?'bodnar-1993':undefined):
    (isDeep(c)?volcanicLocalStep:localStep)(s.sites[i],SITES[i],s.day+1,temp,pressure);
  function tick(s){
    const c=chapter(s.day), d=s.day+1, weather=dailyWeather(d);
    const air=airStep(s,c,weather),{pressure,temp,oxygenMbar}=air,geology=spendGeology(s.geology,air);
    if(air.gasState)geology.gas=air.gasDiagnostics.totals.deep;
    const sites=s.sites.map((old,i)=>{
      const geo=SITES[i],x=habitat(c,s,i,temp,pressure,air.meanMolarMass),{water,life,complexity,settled}=x;
      if(x.column&&x.opening.liquid<LIQUID_REPORT_FLOOR&&x.column.liquid>=LIQUID_REPORT_FLOOR)
        record(d,'column-liquid-'+i,'Жидкая фаза: '+geo.name,'В конце расчётных суток появилась различимая масса жидкой H₂O в модельной колонке. Это не наблюдение жизни или озера.');
      if(water>=.025&&old.water<.025)record(d,'wet-'+i,x.column?'Открытое увлажнение: '+geo.name:'Вода: '+geo.name,
        x.column?'В расчётной колонке вода достигла 2,5% открытой площади на условном квадратном метре. Распространение дальше этой точки неизвестно.':
        'В модели вода впервые удержалась в заметной части этой области.');
      if(life>=.01&&old.life<.01)record(d,'life-'+i,'Первая колония: '+geo.name,'Влажная ниша поддерживает самостоятельное нечеловеческое сообщество.');
      if(settled&&!old.settled)record(d,'city-'+i,'Поселение: '+geo.name,'Длительное соседство сообществ привело к появлению устойчивой сети построек.');
      if(isDeep(c)&&old.settled&&!settled)record(d,'city-lost-'+i,'Поселение оставлено: '+geo.name,'Вода, тепло или устойчивость сообщества упали ниже условий обитаемости.');
      if(isDeep(c)&&old.life>=.01&&life<.01)record(d,'life-faded-'+i,'Живой покров сокращён: '+geo.name,'В этой области заметный покров утрачен; это не доказывает гибель каждого организма.');
      return {water,life,complexity,settled,...(x.column?{column:x.column}:{})};
    });
    if(air.phototrophy>0)record(d,'oxygen-bio','Кислород от жизни','Влажные живые сообщества начали моделируемое выделение кислорода. Часть его поглощает грунт.');
    if(s.pressure<7 && pressure>=7)record(d,'pressure7','Воздух становится плотнее','Давление в эксперименте впервые пересекло 7 мбар.');
    if(s.temp<-60 && temp>=-60)record(d,'warm60','Линия −60 °C','Средняя модельная температура поднялась выше первого теплового рубежа.');
    if(isDeep(c)&&geology){
      if(s.geology.heat>0&&geology.heat===0)record(d,'deep-heat-empty','Глубинное тепло иссякло','Запас теплового импульса израсходован. Нового глубинного нагрева нет; дальше климат определяется атмосферой и охлаждением.');
      if(s.geology.gas>0&&geology.gas===0)record(d,'deep-gas-empty','Дегазация прекратилась','Доступный запас глубинных газов израсходован. Атмосфера продолжает терять газ.');
    }
    const stage=stageOf(sites);
    return {day:d,temp,pressure,oxygenMbar,sites,stage:isDeep(c)?stage:Math.max(s.stage,stage),...(geology?{geology}:{}),...(air.gasState?{gasState:air.gasState}:{}),...(air.escapeCarry?{escapeCarry:air.escapeCarry}:{})};
  }
  function explain(a,b,f){
    const c=chapter(a.day),weather=dailyWeather(a.day+1),air=airStep(a,c,weather);
    const waters=[],resolved=air.gasState?observeAtmosphere(air.gasOpening,b.gasState,f):null;
    const observedPressure=resolved?resolved.diagnostics.pressureMbar:mix(a.pressure,b.pressure,f);
    const local=a.sites.map((old,i)=>{
      const x=habitat(c,a,i,b.temp,b.pressure,air.meanMolarMass);
      if(x.column)waters.push(observeWater(x,SITES[i],f,a.day,mix(a.temp,b.temp,f),observedPressure,resolved?.diagnostics.meanMolarMass,(c.engine==='climate-v7'||c.engine==='climate-v8')?'bodnar-1993':undefined));
      return {localTemp:x.local,...(x.column?{localPressureMbar:x.localPressureMbar}:{thermalFactor:x.thermal,pressureFactor:x.gas,waterCap:x.waterCap}),
        waterAfter:x.water,waterGainPp:100*x.waterGain,waterLossPp:100*x.waterLoss,waterPp:100*(b.sites[i].water-old.water),
        seedPp:100*x.seed,growthPp:100*x.livingGrowth,lossPp:100*x.loss,lifePp:100*(b.sites[i].life-old.life),
        canGrow:x.conducive,complexity:old.complexity,complexityGain:x.complexity-old.complexity};
    });
    const oxygenPct=s=>100*oxygenAt(s)/s.pressure;
    const daily={engine:c.engine,chapterId:c.id,day:a.day,weather,heat:air.heatSupply,greenhouse:air.greenhouse,cooling:air.cooling,
      temperature:b.temp-a.temp,volatiles:air.volatiles,pressureLoss:air.oxidation+(air.escape??0),pressure:b.pressure-a.pressure,
      oxygenSource:air.phototrophy,oxygenSink:(air.oxygenBindingPartial??air.oxidation)+(air.oxygenEscape??0),oxygenMbar:b.oxygenMbar-a.oxygenMbar,
      oxygenPct:oxygenPct(b)-oxygenPct(a),oxygenMode:air.oxygenMode,wetLife:air.wetLife,
      pressureAfter:b.pressure,tempAfter:b.temp,waterPp:mean(local.map(x=>x.waterPp)),lifePp:mean(local.map(x=>x.lifePp)),regions:local,
      ...(isDeep(c)?{pressureEscape:air.escape,oxygenEscape:air.oxygenEscape,gasActivity:air.gasActivity,heatActivity:air.heatActivity}:{}),
      ...(resolved?{oxygenMixingDelta:air.oxygenMixingDelta,greenhouseCO2Mbar:air.greenhouseCO2Mbar,
        greenhouseReferenceCO2Mbar:air.greenhouseReferenceCO2Mbar}:{})};
    const atmosphere=resolved?{fromDay:atmosphereFrom,...resolved,flows:air.gasFlows,
      ...(['climate-v6','climate-v7','climate-v8'].includes(c.engine)?{escapeMethod:{id:air.escapeDiagnosis.method,fromDay:c.fromDay,diagnostics:air.escapeDiagnosis}}:{})}:null;
    const geochemistry=resolved?{sites:waters.map((column,i)=>diagnoseGeochemistry({
      siteId:SITES[i].id,column,atmospherePressureMbar:observedPressure,
      atmosphericPartialsMbar:Object.fromEntries(Object.entries(resolved.diagnostics.species).map(([id,v])=>[id,v.partialMbar])),
      lat:SITES[i].lat,lon:SITES[i].lon,sun:solarAt(epoch,epoch+(a.day+f)*DAY)
    }))}:null;
    return {daily,...(waters.length?{hydrology:{fromDay:waterFrom,sites:waters}}:{}),
       ...(resolved?{atmosphere,geochemistry}:{})};
  }
  return { epoch, sample(ms=Date.now()){
    if(!Number.isFinite(ms))throw Error('Некорректное время');
    const age=clamp((ms-epoch)/DAY,0,36525), day=Math.floor(age), f=age-day;
    while(frames.length<day+2)frames.push(tick(frames.at(-1)));
    const a=frames[day],b=frames[day+1],observed=explain(a,b,f),sites=a.sites.map((r,i)=>{
      const next=b.sites[i];return {water:observed.hydrology?observed.hydrology.sites[i].coverage:mix(r.water,next.water,f),life:mix(r.life,next.life,f),settled:r.settled};
    });
    // The old published day boundary retains exact stored values. Beyond it,
    // partial pressure is derived from interpolated species stocks, not from
    // linear interpolation of yesterday/tomorrow's intensive properties.
    const diag=observed.atmosphere?.diagnostics;
    const pressure=f===0?a.pressure:(diag?.pressureMbar??mix(a.pressure,b.pressure,f));
    const oxygenMbar=f===0?oxygenAt(a):(diag?.oxygenMbar??mix(oxygenAt(a),oxygenAt(b),f));
    return { day, age, temp:mix(a.temp,b.temp,f), pressure,sites,stage:observed.hydrology?stageOf(sites):a.stage,
      oxygenMbar,oxygenPct:100*oxygenMbar/pressure,...observed,
      ...(a.geology?{geology:{gas:observed.atmosphere&&f!==0?observed.atmosphere.diagnostics.totals.deep:mix(a.geology.gas,b.geology.gas,f),heat:mix(a.geology.heat,b.geology.heat,f),initialGas:w.geology.gasMbarEq,initialHeat:w.geology.heatDegreeEq}}:{}),
      // Relative coverage of monitored terrain, **not** global ocean or biomass percentages.
      wet:sites.reduce((s,x)=>s+x.water,0)/sites.length,
      living:sites.reduce((s,x)=>s+x.life,0)/sites.length,
      notes:notes.filter(n=>n.day<=day).map(n=>({...n}))
    };
  }};
}
