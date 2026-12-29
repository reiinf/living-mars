// One public world; no per-visitor state and no server ticks. Read README before extending.
import {atmosphere,localStep,oxygenAt,mean} from './climate.js';
import {volcanicAtmosphere,volcanicLocalStep,spendGeology} from './geology.js';
import {openingColumn,localWaterStep,observeWater,LIQUID_REPORT_FLOOR,validateHydrologyStepSeconds} from './hydroclimate.js';
import {HYDROLOGY_SITES} from './hydrology.js';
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
  const revisionEngine={'resolved-genesis-v1':'climate-v6','nacl-genesis-v1':'climate-v7','co2-dry-reference-genesis-v1':'climate-v8','coupled-water-genesis-v1':'climate-v9'};
  if(w.chapters.some(c=>c.engine==='climate-v9') && (w.historyRevision!=='coupled-water-genesis-v1' || w.chapters.length!==1))throw Error('Для IX нужен единый расчёт с начала');
  if(w.chapters.some(c=>c.engine==='climate-v8') && (w.historyRevision!=='co2-dry-reference-genesis-v1' || w.chapters.length!==1))throw Error('Для VIII нужен единый расчёт с начала');
  if((w.historyRevision!==undefined&&(!Object.hasOwn(revisionEngine,w.historyRevision)||revisionEngine[w.historyRevision]!==w.chapters[0]?.engine))||(w.chapters.some(c=>c.engine==='climate-v7')&&(w.historyRevision!=='nacl-genesis-v1'||w.chapters.length!==1)))throw Error('Некорректная редакция архива');
  const engines=['climate-v1','climate-v2','climate-v3','climate-v4','climate-v5','climate-v6','climate-v7','climate-v8','climate-v9'];
  let last=-1, revision=0,previous=null; const ids=new Set();
  if(w.geology&&![w.geology.gasMbarEq,w.geology.heatDegreeEq].every(x=>Number.isFinite(x)&&x>=0))throw Error('Некорректный запас недр');
  for(const c of w.chapters){
    const v=engines.indexOf(c.engine);
    // VI either starts from genesis or makes a forward-only V5 handoff with the same sources.
    const unsafeHandoff=v===5&&previous&&(previous.engine!=='climate-v5'||c.heat!==previous.heat||c.volatiles!==previous.volatiles);
    if(!c.id||ids.has(c.id)||v<revision||unsafeHandoff||(v>=2&&!w.geology)||!Number.isInteger(c.fromDay)||c.fromDay<=last ||
    ![c.heat,c.volatiles].every(k=>Number.isFinite(k)&&k>=0&&k<=3))throw Error('Некорректная глава');ids.add(c.id);last=c.fromDay;revision=v;previous=c;}
}
const checkpointKeys=(value,keys)=>value!==null&&typeof value==='object'&&!Array.isArray(value)&&Object.keys(value).length===keys.length&&keys.every(k=>Object.hasOwn(value,k));
const numberOrZero=n=>Number.isFinite(n)&&n>=0;
function validateCheckpoint(cp,w,start){
  // Seeding is deliberately limited to the unified VIII canonical engine.
  // Legacy/test worlds still use genesis in the normal public API.
  const day=cp?.day, f=cp?.frame, names=['co2','n2','ar','o2','co','other'];
  const gas=(v,keys,signed=false)=>checkpointKeys(v,keys)&&keys.every(k=>checkpointKeys(v[k],names)&&names.every(n=>signed?Number.isFinite(v[k][n]):numberOrZero(v[k][n])));
  if(!['climate-v8','climate-v9'].includes(w.chapters[0]?.engine)||cp?.schema!=='living-mars-checkpoint-v1'||cp.worldKey!==JSON.stringify(w)||
    !Number.isInteger(day)||day<0||day>36525||!checkpointKeys(f,['day','temp','pressure','oxygenMbar','sites','stage','geology','gasState',...(day?['escapeCarry']:[])])||
    day!==f.day||!Number.isFinite(f.temp)||f.temp<=-273.15||!numberOrZero(f.pressure)||!f.pressure||!numberOrZero(f.oxygenMbar)||f.oxygenMbar>f.pressure||
    ![0,1,2,3].includes(f.stage)||!checkpointKeys(f.geology,['gas','heat'])||!numberOrZero(f.geology.gas)||!numberOrZero(f.geology.heat)||
    f.geology.heat>w.geology.heatDegreeEq+1e-10||f.geology.gas>w.geology.gasMbarEq+1e-10||
    !gas(f.gasState,['air','deep','bound','escaped'])||(day&&!gas(f.escapeCarry,['air','escaped'],true))||
    !Array.isArray(f.sites)||f.sites.length!==SITES.length)throw Error('invalid checkpoint frame');
  const sumGas=v=>names.reduce((a,k)=>a+v[k],0);
  if(Math.abs(sumGas(f.gasState.air)-f.pressure)>1e-8||Math.abs(sumGas(f.gasState.deep)-f.geology.gas)>1e-8||
    Math.abs(['air','deep','bound','escaped'].reduce((a,k)=>a+sumGas(f.gasState[k]),0)-w.genesis.pressureMbar-w.geology.gasMbarEq)>1e-7||
    f.stage!==stageOf(f.sites)||Math.abs(observeAtmosphere(f.gasState,f.gasState,0).diagnostics.oxygenMbar-f.oxygenMbar)>1e-10)throw Error('invalid checkpoint mass');
  for(const [i,s] of f.sites.entries()){
    if(!checkpointKeys(s,['water','life','complexity','settled','column'])||
      !numberOrZero(s.water)||s.water>1||s.life!==0||s.complexity!==0||s.settled!==false||
      !checkpointKeys(s.column,['ice','liquid','vapor','groundTempC','liquidEndpoints'])||
      ![s.column.ice,s.column.liquid,s.column.vapor].every(numberOrZero)||!Number.isFinite(s.column.groundTempC)||s.column.groundTempC<=-273.15||
      !Number.isInteger(s.column.liquidEndpoints)||s.column.liquidEndpoints<0||s.column.liquidEndpoints>day||
      Math.abs(s.column.ice+s.column.liquid+s.column.vapor-start.sites[i].column.ice)>1e-7)throw Error('invalid checkpoint column');
    const h=HYDROLOGY_SITES[SITES[i].id],coverage=Math.min(h.maxWetFraction,Math.max(0,s.column.liquid-h.poreRetentionKgM2)/h.filmDepthKgM2);
    if(Math.abs(s.water-coverage)>1e-12||Boolean(s.column.liquidEndpoints)!==(s.column.liquid>=LIQUID_REPORT_FLOOR))throw Error('invalid checkpoint phase geometry');
  }
  if(!Array.isArray(cp.notes)||!cp.notes.length||cp.notes.length>128||JSON.stringify(cp.notes[0])!==JSON.stringify(GENESIS_ENTRY))throw Error('invalid checkpoint notes');
  const seen=new Set(),allowed=new Set(['genesis','pressure7','warm60','deep-heat-empty','deep-gas-empty',...SITES.flatMap((_,i)=>['column-liquid-'+i,'wet-'+i])]);let last=-1;
  for(const n of cp.notes){
    if(!checkpointKeys(n,['day','key','title','text'])||!Number.isInteger(n.day)||n.day<last||n.day>day||
      !allowed.has(n.key)||(n.key!=='genesis'&&n.day===0)||seen.has(n.key)||typeof n.title!=='string'||typeof n.text!=='string'||n.title.length>256||n.text.length>1024)throw Error('invalid checkpoint journal');
    seen.add(n.key);last=n.day;
  }
  if(day===0&&(JSON.stringify(f)!==JSON.stringify(start)||cp.notes.length!==1))throw Error('invalid checkpoint genesis');
}
export function createWorld(spec,options={}){
  check(spec);
  const checkpoint=options?.checkpoint??null,experimentalHydrologyStepSeconds=options?.experimentalHydrologyStepSeconds;
  // Experimental time resolution never consumes or emits a canonical VIII checkpoint.
  if(experimentalHydrologyStepSeconds!==undefined){
    if(Object.keys(options).some(k=>k!=='experimentalHydrologyStepSeconds'))
      throw Error('Экспериментальная гидрология требует отдельного расчёта от начала');
    validateHydrologyStepSeconds(experimentalHydrologyStepSeconds);
    if(spec.chapters[0].engine!=='climate-v8')throw Error('Эксперимент допускается только над единым профилем VIII');
  }
  const w=JSON.parse(JSON.stringify(spec)), epoch=Date.parse(w.epoch);
  const start={day:0,temp:w.genesis.temperatureC,pressure:w.genesis.pressureMbar,oxygenMbar:w.genesis.pressureMbar*.0013,sites:SITES.map(()=>({water:0,life:0,complexity:0,settled:false})),stage:0};
  if(w.geology)start.geology={gas:w.geology.gasMbarEq,heat:w.geology.heatDegreeEq};
  // Opening stocks of the recalculated canonical world are assigned exactly once.
  // The original scalar genesis, scenario ice, salt and geological budgets are unchanged.
  // In legacy worlds with a later ledger the old migration path remains untouched.
  if(['climate-v6','climate-v7','climate-v8','climate-v9'].includes(w.chapters[0].engine)){
    start.gasState=openAtmosphere(start.pressure,start.oxygenMbar,start.geology.gas);
    start.sites=start.sites.map((s,i)=>({...s,column:openingColumn(s,SITES[i],0,start.temp)}));
  }
  if(checkpoint)validateCheckpoint(checkpoint,w,start);
  const baseDay=checkpoint?.day??0,frames=[checkpoint?structuredClone(checkpoint.frame):start];
  const notes=checkpoint?structuredClone(checkpoint.notes):[GENESIS_ENTRY],seen=new Set(notes.map(n=>n.key));
  function ensure(day){
    if(!Number.isInteger(day)||day<baseDay||day>36526)throw RangeError('checkpoint day outside segment');
    while(baseDay+frames.length<=day)frames.push(tick(frames.at(-1)));
  }
  function record(day,key,title,text){if(!seen.has(key)){notes.push({day,key,title,text});seen.add(key);}}
  const chapter=day=>w.chapters.filter(c=>c.fromDay<=day).at(-1);
  const dailyWeather=d=>.88+.16*noise(w.seed,d,4)+.04*Math.sin(d*.27);
  const isResolved=c=>['climate-v5','climate-v6','climate-v7','climate-v8','climate-v9'].includes(c.engine),isWater=c=>c.engine==='climate-v4'||isResolved(c),isDeep=c=>c.engine==='climate-v3'||isWater(c);
  const waterFrom=w.chapters.find(isWater)?.fromDay,atmosphereFrom=w.chapters.find(isResolved)?.fromDay;
  const airStep=(s,c,weather)=>isResolved(c)?resolvedAirStep(s,c,weather,w.geology):isDeep(c)?volcanicAtmosphere(s,c,weather,w.geology):atmosphere(s,c,weather);
  const habitat=(c,s,i,temp,pressure,meanMolarMass)=>isWater(c)?
    localWaterStep(s.sites[i],SITES[i],s.day,s.temp,temp,pressure,meanMolarMass,(['climate-v7','climate-v8','climate-v9'].includes(c.engine))?'bodnar-1993':undefined,experimentalHydrologyStepSeconds,c.engine==='climate-v9'):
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
      if(x.column)waters.push(observeWater(x,SITES[i],f,a.day,mix(a.temp,b.temp,f),observedPressure,resolved?.diagnostics.meanMolarMass,(['climate-v7','climate-v8','climate-v9'].includes(c.engine))?'bodnar-1993':undefined));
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
      ...(c.engine==='climate-v9'?{hydrologyTiming:{scope:'canonical-ix',seconds:86400,forcing:'held-daily-endpoint',sample:'partial-coupled-step'}}:{}),
      ...(experimentalHydrologyStepSeconds!==undefined?{hydrologyTiming:{scope:'experimental-only',seconds:experimentalHydrologyStepSeconds,forcing:'held-daily-endpoint',sample:'piecewise-endpoints'}}:{}),
      ...(resolved?{oxygenMixingDelta:air.oxygenMixingDelta,greenhouseCO2Mbar:air.greenhouseCO2Mbar,
        greenhouseReferenceCO2Mbar:air.greenhouseReferenceCO2Mbar}:{})};
    const atmosphere=resolved?{fromDay:atmosphereFrom,...resolved,flows:air.gasFlows,
      ...(['climate-v6','climate-v7','climate-v8','climate-v9'].includes(c.engine)?{escapeMethod:{id:air.escapeDiagnosis.method,fromDay:c.fromDay,diagnostics:air.escapeDiagnosis}}:{})}:null;
    const geochemistry=resolved?{sites:waters.map((column,i)=>diagnoseGeochemistry({
      siteId:SITES[i].id,column,atmospherePressureMbar:observedPressure,
      atmosphericPartialsMbar:Object.fromEntries(Object.entries(resolved.diagnostics.species).map(([id,v])=>[id,v.partialMbar])),
      lat:SITES[i].lat,lon:SITES[i].lon,sun:solarAt(epoch,epoch+(a.day+f)*DAY)
    }))}:null;
    return {daily,...(waters.length?{hydrology:{fromDay:waterFrom,sites:waters}}:{}),
       ...(resolved?{atmosphere,geochemistry}:{})};
  }
  return { epoch, baseDay,
    computedThrough:()=>baseDay+frames.length-1,
    checkpoint(day){
      if(experimentalHydrologyStepSeconds!==undefined)throw Error('Экспериментальная траектория не является каноническим снимком');
      if(day>36525)throw RangeError('checkpoint after horizon');
      ensure(day);
      return {schema:'living-mars-checkpoint-v1',day,worldKey:JSON.stringify(w),
        frame:structuredClone(frames[day-baseDay]),notes:notes.filter(n=>n.day<=day).map(n=>({...n}))};
    }, sample(ms=Date.now()){
    if(!Number.isFinite(ms))throw Error('Некорректное время');
    const age=clamp((ms-epoch)/DAY,0,36525), day=Math.floor(age), f=age-day;
    ensure(day+1);
    const a=frames[day-baseDay],b=frames[day+1-baseDay],observed=explain(a,b,f),sites=a.sites.map((r,i)=>{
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
