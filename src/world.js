// One public world; no per-visitor state and no server ticks. Read README before extending.
import {atmosphere,localStep,oxygenAt,mean} from './climate.js';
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
const noise=(seed,day,i)=>{let n=Math.imul(seed+day*101+i*113,0x45d9f3b); n=Math.imul(n^(n>>>16),0x45d9f3b); return ((n^(n>>>16))>>>0)/4294967296;};
function check(w) {
  if(w?.schema!==1 || typeof w.worldId!=='string' || !Number.isInteger(w.seed) || !Number.isFinite(Date.parse(w.epoch)) ||
    !w.epoch.endsWith('Z') || !Number.isFinite(w.genesis?.temperatureC) || !Number.isFinite(w.genesis.pressureMbar) || w.genesis.pressureMbar<=0 ||
    !Array.isArray(w.chapters) || w.chapters[0]?.fromDay!==0) throw Error('Некорректная запись мира');
  let last=-1, modern=false; const ids=new Set();
  for(const c of w.chapters){if(!c.id||ids.has(c.id)||!['climate-v1','climate-v2'].includes(c.engine)||(modern&&c.engine==='climate-v1')||!Number.isInteger(c.fromDay)||c.fromDay<=last ||
    ![c.heat,c.volatiles].every(k=>Number.isFinite(k)&&k>=0&&k<=3))throw Error('Некорректная глава');ids.add(c.id);last=c.fromDay;modern ||= c.engine==='climate-v2';}
}
export function createWorld(spec){
  check(spec);
  const w=JSON.parse(JSON.stringify(spec)), epoch=Date.parse(w.epoch);
  const start={day:0,temp:w.genesis.temperatureC,pressure:w.genesis.pressureMbar,oxygenMbar:w.genesis.pressureMbar*.0013,sites:SITES.map(()=>({water:0,life:0,complexity:0,settled:false})),stage:0};
  const frames=[start],notes=[GENESIS_ENTRY],seen=new Set(['genesis']);
  function record(day,key,title,text){if(!seen.has(key)){notes.push({day,key,title,text});seen.add(key);}}
  const chapter=day=>w.chapters.filter(c=>c.fromDay<=day).at(-1);
  const dailyWeather=d=>.88+.16*noise(w.seed,d,4)+.04*Math.sin(d*.27);
  function tick(s){
    const c=chapter(s.day), d=s.day+1, weather=dailyWeather(d);
    const air=atmosphere(s,c,weather),{pressure,temp,oxygenMbar}=air;
    const sites=s.sites.map((old,i)=>{
      const geo=SITES[i],{water,life,complexity,settled}=localStep(old,geo,d,temp,pressure);
      if(water>=.025&&old.water<.025)record(d,'wet-'+i,'Вода: '+geo.name,'В модели вода впервые удержалась в заметной части этой области.');
      if(life>=.01&&old.life<.01)record(d,'life-'+i,'Первая колония: '+geo.name,'Влажная ниша поддерживает самостоятельное нечеловеческое сообщество.');
      if(settled&&!old.settled)record(d,'city-'+i,'Поселение: '+geo.name,'Длительное соседство сообществ привело к появлению устойчивой сети построек.');
      return {water,life,complexity,settled};
    });
    if(air.phototrophy>0)record(d,'oxygen-bio','Кислород от жизни','Влажные живые сообщества начали моделируемое выделение кислорода. Часть его поглощает грунт.');
    if(s.pressure<7 && pressure>=7)record(d,'pressure7','Воздух становится плотнее','Давление в эксперименте впервые пересекло 7 мбар.');
    if(s.temp<-60 && temp>=-60)record(d,'warm60','Линия −60 °C','Средняя модельная температура поднялась выше первого теплового рубежа.');
    const stage=sites.some(x=>x.settled)?3:sites.some(x=>x.life>=.01)?2:sites.some(x=>x.water>=.025)?1:0;
    return {day:d,temp,pressure,oxygenMbar,sites,stage:Math.max(s.stage,stage)};
  }
  function explain(a,b){
    const c=chapter(a.day),weather=dailyWeather(a.day+1),air=atmosphere(a,c,weather);
    const local=a.sites.map((old,i)=>{
      const x=localStep(old,SITES[i],a.day+1,b.temp,b.pressure);
      return {localTemp:x.local,thermalFactor:x.thermal,pressureFactor:x.gas,waterCap:x.waterCap,
        waterAfter:x.water,waterGainPp:100*x.waterGain,waterLossPp:100*x.waterLoss,waterPp:100*(b.sites[i].water-old.water),
        seedPp:100*x.seed,growthPp:100*x.livingGrowth,lossPp:100*x.loss,lifePp:100*(b.sites[i].life-old.life),
        canGrow:x.conducive,complexity:old.complexity,complexityGain:x.complexity-old.complexity};
    });
    const oxygenPct=s=>100*oxygenAt(s)/s.pressure;
    return {engine:c.engine,chapterId:c.id,day:a.day,weather,heat:air.heatSupply,greenhouse:air.greenhouse,cooling:air.cooling,
      temperature:b.temp-a.temp,volatiles:air.volatiles,pressureLoss:air.oxidation,pressure:b.pressure-a.pressure,
      oxygenSource:air.phototrophy,oxygenSink:air.oxidation,oxygenMbar:b.oxygenMbar-a.oxygenMbar,
      oxygenPct:oxygenPct(b)-oxygenPct(a),oxygenMode:air.oxygenMode,wetLife:air.wetLife,
      pressureAfter:b.pressure,tempAfter:b.temp,waterPp:mean(local.map(x=>x.waterPp)),lifePp:mean(local.map(x=>x.lifePp)),regions:local};
  }
  return { epoch, sample(ms=Date.now()){
    if(!Number.isFinite(ms))throw Error('Некорректное время');
    const age=clamp((ms-epoch)/DAY,0,36525), day=Math.floor(age), f=age-day;
    while(frames.length<day+2)frames.push(tick(frames.at(-1)));
    const a=frames[day],b=frames[day+1],sites=a.sites.map((r,i)=>{
      const next=b.sites[i];return {water:mix(r.water,next.water,f),life:mix(r.life,next.life,f),settled:r.settled};
    });
    const pressure=mix(a.pressure,b.pressure,f),oxygenMbar=mix(oxygenAt(a),oxygenAt(b),f);
    return { day, age, temp:mix(a.temp,b.temp,f), pressure,sites,stage:a.stage,
      oxygenMbar,oxygenPct:100*oxygenMbar/pressure,daily:explain(a,b),
      // Relative coverage of monitored terrain, **not** global ocean or biomass percentages.
      wet:sites.reduce((s,x)=>s+x.water,0)/sites.length,
      living:sites.reduce((s,x)=>s+x.life,0)/sites.length,
      notes:notes.filter(n=>n.day<=day).map(n=>({...n}))
    };
  }};
}
