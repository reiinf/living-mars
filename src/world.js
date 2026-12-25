// One public world; no per-visitor state and no server ticks. Read README before extending.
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
  let last=-1; const ids=new Set();
  for(const c of w.chapters){if(!c.id||ids.has(c.id)||c.engine!=='climate-v1'||!Number.isInteger(c.fromDay)||c.fromDay<=last ||
    ![c.heat,c.volatiles].every(k=>Number.isFinite(k)&&k>=0&&k<=3))throw Error('Некорректная глава');ids.add(c.id);last=c.fromDay;}
}
export function createWorld(spec){
  check(spec);
  const w=JSON.parse(JSON.stringify(spec)), epoch=Date.parse(w.epoch);
  const start={day:0,temp:w.genesis.temperatureC,pressure:w.genesis.pressureMbar,sites:SITES.map(()=>({water:0,life:0,complexity:0,settled:false})),stage:0};
  const frames=[start],notes=[GENESIS_ENTRY],seen=new Set(['genesis']);
  function record(day,key,title,text){if(!seen.has(key)){notes.push({day,key,title,text});seen.add(key);}}
  function tick(s){
    const c=w.chapters.filter(c=>c.fromDay<=s.day).at(-1), d=s.day+1;
    const weather=.88+.16*noise(w.seed,d,4)+.04*Math.sin(d*.27);
    const pressure=s.pressure+(198-s.pressure)*.007*c.volatiles*weather;
    const temp=s.temp+(2.5+.017*(pressure-6.36)-s.temp)*.012*c.heat*weather;
    const sites=s.sites.map((old,i)=>{
      const geo=SITES[i], seasonal=3*Math.sin(d*.14+geo.lat*.024);
      const local=temp+geo.warmth+seasonal;
      const waterCap=geo.basin*clamp((local+26)/45,0,1)*clamp((pressure-12)/65,0,1);
      const water=mix(old.water,waterCap,.084);
      const growth=water>.08&&local>-13?(.0017+.021*old.life)*(1-old.life)*water:0;
      const life=clamp(old.life+growth-.0008*old.life*(1-water),0,1);
      const complexity=old.complexity+(life>.23 && water>.22 ? .0017*life*water : 0);
      const settled=old.settled||complexity>.12;
      if(water>=.025&&old.water<.025)record(d,'wet-'+i,'Вода: '+geo.name,'В модели вода впервые удержалась в заметной части этой области.');
      if(life>=.01&&old.life<.01)record(d,'life-'+i,'Первая колония: '+geo.name,'Влажная ниша поддерживает самостоятельное нечеловеческое сообщество.');
      if(settled&&!old.settled)record(d,'city-'+i,'Поселение: '+geo.name,'Длительное соседство сообществ привело к появлению устойчивой сети построек.');
      return {water,life,complexity,settled};
    });
    if(s.pressure<7 && pressure>=7)record(d,'pressure7','Воздух становится плотнее','Давление в эксперименте впервые пересекло 7 мбар.');
    if(s.temp<-60 && temp>=-60)record(d,'warm60','Линия −60 °C','Средняя модельная температура поднялась выше первого теплового рубежа.');
    const stage=sites.some(x=>x.settled)?3:sites.some(x=>x.life>=.01)?2:sites.some(x=>x.water>=.025)?1:0;
    return {day:d,temp,pressure,sites,stage:Math.max(s.stage,stage)};
  }
  return { epoch, sample(ms=Date.now()){
    if(!Number.isFinite(ms))throw Error('Некорректное время');
    const age=clamp((ms-epoch)/DAY,0,36525), day=Math.floor(age), f=age-day;
    while(frames.length<day+2)frames.push(tick(frames.at(-1)));
    const a=frames[day],b=frames[day+1],sites=a.sites.map((r,i)=>{
      const next=b.sites[i];return {water:mix(r.water,next.water,f),life:mix(r.life,next.life,f),settled:r.settled};
    });
    return { day, age, temp:mix(a.temp,b.temp,f), pressure:mix(a.pressure,b.pressure,f),sites,stage:a.stage,
      // Relative coverage of monitored terrain, **not** global ocean or biomass percentages.
      wet:sites.reduce((s,x)=>s+x.water,0)/sites.length,
      living:sites.reduce((s,x)=>s+x.life,0)/sites.length,
      notes:notes.filter(n=>n.day<=day).map(n=>({...n}))
    };
  }};
}
