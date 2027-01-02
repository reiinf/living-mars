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
const profile=(ice,salt,retention,depth,area,capacity,conductance,dryMoles,exchange)=>Object.freeze({
  iceKgM2:ice,saltKgM2:salt,poreRetentionKgM2:retention,filmDepthKgM2:depth,
  maxWetFraction:area,heatCapacityMJ:capacity,conductanceWPerK:conductance,
  dryGasMolM2:dryMoles,vaporExchangeFraction:exchange
});
export const HYDROLOGY_SITES=Object.freeze({
  valles:profile(8,.12,1.0,12,.73,.60,1.5,35,.30),
  hellas:profile(24,.24,2.2,18,1,.95,1.25,45,.22),
  olympus:profile(2,.025,.5,8,.14,.40,1.75,22,.36)
});

export function initialHydrology(id){return {ice:HYDROLOGY_SITES[id].iceKgM2,liquid:0,vapor:0}}
export const COLUMN_HEIGHT_M=Object.freeze({});
export function nearSurfacePressure(){throw Error('Legacy estimates unavailable in Q198')}
