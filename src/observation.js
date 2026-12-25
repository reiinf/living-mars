// A read-only view of the three regions the simulation actually computes.
// No interpolation into unsimulated planetary terrain and no new events.
import {SITES} from './world.js';
const number=(v,d=1)=>v.toLocaleString('ru-RU',{minimumFractionDigits:d,maximumFractionDigits:d}).replace('-','−');
const pct=v=>v>0&&v<.01?'<0,01%':number(v,2)+'%';
export const POLAR_TARGETS=Object.freeze({
 north:{name:'Северная полярная область',lat:76,lon:0},
 south:{name:'Южная полярная область',lat:-76,lon:0}
});
export const OBSERVATION_FIELDS=Object.freeze({
 temperature:{label:'Температура района',unit:'°C',legend:[
  {tone:'cold',label:'≤ −26 °C'},{tone:'mild',label:'от −26 до −13 °C'},{tone:'warm',label:'> −13 °C'}],
  note:'Температура района относится к расчётному шагу выбранного момента; цвет отражает условные пороги воды и жизни.'},
 water:{label:'Жидкая вода',unit:'%',legend:[
  {tone:'dry',label:'0%'},{tone:'mild',label:'0–8%'},{tone:'wet',label:'> 8%'}],
  note:'Доля жидкой воды по состоянию выбранного момента; 8% — условный порог роста в модели.'},
 life:{label:'Живой покров',unit:'%',legend:[
  {tone:'dry',label:'0%'},{tone:'trace',label:'< 1%'},{tone:'alive',label:'≥ 1%'}],
  note:'Доля уже возникшего живого покрова; 1% — рубеж заметной колонии в журнале модели.'}
});
export function observation(state,index,field='temperature'){
 const geo=SITES[index],site=state.sites[index],regional=state.daily.regions[index];if(!geo||!site||!regional||!OBSERVATION_FIELDS[field])throw Error('Неизвестный район или слой');
 const temperature=regional.localTemp,water=100*site.water,life=100*site.life;
 const tone=field==='temperature'?(temperature<=-26?'cold':temperature<=-13?'mild':'warm'):
   field==='water'?(water<=0?'dry':water<=8?'mild':'wet'):(life<=0?'dry':life<1?'trace':'alive');
 const value=field==='temperature'?temperature:field==='water'?water:life;
 const valueText=field==='temperature'?number(value,1)+'°C':pct(value);
 const blockers=[];
 if(state.daily.pressureAfter<=12)blockers.push('давление ≤ 12 мбар');
 if(temperature<=-26)blockers.push('температура ≤ −26 °C');
 return {id:geo.id,name:geo.name,numeral:geo.numeral,kind:geo.kind,description:geo.description,
  value,valueText,tone,temperature,temperatureText:number(temperature,1)+' °C',water,waterText:pct(water),life,lifeText:pct(life),
  pressureText:number(state.pressure,3)+' мбар',waterRate:regional.waterPp,lifeRate:regional.lifePp,
  waterCause:blockers.length?'Удержание воды ограничено: '+blockers.join(', ')+'.':
   'Условия допускают вместимость жидкой воды '+pct(100*regional.waterCap)+'.',
  lifeCause:regional.canGrow?'Условия текущего шага допускают рост живого покрова.':'Рост пока ограничен: нужны вода выше 8% и температура выше −13 °C.'};
}
