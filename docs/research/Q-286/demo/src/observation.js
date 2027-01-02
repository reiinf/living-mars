// A read-only view of the three regions the simulation actually computes.
// No interpolation into unsimulated planetary terrain and no new events.
import {SITES} from './static-constants.js';
import {estimateTemperature,solarTimeText} from './solar.js';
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
 ice:{label:'Запас льда в колонке',unit:'кг/м²',legend:[
  {tone:'unknown',label:'нет учёта'},{tone:'dry',label:'нет льда'},{tone:'cold',label:'есть лёд'}],
  note:'Сценарный запас льда в локальной колонке. Там, где фазы ещё не учитывались, масса неизвестна.'},
 life:{label:'Живой покров',unit:'%',legend:[
  {tone:'dry',label:'0%'},{tone:'trace',label:'< 1%'},{tone:'alive',label:'≥ 1%'}],
  note:'Доля уже возникшего живого покрова; 1% — рубеж заметной колонии в журнале модели.'}
});
// Historical observations keep their original interpretation. In the phase
// model the same colour bins are only a reading scale, not a gate for life.
export function fieldNote(field,hydrology){
 if(hydrology&&field==='temperature')return 'Температура среды в районе для выбранного момента, не температура грунта. Цветовые интервалы условны и не определяют обитаемость.';
 if(hydrology&&field==='water')return 'Доля открытой влажной площади модельной колонки, не озеро размером с район. Границы цветов не определяют появление жизни.';
 return OBSERVATION_FIELDS[field].note;
}
export function observation(state,index,field='temperature'){
 const geo=SITES[index],site=state.sites[index],regional=state.daily.regions[index];if(!geo||!site||!regional||!OBSERVATION_FIELDS[field])throw Error('Неизвестный район или слой');
 const h=state.hydrology?.sites?.[index],ice=h?.ice;
 const temperature=h?.diagnostics.localTempC??regional.localTemp,water=100*site.water,life=100*site.life;
 const tone=field==='temperature'?(temperature<=-26?'cold':temperature<=-13?'mild':'warm'):
   field==='water'?(water<=0?'dry':water<=8?'mild':'wet'):field==='ice'?(ice==null?'unknown':ice>0?'cold':'dry'):(life<=0?'dry':life<1?'trace':'alive');
 const value=field==='temperature'?temperature:field==='water'?water:field==='ice'?(ice??null):life;
 const valueText=field==='temperature'?number(value,1)+'°C':field==='ice'?(ice==null?'нет учёта':(ice>0&&ice<.01?'<0,01':number(ice,2))+' кг/м²'):pct(value);
 const blockers=[];
 if(state.daily.pressureAfter<=12)blockers.push('давление ≤ 12 мбар');
 if(temperature<=-26)blockers.push('температура ≤ −26 °C');
 return {id:geo.id,name:geo.name,numeral:geo.numeral,kind:geo.kind,description:geo.description,
  value,valueText,tone,temperature,temperatureText:number(temperature,1)+' °C',water,waterText:pct(water),life,lifeText:pct(life),
  pressureText:number(h?.diagnostics.localPressureMbar??state.pressure,3)+' мбар',waterRate:regional.waterPp,lifeRate:regional.lifePp,
  waterCause:h?(h.diagnostics?.reason||'Массы фаз учитываются отдельно в локальной колонке.'):blockers.length?'Удержание воды ограничено: '+blockers.join(', ')+'.':
   'Условия допускают вместимость жидкой воды '+pct(100*regional.waterCap)+'.',
  lifeCause:h?'Жидкая вода сама по себе не запускает жизнь. Биодоступная химия и источник энергии для обмена веществ пока не оценены.':regional.canGrow?'Условия текущего шага допускают рост живого покрова.':'Рост пока ограничен: нужны вода выше 8% и температура выше −13 °C.'};
}

// Display only: the instantaneous surface temperature uses exactly the same
// geography, sun, state and kernel as the thermal map and the point probe.
// The column's forcing is retained separately; never feed this into hydrology.
export function regionWeather(state,index,field,sun){
 const column=observation(state,index,field),geo=SITES[index];
 const current=estimateTemperature(state,geo.lat,geo.lon,sun);
 const surfaceText='≈ '+number(current.temperature,1)+' °C';
 const phaseText={day:'День',night:'Ночь',twilight:'Сумерки'}[current.phase];
 const localText=solarTimeText(current.localTime);
 return {...column,surfaceC:current.temperature,surfaceText,phaseText,localText,phase:current.phase,
  ...(field==='temperature'?{value:current.temperature,valueText:surfaceText,
   tone:current.temperature<=-26?'cold':current.temperature<=-13?'mild':'warm'}:{})};
}
export function displayFieldNote(field,hydrology){
 return field==='temperature'?'Метки: моментная оценка поверхности, как в слое «Тепло», с учётом дня и ночи. Цвета условны, не пороги обитаемости.':fieldNote(field,hydrology);
}
