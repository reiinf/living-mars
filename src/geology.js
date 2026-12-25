// Climate-v3 only. Genesis impact is fictional; these are finite model
// budgets, not measured geological reserves or physical energy units.
import {mean,oxygenAt,localStep} from './climate.js';
const clamp=(v,a,b)=>Math.max(a,Math.min(b,v));
const factor=(stock,initial)=>initial>0?Math.sqrt(clamp(stock/initial,0,1)):0;
export const ESCAPE_FRACTION=.00045;
export function volcanicAtmosphere(s,c,weather,initial){
 const previousO2=oxygenAt(s),reservoir=s.geology;
 if(!reservoir)throw Error('Для глубинной главы необходим запас');
 // A cooler/depleted pocket releases less material. Backpressure reduces
 // outgassing as pressure approaches the old 198 mbar reference; no
 // negative injection or regeneration of exhausted stock.
 const gasActivity=factor(reservoir.gas,initial.gasMbarEq),heatActivity=factor(reservoir.heat,initial.heatDegreeEq);
 const supply=Math.min(reservoir.gas,Math.max(0,(198-s.pressure)*.007*c.volatiles*weather)*gasActivity);
 const wetLife=mean(s.sites.map(x=>x.life*x.water)),dry=1-mean(s.sites.map(x=>x.water));
 const gasAvailable=Math.max(0,s.pressure-previousO2+supply);
 const phototrophy=Math.min(gasAvailable,.012*wetLife*weather);
 const oxidation=Math.min(previousO2+phototrophy,previousO2*(.006+.009*dry));
 const afterOx=s.pressure+supply-oxidation,o2AfterOx=previousO2+phototrophy-oxidation;
 // The atmosphere loses a small fraction of every constituent. This is a
 // game-model sink, not the measured escape rate of the real planet.
 const escape=afterOx*ESCAPE_FRACTION,oxygenEscape=o2AfterOx*ESCAPE_FRACTION;
 const pressure=afterOx-escape,oxygenMbar=o2AfterOx-oxygenEscape;
 const k=.012*weather,heatSupply=Math.min(reservoir.heat,65.5*k*c.heat*heatActivity),
  greenhouse=.017*(pressure-6.36)*k,cooling=(-63-s.temp)*k;
 return {pressure,temp:s.temp+heatSupply+greenhouse+cooling,oxygenMbar,
  volatiles:supply,phototrophy,oxidation,escape,oxygenEscape,heatSupply,greenhouse,cooling,
  oxygenMode:'active',wetLife,gasActivity,heatActivity};
}
export function volcanicLocalStep(old,geo,d,temp,pressure){
 // Preserve the established water coverage law and growth gates. In this
 // chapter a dry/cold habitat can also lose complexity and a settlement.
 const base=localStep(old,geo,d,temp,pressure),coldStress=clamp((-13-base.local)/30,0,1);
 const loss=Math.min(old.life+base.growth,base.loss+.0015*old.life*coldStress);
 const life=clamp(old.life+base.growth-loss,0,1);
 const sustainable=life>.23&&base.water>.22&&base.local>-13;
 const complexity=sustainable?old.complexity+.0017*life*base.water:
  Math.max(0,old.complexity-.0035*old.complexity*(1-base.water));
 const settled=complexity>.12&&life>.15&&base.water>.15&&base.local>-20;
 return {...base,life,loss,complexity,settled};
}
export function spendGeology(stock,air){
 if(!stock)return undefined;
 const gas=stock.gas-air.volatiles,heat=stock.heat-air.heatSupply;
 if(gas< -1e-8||heat< -1e-8||air.volatiles<0||air.heatSupply<0)throw Error('Исторический расход превышает заявленный запас');
 return {gas:Math.max(0,gas),heat:Math.max(0,heat)};
}
