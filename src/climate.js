// Rule families are append-only. Preserve climate-v1 expressions; add new engines
// on a future integer day boundary rather than changing past transitions.
export const INITIAL_OXYGEN_MBAR=6.36*.0013;
const clamp=(v,a,b)=>Math.max(a,Math.min(b,v));
export const mean=xs=>xs.reduce((a,b)=>a+b,0)/xs.length;
export const oxygenAt=(s)=>s.oxygenMbar??INITIAL_OXYGEN_MBAR;
export function atmosphere(s,c,weather){
 const previousO2=oxygenAt(s), legacy=c.engine==='climate-v1';
 const volatile=(198-s.pressure)*.007*c.volatiles*weather;
 if(legacy){
   // The two old equations below must remain bit-for-bit compatible.
   const pressure=s.pressure+(198-s.pressure)*.007*c.volatiles*weather;
   const temp=s.temp+(2.5+.017*(pressure-6.36)-s.temp)*.012*c.heat*weather;
   const k=.012*c.heat*weather;
   // These terms are an algebraic decomposition of the old rule, not new forcing.
   return {pressure,temp,oxygenMbar:previousO2,volatiles:volatile,phototrophy:0,oxidation:0,
     heatSupply:65.5*k, greenhouse:.017*(pressure-6.36)*k, cooling:(-63-s.temp)*k,
     oxygenMode:'reference', wetLife:mean(s.sites.map(x=>x.life*x.water))};
 }
 if(c.engine!=='climate-v2')throw Error('Неизвестный климатический движок');
 // Fictional external volatile input adds bulk gas. A photoactive population
 // converts part of the non-O2 gas reservoir to O2; this affects composition,
 // not the total number of atmospheric moles in the simplified exchange.
 const supply=Math.max(0,volatile),wetLife=mean(s.sites.map(x=>x.life*x.water));
 const gasAvailable=Math.max(0,s.pressure-previousO2+supply);
 const phototrophy=Math.min(gasAvailable,.012*wetLife*weather);
 const dry=1-mean(s.sites.map(x=>x.water));
 const oxidation=Math.min(previousO2+phototrophy,previousO2*(.006+.009*dry));
 const pressure=s.pressure+supply-oxidation;
 const oxygenMbar=previousO2+phototrophy-oxidation;
 const k=.012*weather,heatSupply=65.5*k*c.heat,greenhouse=.017*(pressure-6.36)*k,
   cooling=(-63-s.temp)*k;
 const temp=s.temp+heatSupply+greenhouse+cooling;
 return {pressure,temp,oxygenMbar,volatiles:supply,phototrophy,oxidation,heatSupply,greenhouse,cooling,oxygenMode:'active',wetLife};
}
export function localStep(old,geo,d,temp,pressure){
 // The regional rule was introduced in climate-v1 and still applies in v2.
 const seasonal=3*Math.sin(d*.14+geo.lat*.024);
 const local=temp+geo.warmth+seasonal;
 const thermal=clamp((local+26)/45,0,1),gas=clamp((pressure-12)/65,0,1);
 const waterCap=geo.basin*thermal*gas;
 const water=old.water+(waterCap-old.water)*.084;
 const conducive=water>.08&&local>-13;
 const growth=conducive?(.0017+.021*old.life)*(1-old.life)*water:0;
 const loss=.0008*old.life*(1-water);
 const life=clamp(old.life+growth-loss,0,1);
 const complexity=old.complexity+(life>.23 && water>.22 ? .0017*life*water : 0);
 const settled=old.settled||complexity>.12;
 const seed=conducive?.0017*(1-old.life)*water:0;
 // Preserve original exact arithmetic order for growth; contribution sum is
 // evaluated with floating-point tolerance, not used to advance state.
 const livingGrowth=growth-seed;
 return {water,life,complexity,settled,local,seasonal,thermal,gas,waterCap,conducive,
   seed,livingGrowth,loss:Math.min(loss,old.life+growth),growth,
   waterGain:Math.max(0,water-old.water),waterLoss:Math.max(0,old.water-water)};
}
