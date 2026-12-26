// Chapter V abiotic diagnostics: an observation of ONE sampled 1 m² column.
// No new stocks, chemical reactions, atmospheric fluxes, or biological gates.
// The NaCl analogue is inherited from hydrology, NOT a mineral identification.
import {sunlight} from './solar.js';
export const MEAN_MARS_SOLAR_WM2=586.2; // NASA Mars Fact Sheet, reference mean distance
export const MOLAR_NACL_KG=.05844; // nominal equivalent, kg/mol; no individual ion speciation
const R=8.31446261815324;
const nonnegative=v=>Number.isFinite(v)&&v>=0;
const C_TOL=1e-10;
const validCoordinate=(lat,lon)=>Number.isFinite(lat)&&Math.abs(lat)<=90&&Number.isFinite(lon);
const ELEMENTS=Object.freeze({
  C:{label:'Углерод',carriers:['co2','co'],reason:'Присутствие газовых соединений углерода не означает доступность растворённого углерода или органики; растворение и минеральные формы не учтены.'},
  H:{label:'Водород',carriers:['h2o'],reason:'H₂O учитывается отдельно. Молекулярный водород H₂, его источники и концентрация не определены.'},
  N:{label:'Азот',carriers:['n2'],reason:'N₂ в воздухе не равен доступному азоту. Запас растворённых азотных соединений и механизм фиксации не определены.'},
  O:{label:'Кислород',carriers:['o2','co2','co','h2o'],reason:'Известны только модельные газовые формы и H₂O. Обмен, растворённый O₂ и перенос электронов не рассчитаны.'},
  P:{label:'Фосфор',carriers:[],reason:'Фосфатный запас, формы минералов, кислотность и растворимость для этой колонки не установлены.'},
  S:{label:'Сера',carriers:[],reason:'Не установлены количества и доступность сульфидов, сульфатов и других форм серы.'},
  Fe:{label:'Железо',carriers:[],reason:'Минеральный запас и соотношение Fe(II)/Fe(III), их растворимость и редокс-градиенты не рассчитаны.'}
});
function elements(partials){
  // A modeled gas carrier can be named without claiming its atoms are available
  // to prebiological chemistry. Unknown is never replaced with an invented zero.
  return Object.fromEntries(Object.entries(ELEMENTS).map(([element,{label,reason,carriers}])=>[
    element,{label,status:'unknown',reason,availableMolM2:null,
      gasSpecies:carriers.filter(g=>Object.hasOwn(partials,g)&&partials[g]>0)}
  ]));
}
/**
 * Fixed mean-distance scenario, no orbital ephemeris or light attenuation.
 * Returns direct incident flux to a horizontal surface ABOVE the atmosphere.
 * Not an upper bound on the real Mars orbit; not surface/pore energy; no budget.
 */
export function incidentSolarPotential(lat,lon,sun){
  if(!validCoordinate(lat,lon)||!validCoordinate(sun?.lat,sun?.lon))throw Error('Некорректная солнечная геометрия химической диагностики');
  const incidence=Math.max(0,sunlight(lat,lon,sun));
  return {upperWm2:MEAN_MARS_SOLAR_WM2*incidence,meanDistanceWm2:MEAN_MARS_SOLAR_WM2,
    incidence,surfaceWm2:null,poreWm2:null,usableWm2:null};
}
function solution(column){
  const d=column.diagnostics,liquid=column.liquid,dissolved=d.saltDissolved,total=d.saltTotal;
  if(![liquid,dissolved,total].every(nonnegative)||dissolved>total||(!liquid&&dissolved!==0)||
    (liquid>0?(!Number.isFinite(d.waterActivity)||d.waterActivity<=0||d.waterActivity>1):d.waterActivity!==null)||
    typeof d.bulkCanRetainLiquid!=='boolean')throw Error('Некорректный мгновенный баланс раствора');
  // Scale by kg WATER, not kg solution: avoid multiplying tiny stocks before dividing.
  const saltToWater=liquid>0?dissolved/liquid:null,nominalMoles=dissolved/MOLAR_NACL_KG;
  if(saltToWater!==null&&(!Number.isFinite(saltToWater)||saltToWater>.233/(1-.233)+C_TOL))
    throw Error('Превышена растворимость модельного аналога NaCl');
  if(!nonnegative(nominalMoles))throw Error('Некорректное количество аналога NaCl');
  return {
    liquidKgM2:liquid,waterActivity:d.waterActivity,
    saltTotalKgM2:total,dissolvedSaltKgM2:dissolved,undissolvedSaltKgM2:total-dissolved,
    dissolvedSaltMolM2:nominalMoles,
    saltMassFraction:liquid>0?saltToWater/(1+saltToWater):null,
    saltMolKgWater:liquid>0?saltToWater/MOLAR_NACL_KG:null,
    liquidState:liquid===0?'absent':d.bulkCanRetainLiquid?'can-retain':'not-equilibrium',
    pH:null
  };
}
function gasDiagnosis(column,referencePressure,atmosphericPartials){
  const d=column.diagnostics,localP=d.localPressureMbar,pV=d.vaporPartialMbar,T=d.localTempC+273.15;
  if(![localP,pV,referencePressure].every(nonnegative)||!Number.isFinite(d.localTempC)||
    referencePressure<=0||T<=0||pV>localP||!atmosphericPartials||typeof atmosphericPartials!=='object'||
    Array.isArray(atmosphericPartials))throw Error('Некорректное давление или температура химической диагностики');
  const entries=Object.entries(atmosphericPartials);
  if(!entries.every(([key,p])=>['co2','n2','ar','o2','co','other'].includes(key)&&nonnegative(p)))throw Error('Некорректный состав сухой атмосферы');
  const sum=entries.reduce((a,[,p])=>a+p,0);
  if(!Number.isFinite(sum)||sum-referencePressure>C_TOL*referencePressure)
    throw Error('Парциальные давления превосходят опорное давление');
  // Local bulk P includes the existing finite H₂O parcel. Apply the homogeneous
  // dry atmospheric molar mixture only to the remaining DRY pressure, otherwise
  // the existing vapour would be included in the sum twice. The 'other' gas
  // remains chemically unresolved. A missing component is not a known zero.
  const dryP=localP-pV,
    partials={...Object.fromEntries(entries.map(([key,p])=>[key,(p/referencePressure)*dryP])),h2o:pV};
  const missing=Math.max(0,(referencePressure-sum)/referencePressure)*dryP;
  // This is a local ideal-gas concentration (mol/m³), not a finite available
  // mass or flux to the liquid pore. No assumed volume or uptake coefficient.
  const concentrations=Object.fromEntries(Object.entries(partials).map(([key,p])=>[key,100*p/(R*T)]));
  if(!Object.values(concentrations).every(nonnegative))throw Error('Некорректная молярная концентрация газа');
  return {localPressureMbar:localP,gasDryPressureMbar:dryP,gasPartialsMbar:partials,
    gasUnspecifiedMbar:missing,gasMolesPerM3:concentrations,oxygenPartialMbar:partials.o2??null};
}
/** Observe abiotic constraints at a single instant; never modify world or local column. */
export function diagnoseGeochemistry({siteId,column,atmospherePressureMbar,atmosphericPartialsMbar,lat,lon,sun}){
  if(!['valles','hellas','olympus'].includes(siteId)||!column?.diagnostics)throw Error('Отсутствует мгновенное состояние химической колонки');
  const hydro=solution(column),gas=gasDiagnosis(column,atmospherePressureMbar,atmosphericPartialsMbar);
  const photons=incidentSolarPotential(lat,lon,sun);
  return {siteId,...hydro,...gas,photons,elements:elements(gas.gasPartialsMbar),
    redoxAvailable:null,redoxEnergyJm2:null,replicatorObserved:false,ready:null,seedEnabled:false};
}
