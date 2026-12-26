// Q-02D: separate post-impulse experiment. No engine import from world.js, no dates,
// biological stages, new gases, reheating, or change of archived trajectory.
import {MARS_AREA_M2, MARS_ENERGY_REFERENCE, STEFAN_BOLTZMANN, globalShortwave, stepEnergyScenario} from './energy.js';
import {ATMOSPHERE_PARAMETERS} from './atmosphere.js';

const DAY_S = 86400;
export const KG_PER_GLOBAL_MBAR = 100 * MARS_AREA_M2 / 3.71;
export const POST_SOURCE_REFERENCES = Object.freeze({
  escape: 'https://doi.org/10.1016/j.icarus.2018.05.030',
  dryGrey: 'https://doi.org/10.1029/2004JE002306',
  inventory: 'https://doi.org/10.1038/s41550-018-0529-6',
  fiftyMbarCheck: 'https://doi.org/10.1016/j.icarus.2023.115888',
  annualOlr: 'https://doi.org/10.1073/pnas.2121084119'
});
const nn = (k,v) => {if (!Number.isFinite(v) || v<0) throw new RangeError(k); return v;};
const valid01 = (k,v) => {if (nn(k,v)>1) throw new RangeError(k); return v;};
const validateDays = (d) => {if (nn('Земные сутки',d)>1e8) throw new RangeError('Горизонт опыта');return d;};

/** Two mutually exclusive sinks. Bulk mass-flux scenarios are not measured CO2 loss.
 * The pressure coordinate is equivalent WEIGHT, not partial p_i in a mixture.
 * Accept real days for analytic interpolation of the adopted memoryless daily law.
 * One immutable inventory; stored material is inaccessible for this experiment.
 */
export function postSourceInventory({totalMbarEq,airInitiallyMbarEq,days,mode,kgPerSecond}){
  const total=nn('Полный конечный запас',totalMbarEq),air0=nn('Начальная масса в воздухе',airInitiallyMbarEq);
  if (total>1e6 || air0>total) throw new RangeError('Начальный запас');
  validateDays(days);
  const fraction=ATMOSPHERE_PARAMETERS.escapeFraction;
  let escaped;
  if(mode==='v5-fraction'){
    if(kgPerSecond!==undefined) throw new TypeError('Нельзя одновременно применять два стока');
    escaped=air0*(-Math.expm1(days*Math.log1p(-fraction)));
  }else if(mode==='bulk-mass-sensitivity'){
    const flux=nn('Суммарная пробная потеря, кг/с',kgPerSecond);
    // Compare requested loss with stock before multiplication where possible.
    escaped=days===0 || flux===0 ? 0 : Math.min(air0,flux/KG_PER_GLOBAL_MBAR*(DAY_S*days));
  }else throw new RangeError('Неизвестный сток');
  // Compute tiny residual air separately for the exponential case, for late-time tails.
  const air=mode==='v5-fraction' ? air0*Math.exp(days*Math.log1p(-fraction)) : air0-escaped;
  return {airMbarEq:air,storedMbarEq:total-air0,escapedMbarEq:escaped,
    presentModeHalfDays:Math.log(.5)/Math.log1p(-fraction),
    massClosureMbarEq:(air+escaped)-air0};
}

/** Marinova et al. (2005), eqs 17 & 27, only their PURE CO2 control, in 600..10,000 PA.
 * Use today's incident solar scale and an explicitly chosen Bond albedo; no extra sunlight.
 * Unknown outside the fitted range, never clamp atmosphere to an endpoint or extrapolate.
 */
export function dryCO2Equilibrium({airMbarEq,bondAlbedo=.25}){
  nn('Масса чистого газообразного CO2',airMbarEq);valid01('Альбедо',bondAlbedo);
  if(airMbarEq<6 || airMbarEq>100) return {status:'outside-fit',surfaceK:null};
  const tau=.004*(100*airMbarEq)**.4551,gain=1+.75*tau;
  const {globalMeanAbsorbedWm2:solar}=globalShortwave(MARS_ENERGY_REFERENCE.normalAtMeanDistanceWm2,bondAlbedo);
  const olr = t=>STEFAN_BOLTZMANN*t**4/gain;
  const surfaceK=(solar*gain/STEFAN_BOLTZMANN)**.25;
  return {status:'pure-co2-shadow',tau,surfaceK,absorbedWm2:solar,outgoingWm2:olr(surfaceK),
    netAtUniformMeltingWm2:solar-olr(273.15),effectiveGreyLayerAbsorptivity:2*(1-1/gain)};
}

/** Time-evolving, uniform 1-box test. Couple the FINITE mass function to the
 * published opacity, then apply insulated reservoir=0 and the audited implicit
 * solar/IR solver. Not a surface map, weather or air+ice phase model.
 */
export function runPostSourceBox({totalMbarEq,airInitiallyMbarEq,days,mode,kgPerSecond,
  bondAlbedo=.25,initialSurfaceK,capacityJm2K,stepDays=1}){
  validateDays(days);nn('Начальная температура',initialSurfaceK);
  if(initialSurfaceK>600 || nn('C',capacityJm2K)===0 || nn('Шаг',stepDays)===0 || Math.ceil(days/stepDays)>1e5)
    throw new RangeError('Параметры численного опыта');
  const mass = d=>postSourceInventory({totalMbarEq,airInitiallyMbarEq,days:d,mode,kgPerSecond});
  const eq = d=>dryCO2Equilibrium({airMbarEq:mass(d).airMbarEq,bondAlbedo});
  const initial=eq(0),finalMass=mass(days),end=eq(days);
  if(initial.status==='outside-fit'||end.status==='outside-fit')
    return {status:'outside-fit',surfaceK:null,finalMass}; // no fabricated heat result
  let t=initialSurfaceK,incoming=0,outgoing=0;
  const intervals = Math.ceil(days/stepDays);
  for(let i=0;i<intervals;i++){
    const t0=i*stepDays,t1=Math.min((i+1)*stepDays,days),mid=eq((t0+t1)/2);
    const step=stepEnergyScenario({surfaceK:t,reservoirJm2:0},{
      irradianceWm2:MARS_ENERGY_REFERENCE.normalAtMeanDistanceWm2,bondAlbedo,
      areaHeatCapacityJm2K:capacityJm2K,maxReleaseWm2:0,irAbsorptivity:mid.effectiveGreyLayerAbsorptivity},(t1-t0)*DAY_S);
    t=step.state.surfaceK; incoming+=step.ledger.absorbedJm2;outgoing+=step.ledger.emittedJm2;
  }
  return {status:'pure-co2-shadow',surfaceK:t,finalMass,equilibriumK:end.surfaceK,
    geologicalInputJm2:0,solarInputJm2:incoming,outgoingJm2:outgoing,
    energyClosureJm2:capacityJm2K*(t-initialSurfaceK)-(incoming-outgoing)};
}
