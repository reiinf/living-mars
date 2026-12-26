// Q-03B · Isolated, one-step CO₂ polar exchange experiment (never a world engine).
// Renderers may select an example by id. No epoch, storage, clock, fetch, random,
// impact, or live-world fallback. All inputs to a real step must be declared.
import { ATMOSPHERE_SPECIES } from './atmosphere.js';
import { MARS_AREA_M2 } from './energy.js';
import { SOL_MS } from './solar.js';

const POLES = ['north', 'south'];
const GASES = Object.keys(ATMOSPHERE_SPECIES);
const M_CO2 = ATMOSPHERE_SPECIES.co2.molarMass;
const MBAR_PER_KG = 3.71 / (100 * MARS_AREA_M2); // global mean WEIGHT, not partial pressure
export const CO2_LATENT_J_KG = 590_000; // rounded solid↔vapour L, Pilorget et al. (2011), §2.9.2, eq. 29
export const POLAR_REFERENCES = Object.freeze({
  frost: 'https://doi.org/10.1029/2012JE004164', // Kieffer 2013 §§59–60
  latent: 'https://doi.org/10.1016/j.icarus.2011.01.031',
  southernObservation: 'https://doi.org/10.1029/2006JE002832'
});
// Missing information is NOT zero available ice, zero energy, or a zero live flux.
export const POLAR_LIVE_GATES = Object.freeze({
  liveTransferKg: null, affectsWorld: false,
  missing: Object.freeze(['accessible-seasonal-CO2-by-pole-and-season',
    'phase-area-albedo-thermal-response-and-net-energy-at-frost',
    'local-CO2-partial-pressure-and-transport', 'orbital-phase-and-mass/energy-handoff']),
  outsideLedger: Object.freeze(['buried-CO2', 'inaccessible-perennial-CO2', 'H2O-ice-and-vapour'])
});
const finite = (x, label) => {
  if (!Number.isFinite(x)) throw new RangeError(`${label}: нужно конечное число`);
  return x;
};
const nonnegative = (x, label) => {
  if (finite(x, label) < 0) throw new RangeError(`${label}: отрицательное значение`);
  return x;
};
const positive = (x, label) => {
  if (finite(x, label) <= 0) throw new RangeError(`${label}: нужно положительное значение`);
  return x;
};
function exactRecord(source, keys, label) {
  if (!source || typeof source !== 'object' || Array.isArray(source) ||
      Object.keys(source).length !== keys.length || keys.some(k => !Object.hasOwn(source, k)))
    throw new TypeError(`${label}: нужны отдельные величины ${keys.join(', ')}`);
  return source;
}
const byPole = f => Object.fromEntries(POLES.map(k => [k, f(k)]));

/** CO₂ sublimation line: ln(p_sat/Pa)=27.9546−3182.48 K/T (Kieffer 2013).
 * 135–160 K is our deliberately restricted sandbox, not an author's validity
 * interval, triple-point extension, H₂O law, or a prediction of surface T. */
export function co2FrostPressureMbar(surfaceK) {
  if (finite(surfaceK, 'T поверхности, K') < 135 || surfaceK > 160)
    throw new RangeError('Только условные марсианские 135–160 K; вне них линия не рассчитана');
  return Math.exp(27.9546 - 3182.48 / surfaceK) / 100;
}

/** Given global masses (kg) of EACH dry gas, P=Σmg/A and pCO₂=P(nCO₂/Σn).
 * Representative M_other applies only to a declared synthetic inactive bucket.
 * At vacuum, mole fraction is undefined (null), pressure/partial pressure zero. */
export function polarAirBudget(airKg) {
  exactRecord(airKg, GASES, 'Сухой воздух, кг');
  let mass = 0, kmol = 0;
  for (const k of GASES) {
    const m = nonnegative(airKg[k], `Масса ${k}, кг`);
    mass = finite(mass + m, 'Общая масса');
    kmol += m / ATMOSPHERE_SPECIES[k].molarMass;
  }
  const pressureMbar = mass * MBAR_PER_KG;
  const co2MoleFraction = kmol ? (airKg.co2 / M_CO2) / kmol : null;
  return { pressureMbar, co2WeightMbarEq: airKg.co2 * MBAR_PER_KG,
    co2MoleFraction, co2PartialMbar: pressureMbar * (co2MoleFraction ?? 0) };
}

// Find the CO₂ mass for a specified mixed-gas partial pressure with the inert
// masses fixed. In weight-mbar units let z=q_CO₂, b=Σq_inert,
// n=Σq_inert*M_CO₂/Mᵢ. Then p=(z+b)*z/(z+n). Solve the positive root
// z² + (b−p) z − pn = 0; rationalize when the linear coefficient is positive.
function saturationAirKg(airKg, partialMbar) {
  let inert = 0, molarEq = 0;
  for (const k of GASES) if (k !== 'co2') {
    const q = airKg[k] * MBAR_PER_KG;
    inert += q; molarEq += q * (M_CO2 / ATMOSPHERE_SPECIES[k].molarMass);
  }
  const b = inert - partialMbar;
  const d = Math.hypot(b, 2 * Math.sqrt(partialMbar) * Math.sqrt(molarEq));
  const q = b >= 0 ? (molarEq / (0.5 * d + 0.5 * b)) * partialMbar : 0.5 * d - 0.5 * b;
  return nonnegative(q / MBAR_PER_KG, 'Масса при фазовом равновесии');
}

// At fixed T, a warm pole may lose at MOST its available seasonal stock or Q/L;
// a cold pole may gain at MOST its ability to remove L or the finite exchangeable
// inventory. The WELL-MIXED closing p_CO₂ must also be on the permitted side of
// each site's frost curve. In order of increasing saturation mass, feasible flow
// switches from hi to lo. At a shared threshold, keep the maximum compatible
// gross two-way exchange; if same-sign requests compete, share proportionally.
function balance(openingAirKg, sites) {
  const flux = byPole(k => sites[k].hi);
  const limits = POLES.filter(k => sites[k].hi !== sites[k].lo)
    .sort((a, b) => sites[a].thresholdKg - sites[b].thresholdKg);
  let i = 0;
  while (i < limits.length) {
    const t = sites[limits[i]].thresholdKg;
    const group = [limits[i++]];
    while (i < limits.length && sites[limits[i]].thresholdKg === t) group.push(limits[i++]);
    const atHi = finite(openingAirKg + (flux.north + flux.south), 'Обменный газ');
    if (atHi <= t) return flux;
    const span = finite(group.reduce((sum, k) => sum + sites[k].hi - sites[k].lo, 0), 'Интервал обмена');
    const amount = atHi - t;
    if (amount <= span) {
      const dep = group.reduce((sum, k) => sum - sites[k].lo, 0);
      const sub = group.reduce((sum, k) => sum + sites[k].hi, 0);
      // Starting at all-hi, first include the negative requests. Reduce any
      // positive requests only after deposition is fully funded (and vice versa).
      const depFraction = dep ? Math.min(1, amount / dep) : 0;
      const subFraction = amount <= dep || !sub ? 1 : Math.max(0, (span - amount) / sub);
      for (const k of group) flux[k] = sites[k].lo * depFraction + sites[k].hi * subFraction;
      return flux;
    }
    for (const k of group) flux[k] = sites[k].lo;
  }
  return flux;
}

/** state = {airKg:{co2,n2,ar,o2,co,other}, iceKg:{north,south}} (only accessible seasonal CO₂).
 * forcing = {seconds,north,south}, each site {areaM2,surfaceK,netFluxWm2,localPressureScale}.
 * T is an imposed boundary, scale is local dry P/mean P at uniform mole fraction;
 * neither is inferred from map colours, dates or a selected historical atmosphere.
 * Q=area×seconds×netFlux is what is independently LEFT for phase exchange, after
 * sensible/storage/other terms. Positive warms, negative removes heat. Not insolation!
 * Opening phase compatibility and closing saturation bound the transfer. No site
 * can sublimate newly deposited frost in this same step. This gives bounds for a
 * held boundary, not a time-resolved transport, pressure or temperature forecast. */
export function stepPolarExchange(state, forcing) {
  exactRecord(state, ['airKg','iceKg'], 'Явные обменные резервуары');
  exactRecord(forcing, ['seconds', ...POLES], 'Граничные условия');
  const opening = polarAirBudget(state.airKg);
  const ice = exactRecord(state?.iceKg, POLES, 'Доступный сезонный CO₂, кг');
  for (const k of POLES) nonnegative(ice[k], 'Твёрдый CO₂, кг');
  const inventory = finite(state.airKg.co2 + (ice.north + ice.south), 'Обменный CO₂, кг');
  const seconds = positive(forcing?.seconds, 'Продолжительность, с');
  const sites = byPole(k => {
    const s = exactRecord(forcing[k], ['areaM2','surfaceK','netFluxWm2','localPressureScale'], 'Полярная граница');
    const areaM2 = nonnegative(s?.areaM2, 'Площадь площадки');
    if (areaM2 > MARS_AREA_M2 / 2) throw new RangeError('Площадка превышает полушарие');
    const equilibriumPartialMbar = co2FrostPressureMbar(s.surfaceK);
    const scale = positive(s.localPressureScale, 'Множитель местного давления');
    const openingLocalPartialMbar = finite(opening.co2PartialMbar * scale, 'Местное pCO₂');
    const netFluxWm2 = finite(s.netFluxWm2, 'Остаток потока энергии для фазы');
    const suppliedHeatJ = finite(areaM2 * netFluxWm2 * seconds, 'Тепловой бюджет площадки');
    const canSub = suppliedHeatJ > 0 && openingLocalPartialMbar <= equilibriumPartialMbar * (1 + 8 * Number.EPSILON);
    const canDep = suppliedHeatJ < 0 && openingLocalPartialMbar >= equilibriumPartialMbar * (1 - 8 * Number.EPSILON);
    return { areaM2, surfaceK: s.surfaceK, netFluxWm2, localPressureScale: scale,
      equilibriumPartialMbar, openingLocalPartialMbar, suppliedHeatJ,
      thresholdKg: saturationAirKg(state.airKg, positive(equilibriumPartialMbar / scale, 'Равновесное pCO₂')),
      hi: canSub ? Math.min(ice[k], suppliedHeatJ / CO2_LATENT_J_KG) : 0,
      lo: canDep ? -Math.min(inventory, -suppliedHeatJ / CO2_LATENT_J_KG) : 0 };
  });
  const transfer = balance(state.airKg.co2, sites);
  const closingCo2Kg = nonnegative(state.airKg.co2 + (transfer.north + transfer.south), 'Конечный атмосферный CO₂');
  const closingIce = byPole(k => nonnegative(ice[k] - transfer[k], 'Конечный сезонный CO₂'));
  const next = { airKg: {...state.airKg, co2: closingCo2Kg}, iceKg: closingIce };
  const closing = polarAirBudget(next.airKg);
  const details = byPole(k => {
    const {thresholdKg, hi, lo, ...s} = sites[k];
    const netToAirKg = transfer[k] || 0; // + : seasonal cap → air; − : air → cap
    const latentUsedJ = finite(netToAirKg * CO2_LATENT_J_KG, 'Скрытая теплота');
    const unusedHeatJ = finite(s.suppliedHeatJ - latentUsedJ, 'Неизрасходованная энергия');
    return { ...s, netToAirKg, latentUsedJ, unusedHeatJ, openingIceKg: ice[k], closingIceKg: closingIce[k],
      closingLocalPartialMbar: closing.co2PartialMbar * s.localPressureScale,
      phase: netToAirKg > 0 ? 'sublimation' : netToAirKg < 0 ? 'deposition' : 'none' };
  });
  // Independent audits of the returned stocks (not a hardcoded zero). The last
  // kg, or joules of L×kg, can be below the precision of planet-sized inventories.
  const deltaGasKg = next.airKg.co2 - state.airKg.co2;
  const massResidual = deltaGasKg + ((closingIce.north - ice.north) + (closingIce.south - ice.south));
  const phaseHeat = (details.north.suppliedHeatJ - details.north.unusedHeatJ) +
                    (details.south.suppliedHeatJ - details.south.unusedHeatJ);
  return { affectsWorld: false, seconds, state: next, openingAir: opening, closingAir: closing,
    openingPressureMbar: opening.pressureMbar, closingPressureMbar: closing.pressureMbar,
    deltaPressureMbar: deltaGasKg * MBAR_PER_KG,
    openingCo2PartialMbar: opening.co2PartialMbar, closingCo2PartialMbar: closing.co2PartialMbar,
    ...details, co2MassResidualKg: finite(massResidual, 'Невязка массы'),
    energyResidualJ: finite(phaseHeat - deltaGasKg * CO2_LATENT_J_KG, 'Невязка скрытой энергии') };
}

// Reproducible, invented fixtures, NOT measured polar areas/stocks/fluxes or
// a recommended live initialization. Each call returns fresh, independent inputs.
export const POLAR_SCENARIOS = Object.freeze([
  Object.freeze({id:'opposed', title:'Север накапливает иней, юг отдаёт CO₂'}),
  Object.freeze({id:'stock-limited', title:'Малый запас исчерпан'}),
  Object.freeze({id:'no-energy', title:'Без теплового бюджета'})
]);
export function polarExchangeExampleInputs(id = 'opposed') {
  if (!POLAR_SCENARIOS.some(s => s.id === id)) throw new RangeError('Неизвестный полярный опыт');
  const site = (surfaceK, netFluxWm2) => ({surfaceK, netFluxWm2, areaM2: 2e11, localPressureScale: 1});
  return {
    state: {airKg: {co2:2.28e16, n2:4e14, ar:3e14, o2:2e13, co:8e12, other:0},
      iceKg:{north:2e14, south:id === 'stock-limited' ? 1e12 : 3e14}},
    forcing: {seconds:10 * SOL_MS / 1000, north:site(143, id === 'opposed' ? -12 : 0),
      south:site(153, id === 'no-energy' ? 0 : 22)}
  };
}
export function polarExchangeScenario(id = 'opposed') {
  const {state, forcing} = polarExchangeExampleInputs(id);
  return {id, title:POLAR_SCENARIOS.find(s => s.id === id).title, ...stepPolarExchange(state, forcing)};
}
