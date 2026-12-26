// Q-03C. Counterfactual lab only; never imported by a world engine.
// A source budget is a single allocation over an interval, not a recurrent heat grant.
import {ANALOGUE_SCENARIO, ENERGY_CONSTRAINT_REFERENCES as REF} from './energy-constraints.js';
import {INSIGHT_WAVE_REFERENCE as SOIL} from './energy-bounds.js';

const DAY = 86400, TM = 273.15, TRIPLE_PA = 611.657, LF = 334000, LS = 2834000,
  ICE_CP = 2000, RV = 461.5;
function num(name, n, min = 0, strict = false) {
  if (!Number.isFinite(n) || (strict ? n <= min : n < min)) throw new RangeError(name);
  return n;
}
function frac(name, n) {num(name, n); if (n > 1) throw new RangeError(name); return n;}

// Homogeneous plate: T(0,t)=T0, k*dT/dz(d,t)=q, T(z,0)=T0. At its base,
// ΔT = q*d/k * f(αt/d²). Initially the warm front does not reach the cold cap's
// top. The short-time semi-infinite expression avoids subtractive cancellation;
// first reflected image is O(exp(-1/Fo)), <4e-44 below the switch.
export function basalResponseFraction(fo) {
  num('Fo', fo);
  if (fo < .01) return 2 * Math.sqrt(fo / Math.PI);
  let series = 0;
  for (let odd = 1; odd < 129; odd += 2) {
    series += Math.exp(-odd * odd * Math.PI ** 2 * fo / 4) / (odd * odd);
  }
  return Math.max(0, Math.min(1, 1 - 8 * series / Math.PI ** 2));
}

// Unit-area lens under the same insulating cap. No fluid circulation, surface solar
// pulse, prior warming, heat arriving from below after source cut-off, or source reset.
// Unknown accessible ice/pore pressure != zero. Necessary screens, never a predicted yield.
export function coldLensScreen({sourceJ, share, footprintM2, basalFluxWm2, seconds,
  surfaceK, soilDepthM, conductivityWmK, diffusivityM2s, iceKgM2, pressurePa}) {
  num('sourceJ',sourceJ); frac('share',share); num('footprintM2',footprintM2,0,true);
  num('basalFluxWm2',basalFluxWm2); num('seconds',seconds); num('surfaceK',surfaceK,0,true);
  if (surfaceK >= TM) throw new RangeError('This screen requires a cold surface');
  num('soilDepthM',soilDepthM,0,true); num('conductivityWmK',conductivityWmK,0,true);
  num('diffusivityM2s',diffusivityM2s,0,true);
  if (iceKgM2 !== null) num('iceKgM2',iceKgM2);
  if (pressurePa !== null) num('pressurePa',pressurePa);
  const budgetJm2 = num('budget',sourceJ * share / footprintM2);
  const inputJm2 = Math.min(budgetJm2, num('flux integral',basalFluxWm2 * seconds));
  const heaterOnSeconds = basalFluxWm2 > 0 ? inputJm2 / basalFluxWm2 : 0;
  const fo = num('Fo',diffusivityM2s * heaterOnSeconds / soilDepthM ** 2);
  // While on, bare basal T increases monotonically; without new heat its maximum
  // through the interval is at cutoff. An additional cold mass/phase sink can lower it.
  const scaleK = num('steady rise',basalFluxWm2 * soilDepthM / conductivityWmK);
  const dryBasePeakK = num('peak',surfaceK + scaleK * basalResponseFraction(fo));
  // Subtract the delayed identical step after cutoff; heat already in the slab leaks
  // to the cold boundary. This is the present temperature, not the earlier maximum.
  const fAt = t => basalResponseFraction(num('Fo',diffusivityM2s * t / soilDepthM ** 2));
  const dryBaseAtHorizonK = heaterOnSeconds === seconds ? dryBasePeakK : num('horizon',
    surfaceK + scaleK * Math.max(0, fAt(seconds) - fAt(Math.max(0,seconds-heaterOnSeconds))));
  const steadyThresholdWm2 = num('steady threshold',conductivityWmK * (TM - surfaceK) / soilDepthM);
  const meltCostJkg = LF + ICE_CP * (TM - surfaceK); // 2 kJ/kg/K: explicit constant-CP scenario
  const reasons = [];
  if (iceKgM2 === 0) reasons.push('no-ice');
  if (inputJm2 === 0) reasons.push('no-delivered-energy');
  if (dryBasePeakK < TM) reasons.push('base-too-cold');
  if (pressurePa !== null && pressurePa <= TRIPLE_PA) reasons.push('no-open-pure-liquid-window');
  const unknowns = [];
  if (iceKgM2 === null) unknowns.push('accessible-ice');
  if (pressurePa === null) unknowns.push('local-pressure');
  const status = reasons.length ? 'no-go-in-this-test' : unknowns.length ? 'undetermined' : 'not-ruled-out';
  // Generous bound: sensible+latent cost of just the fraction being melted;
  // the plate itself, evaporation and all other sinks are NOT charged on this line.
  const liquidUpperDuringWindowKgM2 = reasons.length ? 0 : unknowns.length ? null : Math.min(iceKgM2, inputJm2 / meltCostJkg);
  return {scope:'one-shot-conditional-screen',status,reasons,unknowns,liquidUpperDuringWindowKgM2,
    dryBasePeakK, dryBaseAtHorizonK, steadyThresholdWm2, meltCostJkg, heaterOnSeconds, budgetJm2, inputJm2,
    unspentJm2: budgetJm2-inputJm2};
}

// Murphy & Koop (2005), eq. 7: flat H2O ice; K -> Pa. Not a liquid boundary.
export function saturationOverIcePa(T) {
  if (!Number.isFinite(T) || T <= 110 || T > 273.16) throw new RangeError('ice surface T, K');
  return Math.exp(9.550426 - 5723.265/T + 3.53068*Math.log(T) - .00728332*T);
}

// Fixed-volume, closed gas packet over a held ice-temperature boundary. T_gas need
// not equal T_surface. Limit by donor stock and latent heat *supplied/removed*.
// This is an upper equilibrium exchange per test, not a daily rate/film observation.
export function frostExchange({surfaceK, gasK, headspaceM3M2, iceKgM2, vaporKgM2,
  heatingJm2, coolingJm2}) {
  num('gasK',gasK,0,true); num('headspaceM3M2',headspaceM3M2,0,true);
  num('iceKgM2',iceKgM2); num('vaporKgM2',vaporKgM2); num('heatingJm2',heatingJm2); num('coolingJm2',coolingJm2);
  const eqPa = saturationOverIcePa(surfaceK);
  const massPerPa = num('massPerPa',headspaceM3M2 / (RV * gasK),0,true);
  const partialBeforePa = num('partialBeforePa',vaporKgM2 / massPerPa);
  const towardGas = eqPa*massPerPa - vaporKgM2;
  const vaporChangeKgM2 = towardGas >= 0 ? Math.min(towardGas,iceKgM2,heatingJm2/LS)
    : -Math.min(-towardGas,vaporKgM2,coolingJm2/LS);
  const vapor = vaporKgM2 + vaporChangeKgM2;
  return {scope:'closed-packet-only',eqPa,partialBeforePa,partialAfterPa:vapor/massPerPa,
    vaporKgM2:vapor,iceKgM2:iceKgM2-vaporChangeKgM2,
    vaporChangeKgM2,latentAbsorbedJm2:vaporChangeKgM2*LS};
}

// Reproduce the report table. Values are alternative thought experiments, NOT pools
// from different sources or the source's physical energy inferred from world °C-eq.
export function earlyNicheBenchmarks() {
  const v=REF.cerberusDepositVolumeM3;
  const Q=e=>v[e]*ANALOGUE_SCENARIO.bulkDensityKgM3[e]*ANALOGUE_SCENARIO.specificHeatJkgK[e]*ANALOGUE_SCENARIO.sensibleTemperatureDropK[e];
  const base={share:.0001,footprintM2:1e6,seconds:7*DAY,surfaceK:210.15,soilDepthM:.3,
    conductivityWmK:SOIL.moleConductivityWmK,diffusivityM2s:SOIL.diurnalDiffusivityM2s,
    iceKgM2:1,pressurePa:700};
  // The .019 row deliberately tests delivery at a background-sized flux, not
  // an additional permanent energy supply. All rows debit the same kind of cap.
  return [ .019, 1, 10, 20 ].map(basalFluxWm2=>({basalFluxWm2,
    low:coldLensScreen({...base,sourceJ:Q('min'),basalFluxWm2}),
    high:coldLensScreen({...base,sourceJ:Q('max'),basalFluxWm2})}));
}
