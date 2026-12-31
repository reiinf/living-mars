// Q-02C. Isolated frequency-domain experiment, not a time step or global climate law.
// Pure functions; no imports, I/O, clock, world state or energy stock.
// See docs/research/Q-02C-thermal-waves.md for units, observations and limits.
const TWO_PI = 2 * Math.PI;
function value(name, n, strictlyPositive = true) {
  if (!Number.isFinite(n) || (strictlyPositive ? n <= 0 : n < 0))
    throw new RangeError(name);
  return n;
}
export const INSIGHT_WAVE_REFERENCE = Object.freeze({
  solSeconds: 88775, orbitalSeconds: 686.98 * 86400,
  diurnalDiffusivityM2s: 3.93e-8, diurnalDiffusivityErrorM2s: .39e-8,
  annualDiffusivityM2s: 3.63e-8, annualDiffusivityErrorM2s: .53e-8,
  surfaceThermalInertia: 183, surfaceInertiaError: 25,
  moleConductivityWmK: .039, moleConductivityErrorWmK: .002,
  backCapCenterDepthM: .017, centerDepthErrorM: .0011,
  moleLengthM: .4, tiltDegrees: 30,
  observedSeasonalLagSols: 20.9, observedSeasonalLagErrorSols: 2
});
// Imposed surface temperature harmonic on a homogeneous conductive half-space.
// Represents local amplitude ratios and unwrapped phase delay (not pulse arrival).
export function harmonicGround({periodSeconds, diffusivityM2s, depthM}) {
  const p = value('periodSeconds', periodSeconds);
  const a = value('diffusivityM2s', diffusivityM2s);
  const z = value('depthM', depthM, false);
  const skinM = value('skinM', Math.sqrt(a) * Math.sqrt(p / Math.PI));
  const phaseLagRad = value('phaseLagRad', z / skinM, false);
  return {skinM, amplitudeRatio: Math.exp(-phaseLagRad), phaseLagRad,
    lagSeconds: value('lagSeconds', phaseLagRad / TWO_PI * p, false)};
}
// Local surface flux amplitude per K, its phase lead +pi/4, and magnitude of
// the oscillating integrated heat content per surface K (NOT a slab heat capacity).
export function harmonicStorage({periodSeconds, thermalInertia}) {
  const p = value('periodSeconds', periodSeconds);
  const inertia = value('thermalInertia', thermalInertia);
  const sqrtOmega = Math.sqrt(TWO_PI / p);
  return {
    conductiveFluxPerKWm2: value('conductiveFluxPerKWm2', inertia * sqrtOmega),
    fluxLeadRad: Math.PI / 4,
    heatContentAmplitudeJm2K: value('heatContentAmplitudeJm2K', inertia / sqrtOmega),
    heatContentLagRad: Math.PI / 4,
    meanCycleFluxWm2: 0 // oscillatory component, no assertion about steady background
  };
}
// Analytic spatial average of exp[-(1+i)*z/d] over a local vertical interval.
// Factor H = exp[-(1+i)*top/d] * (1-exp[-(1+i)*x])/[(1+i)*x].
// atan2 on the relative factor avoids losing cycles for a deep interval.
// Near x=0 a series avoids subtractive cancellation.
export function intervalResponse({periodSeconds, diffusivityM2s, topM, bottomM}) {
  const h = harmonicGround({periodSeconds, diffusivityM2s, depthM: topM});
  value('bottomM', bottomM, false);
  if (bottomM < topM) throw new RangeError('bottomM < topM');
  const x = value('width/skinM', (bottomM - topM) / h.skinM, false);
  let re, im;
  if (x < 1e-5) {
    re = 1 - x / 2;
    im = -x / 2 + x*x / 3;
  } else {
    const e = Math.exp(-x);
    const numerRe = 1 - e * Math.cos(x), numerIm = e * Math.sin(x);
    re = .5 * (numerRe + numerIm) / x;
    im = .5 * (numerIm - numerRe) / x;
  }
  const phaseLagRad = h.phaseLagRad - Math.atan2(im, re);
  return {amplitudeRatio: h.amplitudeRatio * Math.hypot(re, im),
    phaseLagRad, lagSeconds: value('lagSeconds', phaseLagRad / TWO_PI * periodSeconds, false)};
}
// Independent frequency cross-check: do not use fitted annual diffusivity or
// measured annual phase in the prediction. Geometry follows probe centreline.
export function annualPredictionFromSol({
  diffusivityM2s = INSIGHT_WAVE_REFERENCE.diurnalDiffusivityM2s,
  topM = INSIGHT_WAVE_REFERENCE.backCapCenterDepthM, tiltDegrees = INSIGHT_WAVE_REFERENCE.tiltDegrees
} = {}) {
  value('tiltDegrees', tiltDegrees, false);
  if (tiltDegrees > 90) throw new RangeError('tiltDegrees > 90');
  const r = INSIGHT_WAVE_REFERENCE;
  const bottomM = topM + r.moleLengthM * Math.cos(tiltDegrees * Math.PI / 180);
  const result = intervalResponse({periodSeconds:r.orbitalSeconds, diffusivityM2s, topM, bottomM});
  return {topM, bottomM, ...result, lagSols:result.lagSeconds/r.solSeconds};
}
