// Q-02. Read-only diagnostics and a SEPARATE offline thought experiment.
// Neither the world engines nor hydrology import this module. No date opens a chapter.
import {incidentSolarPotential, MEAN_MARS_SOLAR_WM2} from './solar-presentation.js';

export const STEFAN_BOLTZMANN = 5.670374419e-8; // CODATA W m^-2 K^-4
export const MARS_AREA_M2 = 4 * Math.PI * 3_389_500 ** 2; // at the NASA mean radius, spherical approximation
export const MARS_ENERGY_REFERENCE = Object.freeze({
  normalAtMeanDistanceWm2: MEAN_MARS_SOLAR_WM2, bondAlbedo: 0.25, // NASA Mars Fact Sheet
  annualEmittedWm2: 111.7, annualEmittedUncertaintyWm2: 2.4, // Creecy et al. 2022, observed/integrated OLR
  annualIncomingWm2: 147.24, // time- and globe-average in the same paper; already divided by four
  backgroundGeothermalModelWm2: 0.022, backgroundGeothermalModelUncertaintyWm2: 0.001 // InSight inversion, not an impact measurement
});
const finite = (name, x) => {
  if (!Number.isFinite(x)) throw new RangeError(name + ': требуется конечное число');
  return x;
};
const nonneg = (name, x) => {
  if (finite(name, x) < 0) throw new RangeError(name + ': требуется неотрицательное число');
  return x;
};
const positive = (name, x) => {
  if (finite(name, x) <= 0) throw new RangeError(name + ': требуется положительное число');
  return x;
};
const fraction = (name, x) => {
  if (nonneg(name, x) > 1) throw new RangeError(name + ': доля вне 0…1');
  return x;
};

/** A fixed reference orbit if distanceRatio=1, not the ephemeris for a selected date. */
export function solarAtDistanceRatio(distanceRatio) {
  positive('r/r₀', distanceRatio);
  return finite('Солнечный поток', MEAN_MARS_SOLAR_WM2 / distanceRatio / distanceRatio);
}
/** Sphere intercepts light over pi*r², spreads it over 4*pi*r². Bond albedo of the whole planet. */
export function globalShortwave(irradianceWm2, bondAlbedo) {
  const incoming = nonneg('S', irradianceWm2) / 4, a = fraction('A', bondAlbedo);
  return {globalMeanIncomingWm2: incoming, globalMeanReflectedWm2: incoming * a,
    globalMeanAbsorbedWm2: incoming * (1 - a)};
}
/** q.model values are changes over ONE EARTH DAY of the selected engine, not radiative powers. */
export function energyDiagnostic(snapshot, location) {
  const d = snapshot?.daily;
  if (!d || typeof d.engine !== 'string') throw new TypeError('Нужен снимок с суточным климатическим шагом');
  const heat = nonneg('Прямой модельный нагрев', d.heat), gh = finite('Парниковый член', d.greenhouse);
  const cooling = finite('Релаксация', d.cooling), total = finite('Суточное изменение температуры', d.temperature);
  const resolvedCO2 = d.engine === 'climate-v5' || d.engine === 'climate-v6' || d.engine === 'climate-v7' || d.engine === 'climate-v8' || d.engine === 'climate-v9';
  const shortwave = globalShortwave(MEAN_MARS_SOLAR_WM2, MARS_ENERGY_REFERENCE.bondAlbedo);
  return {scope: 'read-only-diagnostic', reference: MARS_ENERGY_REFERENCE,
    shortwave: {...shortwave, localIncomingWm2: location == null ? null :
      incidentSolarPotential(location.lat, location.lon, location.sun).upperWm2},
    model: {engine: d.engine, directKPerEarthDay: heat, greenhouseProxyKPerEarthDay: gh,
      greenhouseBasis: resolvedCO2 ? 'co2-partial-pressure' :
        (['climate-v1', 'climate-v2', 'climate-v3', 'climate-v4'].includes(d.engine) ? 'total-pressure' : 'unspecified'),
      co2ProxyKPerEarthDay: resolvedCO2 ? gh : null, coolingKPerEarthDay: cooling,
      totalKPerEarthDay: total, closureKPerEarthDay: heat + gh + cooling - total,
      remainingHeatDegreeEq: snapshot.geology == null ? null : nonneg('Остаток', snapshot.geology.heat)},
    unknown: {worldNetToaWm2: null, geologicalWm2: null, reservoirJ: null, groundShortwaveWm2: null,
      worldOlrWm2: null, worldEffectiveHeatCapacityJm2K: null, energyDeliveredToIceJm2: null}};
}

/**
 * OFFLINE only. Supply assumed total J and the actual HEATED footprint, independently
 * of the crater outline. Output on a m² of the whole sphere; never infer Q from °C-eq.
 */
