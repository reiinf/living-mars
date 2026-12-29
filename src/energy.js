// Q-02. Read-only diagnostics and a SEPARATE offline thought experiment.
// Neither the world engines nor hydrology import this module. No date opens a chapter.
import {incidentSolarPotential, MEAN_MARS_SOLAR_WM2} from './geochemistry.js';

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
export function scalePatchToPlanet({reservoirJ, heatedAreaM2, localExcessWm2}) {
  const area = nonneg('Площадь источника', heatedAreaM2);
  if (area > MARS_AREA_M2) throw new RangeError('Пятно больше планеты');
  const areaFraction = area / MARS_AREA_M2;
  return {areaFraction, reservoirJm2: nonneg('Запас Дж', reservoirJ) / MARS_AREA_M2,
    maxReleaseWm2: nonneg('Локальный тепловой поток', localExcessWm2) * areaFraction};
}

/** Quasistatic grey layer in radiative equilibrium; assume black uniform surface, SW-transparent layer. */
function radiationCoefficient(irAbsorptivity) {
  return STEFAN_BOLTZMANN * (1 - fraction('ИК-поглощение слоя', irAbsorptivity) / 2);
}
export function greyEquilibriumK({irradianceWm2, bondAlbedo, irAbsorptivity}) {
  const {globalMeanAbsorbedWm2} = globalShortwave(irradianceWm2, bondAlbedo);
  return finite('Равновесие', (globalMeanAbsorbedWm2 / radiationCoefficient(irAbsorptivity)) ** 0.25);
}

/**
 * OFFLINE uniform sphere slab (no meteorology/latent heat). All inputs explicit, no world fallback.
 * reservoirJm2 uses whole-planet area, as does areaHeatCapacityJm2K. Outside boundary: SW/IR only.
 * Backward Euler: C(T1-T0) + dt*k*T1^4 = dt*ASR + min(E0, dt*Fmax).
 * Returns measured-from-state balances, not a reconstruction that forces a zero residual.
 */
export function stepEnergyScenario(state, parameters, dtSeconds) {
  const t0 = nonneg('Ts, K', state.surfaceK), e0 = nonneg('Запас, Дж/м²', state.reservoirJm2);
  const dt = nonneg('Интервал, с', dtSeconds), c = positive('Ёмкость, Дж/(м²·К)', parameters.areaHeatCapacityJm2K);
  const release = nonneg('Предел потока из запаса', parameters.maxReleaseWm2);
  const sw = globalShortwave(parameters.irradianceWm2, parameters.bondAlbedo);
  const k = radiationCoefficient(parameters.irAbsorptivity);
  const requested = Math.min(e0, finite('Дж за интервал', release * dt));
  let e1 = e0 - requested;
  // Debit only energy representable by the stock. Round the remaining stock UP
  // one ULP if subtraction would overspend the release cap. A tiny inaccessible
  // debit stays in the reservoir: there must be no unspent-but-emitted heat.
  if (e0 - e1 > requested) {
    const bits = new DataView(new ArrayBuffer(8));
    bits.setFloat64(0, e1); bits.setBigUint64(0, bits.getBigUint64(0) + 1n);
    e1 = Math.min(e0, bits.getFloat64(0));
  }
  const eTransfer = e0 - e1;
  const incoming = finite('Поглощённые Дж/м²', dt * sw.globalMeanAbsorbedWm2);
  const geoWm2 = dt === 0 ? 0 : eTransfer / dt;
  const forcing = finite('Суммарный поток', sw.globalMeanAbsorbedWm2 + geoWm2);
  const equilibrium = finite('Равновесие слоя', (forcing / k) ** 0.25);
  let t1 = t0;
  if (dt > 0) {
    // At T0 and Teq the implicit equation has opposite signs, irrespective of dt.
    // Bisect in K so a large but finite test step cannot step through absolute zero or overshoot Teq.
    let low = Math.min(t0, equilibrium), high = Math.max(t0, equilibrium);
    for (let i = 0; i < 80; i++) {
      const t = low + (high - low) * 0.5;
      if (t === low || t === high) break;
      const residual = finite('Численная область баланса', c * (t - t0) + dt * (k * t ** 4 - forcing));
      if (residual > 0) high = t; else low = t;
    }
    t1 = low + (high - low) * 0.5;
  }
  const olr = finite('Исходящий ИК', k * t1 ** 4);
  const emitted = finite('Излучённые Дж/м²', dt * olr), storage = finite('Изменение тепла слоя', c * (t1 - t0));
  const closure = finite('Невязка', storage + (e1 - e0) - (incoming - emitted));
  return {state: {surfaceK: t1, reservoirJm2: e1}, flux: {...sw, outgoingWm2: olr,
    geologicalTransferWm2: geoWm2, netToaWm2: sw.globalMeanAbsorbedWm2 - olr},
    ledger: {seconds: dt, absorbedJm2: incoming, emittedJm2: emitted, internalTransferJm2: eTransfer,
      surfaceStorageDeltaJm2: storage, reservoirDeltaJm2: e1 - e0, closureJm2: closure}};
}

/**
 * Separate limit, NOT a phase solver. Per m² of one patch; E MUST already be delivered
 * AT THE ICE, not incident radiation above the atmosphere. Applies only to a declared
 * pressure/solution regime permitting liquid, all initial ice equally cold, constant cp,
 * selected mass warmed and melted, no sublimation, conduction losses or other sinks.
 * Not simulation output; existing hydrology already accounts for latent heat.
 */
export function iceMeltCeiling({availableAtIceJm2, iceKgM2, iceK, meltK, specificHeatIceJkgK, latentFusionJkg, liquidPermitted}) {
  if (liquidPermitted === false || liquidPermitted == null || availableAtIceJm2 == null)
    return {status: 'not-applicable', upperBoundKgM2: null};
  if (liquidPermitted !== true) throw new TypeError('Нужно задать условие существования жидкости');
  const e = nonneg('Доставленная ко льду энергия', availableAtIceJm2), m = nonneg('Масса льда', iceKgM2);
  const deltaK = positive('Температура плавления', meltK) - positive('Температура льда', iceK);
  if (deltaK < 0) throw new RangeError('Перегретый лёд вне условий этого эксперимента');
  const perKg = finite('Теплота на 1 кг', positive('Ёмкость льда', specificHeatIceJkgK) * deltaK + positive('Теплота плавления', latentFusionJkg));
  return {status: 'conditional-ceiling', upperBoundKgM2: Math.min(m, e / perKg), heatingAndFusionJkg: perKg};
}
