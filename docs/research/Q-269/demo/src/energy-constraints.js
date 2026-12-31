// Q02-b: independent local/whole-sphere scale checks and read-only phase audit.
// Never interpret the historical degree-equivalent reservoir as a physical energy stock.
import {MARS_AREA_M2, MARS_ENERGY_REFERENCE, STEFAN_BOLTZMANN, globalShortwave} from './energy.js';
const EARTH_DAY_SECONDS = 86400;
const SOL_SECONDS = 88775;
// Reference sites/measurements; NOT values for the fictitious source.
export const ENERGY_CONSTRAINT_REFERENCES = Object.freeze({
  cerberusDepositAreaKm2: 221, // Horvath et al. 2021, section 4.2
  cerberusDepositVolumeM3: Object.freeze({min: 1.1e7, max: 2.8e7}),
  jezeroThermalInertia: Object.freeze({min: 180, max: 605}), // as observed by MEDA, different terrains
  insightConductivityWmK: Object.freeze({min: .037, max: .041}), // measured .039 +/- .002 at 0.03-0.37 m
  insightThermalInertiaAssumedRange: Object.freeze({min: 160, max: 230}), // constraints used in Grott et al., not independent observations of k and density
  insightSpecificHeatAssumedJkgK: 630
});
// The material and temperature range for an illustrative hot body are assumptions,
// not inferred thermal conditions of Horvath's ancient deposit or our chamber.
export const ANALOGUE_SCENARIO = Object.freeze({
  bulkDensityKgM3: Object.freeze({min: 1000, max: 3000}),
  specificHeatJkgK: Object.freeze({min: 630, max: 1200}),
  sensibleTemperatureDropK: Object.freeze({min: 200, max: 1000})
});
const finite = (name,v) => { if (!Number.isFinite(v)) throw new RangeError(name);return v; };
const nn = (name,v) => { if (finite(name,v)<0) throw new RangeError(name);return v; };
const positive = (name,v) => { if (finite(name,v)<=0) throw new RangeError(name);return v; };
const fraction = (name,v) => { if (nn(name,v)>1) throw new RangeError(name);return v; };
const interval = (min,max)=>Object.freeze({min,max});
const bounds = (name,r) => {
  const min=finite(name,r?.min), max=finite(name,r?.max);
  if(min>max)throw new RangeError(name);
  return interval(min,max);
};

/** Homogeneous semi-infinite conduction for a local, externally imposed step at z=0.
 * For thermal inertia Γ=sqrt(kρc), Q/A=2Γ ΔT sqrt(t/π). No lapse, radiation or fluid coupling.
 * This is the energy of the *maintained* surface step, not the energy of an impulse.
 */
export function imposedSurfaceStep({thermalInertia, deltaK, seconds}) {
  const gamma = positive('Тепловая инерция',thermalInertia), d = finite('Изменение температуры',deltaK),
    t = nn('Время шага, с',seconds);
  const c = finite('Площадная ёмкость отклика', 2 * gamma * Math.sqrt(t / Math.PI));
  const energy=finite('Энергия шага', c*d);
  return {effectiveStepCapacityJm2K:c, conductedJm2:energy, meanConductiveWm2:t>0?energy/t:null};
}

/** Analytic *sinusoidal* e-folding depth of a homogeneous conduction half-space.
 * Not the depth of the impact or the active geologic source; not a hard depth cutoff.
 */
export function thermalPenetration({conductivityWmK, volumetricCapacityJm3K, periodSeconds}) {
  const k=positive('Теплопроводность',conductivityWmK),c=positive('Объёмная теплоёмкость',volumetricCapacityJm3K),
    time=positive('Период',periodSeconds);
  const diffusivity = finite('Температуропроводность', k/c);
  if(diffusivity<=0)throw new RangeError('Температуропроводность вне разрешения');
  const depth=finite('Глубина затухания',Math.sqrt(diffusivity*(time/Math.PI)));
  return {thermalDiffusivityM2s:diffusivity, eFoldingDepthM:depth, layerCapacityJm2K:finite('Ёмкость слоя',depth*c),
    thermalInertia:finite('Тепловая инерция',Math.sqrt(k)*Math.sqrt(c))};
}

/** From a declared material volume (not automatically a subsurface chamber) with
 * constant specific heat and given cooling interval. No latent/reaction heat. Fraction
 * must be explicitly supplied: zero heat transfer to the named receiver is valid.
 * Time and area describe the conditional delivery, not a derived thermal transport law.
 */
export function declaredSensibleSource({bulkVolumeM3,bulkDensityKgM3,specificHeatJkgK,temperatureDropK,
  deliveredFraction, footprintM2, releaseSeconds}) {
  const volume=nn('Объём горячего материала',bulkVolumeM3), density=positive('Плотность',bulkDensityKgM3),
    cp=positive('Удельная теплоёмкость',specificHeatJkgK), delta=nn('Остывание, K',temperatureDropK),
    delivered=fraction('Доля переданной энергии',deliveredFraction),
    area=positive('Площадь передачи',footprintM2), seconds=positive('Время передачи',releaseSeconds);
  if(area>MARS_AREA_M2)throw new RangeError('Площадь больше сферы Марса');
  const mass=finite('Масса',volume*density), stock=finite('Условная теплота остывания',mass*cp*delta),
    transfer=finite('Переданная энергия',stock*delivered), outside=stock-transfer;
  const localJm2=finite('Передача на площадь',transfer/area), globalJm2=finite('Передача на сферу',transfer/MARS_AREA_M2);
  return {scope:'declared-analogue-only',massKg:mass,sensibleHeatJ:stock,deliveredJ:transfer,
    notDeliveredJ:outside, footprintFraction:area/MARS_AREA_M2, meanFootprintJm2:localJm2,
    meanFootprintWm2:finite('Поток на площадь',localJm2/seconds), meanSphereJm2:globalJm2,
    meanSphereWm2:finite('Поток на сферу',globalJm2/seconds)};
}

/** Independent scenario vs historical IR instrument benchmark. The scene must be
 * a thought experiment with specified uniform temperature and grey layer,
 * not current TOA net power of the world. The returned difference is NOT ASR-OLR.
 */
export function uniformRadiationContext({uniformSurfaceK, absorptivityRange, irradiationWm2, bondAlbedoRange}) {
  const t=nn('Равномерная гипотетическая T, K',uniformSurfaceK),
    eps=bounds('Диапазон ИК-поглощения',absorptivityRange), a=bounds('Диапазон альбедо',bondAlbedoRange);
  for(const x of [eps.min,eps.max,a.min,a.max])fraction('Радиативная доля',x);
  const black=finite('Чёрнотельный поток',STEFAN_BOLTZMANN*t**4),
    outgoingWm2=interval(black*(1-eps.max/2),black*(1-eps.min/2));
  const ref = MARS_ENERGY_REFERENCE,
    measured = interval(ref.annualEmittedWm2-ref.annualEmittedUncertaintyWm2,ref.annualEmittedWm2+ref.annualEmittedUncertaintyWm2);
  const absorbedRangeWm2=interval(globalShortwave(irradiationWm2,a.max).globalMeanAbsorbedWm2,
    globalShortwave(irradiationWm2,a.min).globalMeanAbsorbedWm2);
  return {scope:'uniform-conditional-radiation',uniformSurfaceK:t, blackSurfaceWm2:black, outgoingWm2,
    historicalOlrWm2:measured, relativeToHistoricalOlrWm2:interval(outgoingWm2.min-measured.max,outgoingWm2.max-measured.min),
    absorbedRangeWm2,
    // At equilibrium with the finite geologic source exhausted, ASR must equal OLR.
    // These are paired end-members of THIS imagined case only, never actual Mars fluxes.
    conditionalNetToaWm2:interval(absorbedRangeWm2.min-outgoingWm2.max,absorbedRangeWm2.max-outgoingWm2.min),
    referenceAbsorbedWm2:globalShortwave(irradiationWm2,.25).globalMeanAbsorbedWm2,
    actualWorldOlrWm2:null,actualWorldNetToaWm2:null};
}

/** Separate local column: use the ACTUAL model's complete selected-step reports. The
 * coefficients .334 and 2.500 MJ/kg are those of hydrology.js, not added heat sources.
 * No summing over the Martian surface, no mass transfer to global gas or code coupling.
 */
export function auditWaterHeat(column,siteId) {
  if(!['valles','hellas','olympus'].includes(siteId)||!column?.energy||!column?.flows)throw new TypeError('Нужна модельная водная колонка');
  const toJ=(name,v)=>finite(name,finite(name,v)*1e6), f=column.flows, e=column.energy;
  const flow = key => nn('Поток H2O: '+key,f[key]);
  const F=334000, V=2500000, S=F+V;
  const heatJm2={melt:finite('Таяние',F*flow('melt')), freeze:finite('Замерзание',-F*flow('freeze')),
    evaporation:finite('Испарение',V*flow('evaporation')), condensation:finite('Конденсация',-V*flow('condensation')),
    sublimation:finite('Сублимация',S*flow('sublimation')), deposition:finite('Осаждение',-S*flow('deposition'))};
  const phaseAbsorbedJm2=finite('Списано на фазовые переходы',heatJm2.melt+heatJm2.evaporation+heatJm2.sublimation),
    phaseReleasedJm2=finite('Возвращено фазовыми переходами',-heatJm2.freeze-heatJm2.condensation-heatJm2.deposition),
    latentNetJm2=phaseAbsorbedJm2-phaseReleasedJm2,
    boundaryJm2=toJ('Граничная энергия',e.boundaryHeatMJ), sensibleJm2=toJ('Чувствительная теплота',e.sensibleHeatMJ),
    reportedLatentJm2=toJ('Отчёт по скрытой теплоте',e.latentHeatMJ);
  // Cross-check independently from the transfer counts, not simply re-display the report.
  return {siteId,scope:'local-model-complete-earth-day',boundaryJm2,sensibleJm2,phaseAbsorbedJm2,phaseReleasedJm2,
    latentNetJm2,reportedLatentJm2,latentClosureJm2:finite('Невязка фаз',reportedLatentJm2-latentNetJm2),
    closureJm2:finite('Невязка всей колонки',boundaryJm2-sensibleJm2-latentNetJm2),heatJm2,
    sourceAttributionToGeologyJm2:null};
}

const refs=ENERGY_CONSTRAINT_REFERENCES, assumptions=ANALOGUE_SCENARIO;
const V=refs.cerberusDepositVolumeM3, A=refs.cerberusDepositAreaKm2*1e6, gamma=refs.jezeroThermalInertia;
function buildContext() {
  const scenarioSources=['min','max'].map(x=>declaredSensibleSource({
    bulkVolumeM3:V[x], bulkDensityKgM3:assumptions.bulkDensityKgM3[x],
    specificHeatJkgK:assumptions.specificHeatJkgK[x], temperatureDropK:assumptions.sensibleTemperatureDropK[x],
    deliveredFraction:1, footprintM2:A, releaseSeconds:EARTH_DAY_SECONDS}));
  const sensibleHeatJ=interval(scenarioSources[0].sensibleHeatJ,scenarioSources[1].sensibleHeatJ);
  const step = ['min','max'].map(x=>imposedSurfaceStep({thermalInertia:gamma[x],deltaK:1,seconds:EARTH_DAY_SECONDS}));
  const referenceStep1KJ=interval(step[0].conductedJm2*MARS_AREA_M2,step[1].conductedJm2*MARS_AREA_M2);
  const analogueShareOfStep1K=interval(sensibleHeatJ.min/referenceStep1KJ.max,sensibleHeatJ.max/referenceStep1KJ.min);
  const k=refs.insightConductivityWmK,G=refs.insightThermalInertiaAssumedRange;
  // Γ²/k = ρc *within the SAME trial*. Use independent corners as an envelope,
  // not a confidence interval of measured Γ/k. k/G determines sqrt(diffusivity).
  const depth=(conductivity,inertia)=>thermalPenetration({conductivityWmK:conductivity,
    volumetricCapacityJm3K:inertia**2/conductivity,periodSeconds:SOL_SECONDS});
  const depthRangeM=interval(depth(k.min,G.max).eFoldingDepthM,depth(k.max,G.min).eFoldingDepthM);
  return Object.freeze({analogue:Object.freeze({depositAreaKm2:refs.cerberusDepositAreaKm2,depositVolumeM3:V,
    assumedMaterial:assumptions,sensibleHeatJ,referenceStep1KJ,analogueShareOfStep1K,actualReservoirJ:null,
    depositMeanThicknessM:interval(V.min/A,V.max/A),
    idealOneDayMeanFootprintWm2:interval(scenarioSources[0].meanFootprintWm2,scenarioSources[1].meanFootprintWm2),
    idealOneDayMeanSphereWm2:interval(scenarioSources[0].meanSphereWm2,scenarioSources[1].meanSphereWm2),
    transferFractionScenario:1,actualSourceFootprintM2:null}),
  regolith:Object.freeze({jezeroThermalInertia:gamma, stepCapacityJm2K:interval(step[0].effectiveStepCapacityJm2K,step[1].effectiveStepCapacityJm2K),
    insightDiurnalEFoldingDepthM:depthRangeM, actualWorldHeatCapacityJm2K:null}),
  radiation:Object.freeze(uniformRadiationContext({uniformSurfaceK:273.15,absorptivityRange:{min:0,max:1},
    irradiationWm2:MARS_ENERGY_REFERENCE.normalAtMeanDistanceWm2,bondAlbedoRange:{min:.23,max:.26}}))});
}
const context=buildContext();
/** Fits the archived sample selected by the user. Const reference comparisons are
 * available before v4/v5; local phase audits only exist once columns are active.
 */
export function energyConstraintsDiagnostic(snapshot) {
  if (!snapshot?.daily||!Number.isInteger(snapshot.day))throw new TypeError('Нужен снимок с суточным шагом');
  const h=snapshot.hydrology, ids=['valles','hellas','olympus'];
  if(h&&(!Array.isArray(h.sites)||h.sites.length!==ids.length))throw new TypeError('Неизвестный набор водных колонок');
  return {scope:'read-only-constraints',...context, hydrology:h?{fromDay:h.fromDay,seconds:EARTH_DAY_SECONDS,
    sites:h.sites.map((column,i)=>auditWaterHeat(column,ids[i])),globalCouplingJ:null,co2PhaseHeatJm2:null}:null};
}
