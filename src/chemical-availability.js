// Q-04B: a *single* finite contact. Not imported by the world model.
// This conditional reference case is deliberately not a Mars brine solver.
export const GYPSUM_BENCH = 'pure-water-gypsum-25C-1atm';
const H2O = 0.018015, S = 0.03206, Ca = 0.040078, SO4 = S + 4 * 0.015999;
const gypsumKgPerMol = Ca + SO4 + 2 * H2O;
const saturatedMolPerKgWater = 0.01508; // TOTAL S(VI); USGS PHREEQC v3 Example 2, Table 13.
const waterPreparationJPerKg = 438_000; // rounded ice ~0 C -> liquid 25 C, no losses; not Mars surface flux
export const GYPSUM_REFERENCE = Object.freeze({ gypsumKgPerMol, sulfurKgPerMol:S,
  crystalWaterKgPerMol:2*H2O, saturatedMolPerKgWater, waterPreparationJPerKg,
  log10K25:-4.58, temperatureK:298.15, pressureAtm:1 });

const referenceFields = {
  scope:'non-active-benchmark', localSulfurMol:null, localChemicalEnergyJ:null, rateMolPerDay:null
};
function validate(value, key, upper=Infinity) {
  if (value != null && (!Number.isFinite(value) || value < 0 || value > upper)) {
    throw new RangeError(`${key} must be a finite number in [0, ${upper}], or null if unknown`);
  }
}
function missingResult(status, missing) {
  return {...referenceFields, status, missing, releasedUpperMolS:null};
}

// Initial water and ice are separate, explicitly declared reservoirs. Treat no
// property as measured or as zero by default. 'exposedFraction' applies only to
// gypsum, not the whole sample. No simulation clock, day, area or region input.
export function gypsumReleaseBenchmark(input={}) {
  if (input.basis !== GYPSUM_BENCH) return missingResult('outside-reference', ['basis']);
  // A scenario must not quietly inherit this calibration if it also declares
  // conflicting (or explicitly unknown) local conditions.
  const referenceConditions = {temperatureK:298.15, pressureAtm:1, initialWaterKind:'pure'};
  const unsupported = Object.keys(referenceConditions).filter(k => Object.hasOwn(input,k) && input[k] !== referenceConditions[k]);
  if (unsupported.length) return missingResult('outside-reference', unsupported);
  const required = ['rockKg','gypsumMassFraction','exposedFraction', 'initialLiquid25Kg','iceAtMeltKg','heatForWaterJ'];
  for (const key of required) validate(input[key], key, key.endsWith('Fraction') ? 1 : Infinity);
  const missing = required.filter(key => input[key] == null);
  if (missing.length) return missingResult('unknown-inputs', missing);
  const {rockKg,gypsumMassFraction,exposedFraction,initialLiquid25Kg,iceAtMeltKg,heatForWaterJ} = input;
  const gypsumKg = rockKg * gypsumMassFraction;
  const bulkGypsumMol = gypsumKg / gypsumKgPerMol;
  const exposedGypsumMol = bulkGypsumMol * exposedFraction;
  // Use only as much heat/ice as can be used to prepare warm solvent. A dry
  // solid cannot generate its own first solvent by dissolving its bound water.
  const iceMeltedAndWarmedKg = Math.min(iceAtMeltKg, heatForWaterJ / waterPreparationJPerKg);
  const solventBeforeKg = initialLiquid25Kg + iceMeltedAndWarmedKg;
  const heatSpentJ = Math.min(heatForWaterJ, iceMeltedAndWarmedKg * waterPreparationJPerKg);
  // Reference solubility is per FINAL kg of solvent. Hydration water is debited
  // from the solid only for formula units actually transferred into solution:
  // x <= m * (W_before + 2 * M_H2O * x).
  const solventCeilingMol = saturatedMolPerKgWater * solventBeforeKg / (1 - 2*H2O*saturatedMolPerKgWater);
  const x = Math.min(exposedGypsumMol, solventCeilingMol);
  const crystalWaterReleasedKg = 2*H2O*x;
  const result = {...referenceFields, status:'conditional', missing:[], gypsumKg, bulkGypsumMol,
    bulkGypsumSulfurKg:bulkGypsumMol*S, exposedGypsumMol, solventCeilingMol,
    releasedUpperMolS:x, releasedUpperKgS:x*S, releasedUpperMolCa:x,
    solidGypsumRemainingMol:bulkGypsumMol-x, exposedGypsumRemainingMol:exposedGypsumMol-x,
    iceMeltedAndWarmedKg, iceRemainingKg:iceAtMeltKg-iceMeltedAndWarmedKg,
    heatSpentJ, heatRemainingJ:heatForWaterJ-heatSpentJ,
    solventBeforeKg, crystalWaterReleasedKg, solventAfterKg:solventBeforeKg+crystalWaterReleasedKg};
  if (Object.values(result).some(v => typeof v === 'number' && !Number.isFinite(v))) {
    throw new RangeError('Benchmark inputs exceed finite arithmetic');
  }
  return result;
}

// An *independent instantaneous* thermodynamic diagnostic for arbitrary test
// solutions at the reference temperature/pressure, not the integrated work of
// the above contact. Activities here are dimensionless, NOT molalities.
export function gypsumDrivingForce25({calciumActivity, sulfateActivity, waterActivity}={}) {
  const inputs = {calciumActivity,sulfateActivity,waterActivity};
  for (const [k,v] of Object.entries(inputs)) validate(v,k,k==='waterActivity' ? 1 : Infinity);
  if (Object.values(inputs).some(v=>v==null)) return {status:'unknown-activities', saturationIndex:null, deltaGJPerMol:null};
  if (Object.values(inputs).some(v=>v===0)) return {status:'log-undefined', saturationIndex:null, deltaGJPerMol:null};
  const saturationIndex = Math.log10(calciumActivity)+Math.log10(sulfateActivity)+2*Math.log10(waterActivity)-GYPSUM_REFERENCE.log10K25;
  const deltaGJPerMol = 8.31446261815324 * GYPSUM_REFERENCE.temperatureK * Math.LN10 * saturationIndex;
  return {status:'conditional', saturationIndex, deltaGJPerMol};
}
