// Climate VIII only. An equilibrium-T anomaly (K), not joules or an IR flux.
// Marinova et al. 2005, doi:10.1029/2004JE002306, their unmodified CO2 control,
// equations 17,27 / section 5.2; opacity fit 600–10,000 PA (6–100 MBAR).
const SIGMA=5.670374419e-8, ABSORBED=586.2*(1-.25)/4;
export const CO2_TARGET_REFERENCE_MBAR=6.36*.955; // preserve VII's reference constant
export function narrowCO2Target(p){
  if(!Number.isFinite(p)||p<0)throw RangeError('Требуется неотрицательное pCO₂, мбар');
  const q=Math.max(6,Math.min(p,100));
  const eq=x=>(ABSORBED*(1+.75*.004*(100*x)**.4551)/SIGMA)**.25;
  // Outside the fit, retain the previous empirical slope, never extrapolate the power law.
  return eq(q)-eq(CO2_TARGET_REFERENCE_MBAR)+.017*(p-q);
}
