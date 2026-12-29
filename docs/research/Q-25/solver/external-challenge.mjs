// A structural falsification, NOT a calibrated Martian phase-transfer experiment.
// Nomura et al. (2006), p424, carbon-budget discussion: DIC in the *fraction of seawater
// that became sea ice*, evaluated under conservative DIC assumption. The percentages
// are authors' estimates, NOT three direct independently measured mass fractions.
export function neglectedDrainageChallenge(){
 const reference={iceFraction:.323,underlyingLiquidFraction:.669,gasFraction:.008};
 let binaryGivenIce={iceFraction:reference.iceFraction,underlyingLiquidFraction:0,gasFraction:1-reference.iceFraction};
 let binaryFitGas={iceFraction:1-reference.gasFraction,underlyingLiquidFraction:0,gasFraction:reference.gasFraction};
 return {source:'https://doi.org/10.1111/j.1600-0889.2006.00204.x',sourcePage:424,
  definition:'Normalized elemental C in frozen fraction of seawater (not total tank), estimated at -10 C air; natural multicomponent seawater and finite headspace; not IX conditions.',
  reference,binaryGivenIce,binaryFitGas,
  gasOverestimateFactorIfIceCorrect:binaryGivenIce.gasFraction/reference.gasFraction,
  iceOverestimateFactorIfGasCorrect:binaryFitGas.iceFraction/reference.iceFraction,
  missingCompartmentAbsoluteFraction:reference.underlyingLiquidFraction,
  conclusion:'The single loss destination plus ice-like store cannot match all three reported destination fractions. Do not equate loss of liquid with atmospheric source or ice trap. No coefficient from this experiment is applied to IX.'};
}
