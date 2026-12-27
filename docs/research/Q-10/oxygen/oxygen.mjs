// O2 research controls; q is equivalent weight, never partial pressure.
export const K=Object.freeze({radiusM:3389500,gravityMS2:3.71,secondsPerEarthDay:86400,molarMassO2KgMol:.0319988,gasConstant:8.31446261815324,molarMassFeOEquivalentKgMol:.071844,capacityMbarEq:.02,diameterOfFictionalCraterM:12000});
export const marsM2=4*Math.PI*K.radiusM**2, apertureM2=Math.PI*(K.diameterOfFictionalCraterM/2)**2;
export const kgM2PerMbarEq=100/K.gravityMS2,feOPerO2=4*K.molarMassFeOEquivalentKgMol/K.molarMassO2KgMol;
const pos=(x,label)=>{if(!Number.isFinite(x)||x<0)throw RangeError(label);return x;};
const unit=(x,label)=>{if(pos(x,label)>1)throw RangeError(label);return x;};
export function impingementKgM2S(pO2Pa,gasK){
 pos(pO2Pa,'p(O2), Pa');if(!(gasK>0&&Number.isFinite(gasK)))throw RangeError('Gas temperature, K');
 // One-sided thermal flux into a plane from an isotropic ideal gas. NOT net oxidation.
 return pO2Pa*Math.sqrt(K.molarMassO2KgMol/(2*Math.PI*K.gasConstant*gasK));
}
// Disjoint projected areas; probabilities are chosen assumptions, not dry/wet kinetics.
// Unspecified surface makes no contribution IN THIS SCENARIO (no extrapolation).
export function surfaceSupport(parts){
 let assigned=0,effective=0;for(const p of parts){
  const area=pos(p.areaM2,'footprint, m2'),dry=unit(p.dry,'dry'),wet=unit(p.wet,'wet');
  const gd=unit(p.gammaDry,'dry uptake probability'),gw=unit(p.gammaWet,'wet uptake probability');
  if(dry+wet>1+2e-15)throw RangeError('overlapping wet/dry fractions');
  assigned+=area;effective+=area*(dry*gd+wet*gw);
 }
 if(assigned>marsM2*(1+2e-15))throw RangeError('area exceeds planet');
 return {assignedM2:assigned,effectiveM2:effective,effectivePlanetFraction:effective/marsM2};
}
// One uniform reservoir: zero or finite reactive FeO equivalent per assigned square metre.
// A null mineral measurement gives an upper bound using ONLY the existing 0.02 capacity.
// Do not pool unrelated, impermeable or geographically unconnected mineral stocks.
export function uniformTrial({support,accessibleFeOKgM2=null}){
 const {assignedM2,effectivePlanetFraction}=surfaceSupport(support);
 if(accessibleFeOKgM2!==null)pos(accessibleFeOKgM2,'accessible FeO equivalent per assigned square metre');
 const stockCap=accessibleFeOKgM2===null?Infinity:(assignedM2/marsM2)*accessibleFeOKgM2/feOPerO2/kgM2PerMbarEq;
 return ({airO2MbarEq,boundO2MbarEq,capMbarEq,pO2Pa,tempC,seconds=86400})=>{
  pos(airO2MbarEq,'air oxygen');pos(boundO2MbarEq,'bound oxygen');pos(capMbarEq,'existing cap');pos(seconds,'seconds');
  const J=impingementKgM2S(pO2Pa,tempC+273.15);
  // Frozen composition and T within the interval; fraction depletes with available gas.
  const possible=J*seconds*effectivePlanetFraction/kgM2PerMbarEq;
  const uptake=airO2MbarEq===0?0:airO2MbarEq*(-Math.expm1(-possible/airO2MbarEq));
  return Math.min(uptake,Math.max(0,Math.min(capMbarEq,stockCap)-boundO2MbarEq));
 };
}
// Minimal bookkeeping candidate, NOT a calibrated Fe–O2 rate: VII genesis, no sites.
export function constantLegacyFraction(fraction){
 unit(fraction,'per Earth model day fraction');
 return ({airO2MbarEq,boundO2MbarEq,capMbarEq})=>Math.min(pos(airO2MbarEq,'air oxygen')*fraction,Math.max(0,pos(capMbarEq,'existing cap')-pos(boundO2MbarEq,'bound oxygen')));
}
export const exposedCrater=(gamma=1,accessibleFeOKgM2=null)=>uniformTrial({support:[{areaM2:apertureM2,dry:1,wet:0,gammaDry:gamma,gammaWet:0}],accessibleFeOKgM2});

