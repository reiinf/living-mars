// Q-04D: abiotic closed-inventory test. 1 model square metre; all chemical moles
// are hypotheses, not canonical reservoirs. No feedback into hydrology or atmosphere.
const R=8.31446261815324, T_REF=298.15, DAY=86400;
const keys=['fayalite','acidH','counterionCl','releasedFeII','releasedSilicic'];
export const defaultParameters=Object.freeze({
  enabled:true, pH:4, activationKJMol:79.5, brineFactorAt23Wt:.1,
  maxExposedAreaM2:1, contactWaterKg:1, minimumLiquidKg:1e-6, stableOnly:true, liquidusToleranceC:0
});
function range(x,min,max,id){if(!Number.isFinite(x)||x<min||x>max)throw RangeError(id);return x;}
function validateLedger(old){
  if(!old||keys.length!==Object.keys(old).length)throw TypeError('closed mineral ledger');
  for(const k of keys)range(old[k],0,1e9,k);
  if(Math.abs(old.acidH+2*old.releasedFeII-old.counterionCl)>1e-9)throw Error('charge ledger');
  return old;
}
function validate(p){
  range(p.pH,2,7,'acidic / near neutral test');range(p.activationKJMol,0,120,'Ea');
  range(p.brineFactorAt23Wt,.001,1,'brine multiplier');range(p.maxExposedAreaM2,0,1e5,'surface');
  range(p.contactWaterKg,1e-9,1e5,'contact mass');range(p.minimumLiquidKg,1e-12,1,'operational minimum');range(p.liquidusToleranceC,0,.1,'interpolation screen tolerance');
  if(typeof p.enabled!=='boolean'||typeof p.stableOnly!=='boolean')throw TypeError('flags');
}
export function begin({fayaliteMol=.1, acidMol=.02}={}){
  return validateLedger({fayalite:fayaliteMol,acidH:acidMol,counterionCl:acidMol,releasedFeII:0,releasedSilicic:0});
}
// Exposed formal Fe-rich endmember. The rate law is an Fo6 analogue at 25 °C,
// not a measured rate for a frozen Martian sample or pure fayalite.
export function referenceRate(pH){
  range(pH,2,7,'pH bracket');
  const h=10**(-pH);
  return 1e4*(1.1e-10*h**.69+3.2e-14+1.2e-16*h**(-.31));
}
export function elements(old){
  validateLedger(old);
  const x=old.fayalite,e=old.acidH,f=old.releasedFeII,s=old.releasedSilicic,cl=old.counterionCl;
  return {Fe:2*x+f,Si:x+s,O:4*x+4*s,H:e+4*s,Cl:cl,netCharge:e+2*f-cl};
}
export function fromView(view,siteId) {
  const geo=view?.geochemistry?.sites?.find(x=>x.siteId===siteId);
  const i=view?.geochemistry?.sites?.indexOf(geo),col=view?.hydrology?.sites?.[i];
  if(!geo||!col?.diagnostics)throw Error('Requires the selected V6 hydrology and geochemistry column');
  const d=col.diagnostics;
  return {liquidKg:col.liquid,stable:d.bulkCanRetainLiquid,tempK:col.groundTempC+273.15,
    waterActivity:geo.waterActivity,saltMassFraction:geo.saltMassFraction,poreKg:d.poreRetainedKgM2,
    meltPointC:d.meltPointC,pressureMbar:d.localPressureMbar,pCO2Mbar:geo.gasPartialsMbar.co2,pO2Mbar:geo.oxygenPartialMbar};
}
export function condition(input,minLiquidKg=1e-6,stableOnly=true,liquidusToleranceC=0){
  if(!input)throw TypeError('contact condition');
  range(input.liquidKg,0,1e5,'liquid water');range(input.tempK,50,400,'temperature');
  if(typeof input.stable!=='boolean')throw TypeError('stability');
  if(input.liquidKg>0){
    range(input.waterActivity,1e-12,1,'water activity');range(input.saltMassFraction,0,.23300001,'NaCl analogue');
  } else if(input.waterActivity!==null||input.saltMassFraction!==null)throw TypeError('dry liquid chemistry undefined');
  if(input.liquidKg<minLiquidKg)return 'absent-or-below-screen';
  if(stableOnly&&!input.stable){
    // Diagnostic numerical sensitivity, not physical supercooling. Use the same
    // vapour-equilibrium expression as V6, plus a small declared liquidus margin.
    const {tempK,pressureMbar,meltPointC,waterActivity}=input;
    const tc=tempK-273.15,pEq=6.11657*Math.exp((2.5/.0004615)*(1/273.16-1/tempK))*waterActivity;
    const canTolerate=liquidusToleranceC>0&&Number.isFinite(meltPointC)&&Number.isFinite(pressureMbar)
      &&pressureMbar>6.11657&&pressureMbar>=pEq&&tc>=meltPointC-liquidusToleranceC;
    if(!canTolerate)return 'liquid-not-retained';
  }
  return 'eligible';
}
/** Fe2SiO4 + 4 H+ → 2 Fe2+ + H4SiO4.
 * Counterion conserved. No redox energy, no H2, no expectation Fe stays dissolved.
 * Released means retained analytical equivalents, not concentrations or persistent ions.
 * The H+ ledger represents finite hypothetical acid equivalents, not constant free H+.
 * pH is a CONDITIONAL kinetic label, not inferred from inventory/acidity; activity may
 * change before exhaustion, and reverse reactions/complexation/precipitation not resolved.
 * Fitting pH/area or acid inventory on V6 temperatures would be circular.
 */
export function advance(old,input,dtSeconds,options={}){
  validateLedger(old);range(dtSeconds,0,DAY,'seconds in substep');
  const p={...defaultParameters,...options};validate(p);
  const contact=condition(input,p.minimumLiquidKg,p.stableOnly,p.liquidusToleranceC);
  // A deliberately simple contact-area proxy; true rock surface & connected pores unknown.
  const wetted=contact==='eligible'?Math.min(1,input.liquidKg/p.contactWaterKg):0;
  let potential=0,thermalFactor=null,saltFactor=null,ratePerM2S=null;
  // No kinetic extrapolation far beyond the cold/warm conditions of the scenario.
  const supported=input.tempK>=250&&input.tempK<=323.15;
  if(p.enabled&&supported&&wetted>0&&dtSeconds>0){
    thermalFactor=Math.exp(-1000*p.activationKJMol/R*(1/input.tempK-1/T_REF));
    saltFactor=p.brineFactorAt23Wt**(Math.min(1,input.saltMassFraction/.233));
    ratePerM2S=referenceRate(p.pH)*thermalFactor*saltFactor;
    potential=ratePerM2S*p.maxExposedAreaM2*wetted*dtSeconds;
  }
  const extent=Math.max(0,Math.min(potential,old.fayalite,old.acidH/4));
  const next={fayalite:Math.max(0,old.fayalite-extent),acidH:Math.max(0,old.acidH-4*extent),
    counterionCl:old.counterionCl,releasedFeII:old.releasedFeII+2*extent,releasedSilicic:old.releasedSilicic+extent};
  const b=elements(old),a=elements(next);
  const residual=Object.fromEntries(Object.keys(b).map(k=>[k,a[k]-b[k]]));
  return {state:next,contact,supported,dtSeconds,extentMol:extent,unlimitedPotentialMol:potential,
    exposureM2Seconds:p.maxExposedAreaM2*wetted*dtSeconds,thermalFactor,saltFactor,ratePerM2S,
    limit:extent===0?'none':extent===potential?'kinetics':old.fayalite<old.acidH/4?'mineral':'acid-equivalents',
    atomResidualMol:residual,netChargeMol: a.netCharge,
    energyInJ:null,energyOutJ:null,deltaGJmol:null,liquidMassChangeKg:0,dryGasMassChangeKg:0,
    affectedCanonicalState:false};
}
