// Research only, never imported from the live world. Amount units: mol per sampled square metre.
// NaCl is a scenario analogue. CO2* formal neutral component has CO2 stoichiometry.
// K0 is stoichiometric, mol CO2*/kg H2O/atm; K1,K2,Kw use the same free molal scale.
// Positive strong base and strong acid are explicit hypothetical neutral NaOH/HCl stocks.
export const MW=.01801528; // kg/mol H2O, identical to the native water ledger
const pos=x=>Number.isFinite(x)&&x>0, nn=x=>Number.isFinite(x)&&x>=0;
const valid=(o,keys,test,desc)=>{for(const k of keys)if(!test(o[k]))throw new RangeError(desc+': '+k);};
function normalize(q,k){
  const u={liquidCarbonMol:0, NaOHmol:0,HClmol:0,dissolvedSaltKg:0,drySaltKg:0,...q};
  valid(u,['pressureAtm'],pos,'positive required');
  valid(u,['waterKg','gasCO2Mol','nonCO2DryMol','waterVaporMol','liquidCarbonMol','NaOHmol','HClmol','dissolvedSaltKg','drySaltKg'],nn,'finite nonnegative required');
  valid(k,['K0','K1','K2'],nn,'finite nonnegative constants');valid(k,['Kw'],pos,'positive Kw required');
  if(k.K1===0&&k.K2!==0)throw RangeError('K2 without K1');
  if(!u.waterKg&&u.dissolvedSaltKg)throw RangeError('dissolved salt in dry packet');
  if(u.waterKg && (u.NaOHmol+u.HClmol)/u.waterKg>1)throw RangeError('strong-acid/base control outside <=1 mol/kg experiment');
  const g=u.nonCO2DryMol+u.waterVaporMol, g0=g+u.gasCO2Mol,ct=u.gasCO2Mol+u.liquidCarbonMol;
  if(!pos(g0))throw RangeError('no initial gas volume/particles for pressure contact');
  return {...u,g,g0,ct};
}
// At imposed fugacity-equivalent *partial pressure* under the stated conditional K0:
// carbonate and water equilibria plus electroneutrality. Adjust free water basis for
// OH-, HCO3- and CO3-- formation. NaOH supplied one O atom per ion pair initially.
// Neutral CO2* pools already combine aqueous CO2+carbonic acid: hydration shells
// and actual molecular speciation within CO2* are not individually resolved.
export function liquidAtPressure(u,k,p){
  const W=u.waterKg,A=u.NaOHmol-u.HClmol,c=k.K0*p;
  if(!W)return {freeWaterKg:0,aqMol:0,CO2star:0,HCO3:0,CO3:0,H:0,OH:0,pHm:null,chargeResidualMol:0};
  const H2Ocorrect=W+MW*u.NaOHmol;
  // Eliminate W analytically from charge balance after solvent balance:
  // Substitution leaves the coefficient of h equal to one. b and b2 multiply HCO3/OH and CO3 below.
  const a=A/H2Ocorrect, b=1-a*MW, b2=2-a*MW;
  const B1=b*(k.K1*c+k.Kw),B2=b2*k.K1*k.K2*c;
  // h+a-B1/h-B2/h^2=0. Lower/upper bracket is independent of pH priors.
  let lo=0,hi=Math.max(1,Math.abs(a)+Math.sqrt(B1)+Math.cbrt(B2));
  function f(h){return h+a-B1/h-B2/(h*h);}
  while(f(hi)<0)hi*=2;
  let h;
  if(!B2){const z=Math.hypot(a,2*Math.sqrt(B1));h=a>=0?2*B1/(z+a):(z-a)/2;}
  else {
    // At positive a, directly bracket near root (important for alkaline/extremely tiny C).
    const z=Math.hypot(a,2*Math.sqrt(B1)),h0=a>=0?2*B1/(z+a):(z-a)/2;
    lo=h0;hi=Math.min(hi, h0+Math.cbrt(B2)+Math.sqrt(B2/h0)); 
    for(let i=0;i<80;i++){const m=(lo+hi)/2;if(m===lo||m===hi)break;
      if(f(m)<0)lo=m;else hi=m;}h=(lo+hi)/2;
  }
  const b1=k.K1*c/h,b2m=k.K2*b1/h,oh=k.Kw/h;
  const w=H2Ocorrect/(1+MW*(b1+b2m+oh));
  const xc=w*c, xb=w*b1, x2=w*b2m, xh=w*h, xo=w*oh;
  return {freeWaterKg:w,aqMol:xc+xb+x2,CO2star:xc,HCO3:xb,CO3:x2,H:xh,OH:xo,
    pHm:-Math.log10(h),chargeResidualMol:xh+A-xb-2*x2-xo};
}
// No carbonate minerals, no net dissolution of the spectator NaCl, no new carbon.
// Fixed-P piston is closest to the native parcel (finite dry gas + water-vapour packet,
// mechanically pressure-equilibrated, variable V). It is NOT mass-equilibrated with an infinite atmosphere.
// Rigid and imposed-pressure experiments deliberately have DIFFERENT boundary conditions.
export function solve(packet,k,{law='piston'}={}){
  if(!['piston','rigid','imposed'].includes(law))throw RangeError('unknown gas boundary');
  const u=normalize(packet,k),p0=u.pressureAtm*u.gasCO2Mol/u.g0;
  let gas=null,pg=null,pEq=0,c,phase='gas-present';
  const pOf=n=>law==='rigid'?u.pressureAtm*n/u.g0:(u.g===0?u.pressureAtm:u.pressureAtm*n/(u.g+n));
  const chemicalAt=p=>liquidAtPressure(u,k,p);
  if(law==='imposed'){pg=pEq=p0;c=chemicalAt(pg);}
  else if(!u.waterKg || !u.ct || !k.K0){gas=u.ct;pg=pEq=pOf(gas);c=chemicalAt(pg);}
  else if(law==='piston'&&u.g===0){
    c=chemicalAt(u.pressureAtm);
    if(c.aqMol<u.ct){gas=u.ct-c.aqMol;pg=pEq=u.pressureAtm;}
    else {
      // Vanishing pure-gas packet: there is no gas partial pressure. Inverting the
      // aqueous inventory gives a virtual fugacity, not a pressure in a non-existent headspace.
      phase='no-gas';gas=0;pg=null;
      let l=0,r=u.pressureAtm;for(let i=0;i<100;i++){const m=(l+r)/2;if(m===r||m===l)break;
        if(chemicalAt(m).aqMol<u.ct)l=m;else r=m;}pEq=(l+r)/2;c=chemicalAt(pEq);
    }
  }else{
    let l=0,r=u.ct;for(let i=0;i<100;i++){
      const n=(l+r)/2;if(n===r||n===l)break;
      if(n+chemicalAt(pOf(n)).aqMol<u.ct)l=n;else r=n;
    }
    gas=(l+r)/2;pg=pEq=pOf(gas);c=chemicalAt(pg);
  }
  const dry=!u.waterKg;
  const carbonResidual=gas===null?null:gas+c.aqMol-u.ct;
  const wBound=dry?0:MW*(c.HCO3+c.CO3+c.OH);
  const Werr=dry?0:c.freeWaterKg+wBound-MW*u.NaOHmol-u.waterKg;
  // kg free water + formal waters bound in this reduced basis, including acid/base stock.
  // Formal solvent balance and charge close H/O; no claim to a resolved hydration enthalpy.
  return {law,phase,initialPartialAtm:p0,gasCO2PartialAtm:pg,equivalentAqueousPressureAtm:pEq,
    finalGasCO2Mol:gas,volumeRatio:gas===null?null:law==='rigid'?1:(u.g+gas)/u.g0,
    finalTotalPressureAtm:gas===null||phase==='no-gas'?null:law==='rigid'?u.pressureAtm*(u.g+gas)/u.g0:u.pressureAtm,
    ...c,carbonResidualMol:carbonResidual,openRequiredCarbonMol:gas===null?c.aqMol-u.liquidCarbonMol:null,
    formalWaterResidualKg:Werr,formalChemBoundWaterKg:wBound,saltLiquidKg:u.dissolvedSaltKg,saltDryKg:u.drySaltKg,
    strongNaEqMol:dry?0:u.NaOHmol,strongClEqMol:dry?0:u.HClmol,
    dryNaOHmol:dry?u.NaOHmol:0,dryHClmol:dry?u.HClmol:0};
}
// Fractional equilibration bracket for a single fixed-condition interval. xi = k_eff*t is
// dimensionless, input not measured. This does not claim kinetic identification on Mars.
export function uptakeFraction(xi){if(xi===Infinity)return 1;if(!nn(xi))throw RangeError('invalid exposure');return -Math.expm1(-xi);}
