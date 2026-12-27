// climate-v5: finite dry-atmosphere and source/sink ledgers. Every stored q_i is a
// mass per reference unit area expressed as equivalent weight in mbar:
// q_i = g*(kg_i/m²)/100, NOT the species' partial pressure in a mixed gas.
// No planetary H₂O: the three independent local water columns are not a global inventory.
// All coefficients and the residual geological gas mixture are scenario assumptions.
const G_MARS=3.71;
export const ATMOSPHERE_SPECIES=Object.freeze({
  co2:Object.freeze({molarMass:44.0095}),
  n2:Object.freeze({molarMass:28.0134}),
  ar:Object.freeze({molarMass:39.948}),
  o2:Object.freeze({molarMass:31.9988}),
  co:Object.freeze({molarMass:28.0101}),
  // Other is an explicitly unresolved, inactive bucket, not evidence that no other
  // molecules exist. A representative molar mass is needed only for a custom test state.
  other:Object.freeze({molarMass:40})
});
const KEYS=Object.keys(ATMOSPHERE_SPECIES),RESERVOIRS=['air','deep','bound','escaped'];
export const ATMOSPHERE_PARAMETERS=Object.freeze({
  oxygenBindingCapacityMbarEq:.02,
  // This is the established accelerated game rate, NOT the MAVEN measured escape.
  escapeFraction:.00045,
  defaultOxidationFraction:.015
});
// Trainer et al. (2019), doi:10.1029/2019JE006175: reference ratios of the rounded
// reported non-O₂ dry gases, normalized to the remaining actual historical fraction.
// O₂ is determined by the previous engine's p_O₂, not by inserting the SAM average.
// CO and CO₂ are separate; no inferred global H₂O, no extra unmeasured trace assignment.
const DRY_RATIOS=Object.freeze({co2:95.1,n2:2.59,ar:1.94,o2:0,co:.058,other:0});
// Scenario residual deep mixture by MASS (not volumetric abundance). Do not interpret
// it as observed composition of the fictional volcanic pocket; O₂ is not supplied.
const DEEP_RATIOS=Object.freeze({co2:.92,n2:.06,ar:.018,o2:0,co:.002,other:0});
const sum=v=>KEYS.reduce((a,k)=>a+v[k],0), map=f=>Object.fromEntries(KEYS.map(k=>[k,f(k)]));
const molarSum=v=>KEYS.reduce((a,k)=>a+v[k]/ATMOSPHERE_SPECIES[k].molarMass,0);
const molarFraction=(v,k,n=molarSum(v))=>n>0?v[k]/ATMOSPHERE_SPECIES[k].molarMass/n:0;
const partial=(v,k)=>sum(v)*molarFraction(v,k);
const finite=v=>Number.isFinite(v)&&v>=0;
const unit=v=>finite(v)&&v<=1;
const clamp=v=>Math.max(0,Math.min(1,v));
const validate=v=>{
  if(!v||RESERVOIRS.some(r=>!v[r]||KEYS.some(k=>!finite(v[r][k]))||!Number.isFinite(sum(v[r]))))
    throw Error('Некорректный резервуар атмосферы');
  if(!Number.isFinite(RESERVOIRS.reduce((a,r)=>a+sum(v[r]),0)))throw Error('Некорректная суммарная масса атмосферы');
};
const capacityOf=options=>{
  const c=options?.oxygenBindingCapacityMbarEq??ATMOSPHERE_PARAMETERS.oxygenBindingCapacityMbarEq;
  if(!finite(c))throw Error('Некорректная ёмкость связывания кислорода');
  return c;
};
// Reserve exactly the existing total weight after splitting a normalized mixture.
// CO₂ receives the arithmetic residual, not an additional physical source.
function split(total,weights){
  const denominator=sum(weights);
  const v=map(k=>k==='co2'?0:total*(weights[k]/denominator));
  v.co2=total-sum(v);
  return v;
}
/** Migration: P and p_O₂ are the two known historical observations of this model.
 * Assign new dry composition and split the REMAINING, not initial, deep stock.
 * Bound and escaped begin tracking at this boundary, not from planetary genesis.
 */
export function openAtmosphere(pressureMbar,oxygenMbar,remainingGasMbarEq){
  if(![pressureMbar,oxygenMbar,remainingGasMbarEq].every(finite)||oxygenMbar>pressureMbar)
    throw Error('Некорректный переход атмосферы');
  const o2Fraction=pressureMbar?oxygenMbar/pressureMbar:0,norm=sum(DRY_RATIOS);
  const x=map(k=>k==='o2'?o2Fraction:(1-o2Fraction)*DRY_RATIOS[k]/norm);
  const weight=map(k=>x[k]*ATMOSPHERE_SPECIES[k].molarMass);
  const air=split(pressureMbar,weight),deep=split(remainingGasMbarEq,DEEP_RATIOS);
  const state={air,deep,bound:map(()=>0),escaped:map(()=>0)};
  validate(state);
  return state;
}
function diagnose(state,capacity){
  const pressureMbar=sum(state.air),n=molarSum(state.air);
  const species=Object.fromEntries(KEYS.map(k=>{
    const weightMbarEq=state.air[k],moleFraction=molarFraction(state.air,k,n);
    return [k,{weightMbarEq,kgM2:weightMbarEq*100/G_MARS,partialMbar:pressureMbar*moleFraction,moleFraction}];
  }));
  const totals=Object.fromEntries(RESERVOIRS.map(k=>[k,sum(state[k])]));
  totals.total=RESERVOIRS.reduce((a,k)=>a+totals[k],0);
  return {pressureMbar,oxygenMbar:species.o2.partialMbar,
    meanMolarMass:n>0?pressureMbar/n:null,species,totals,
    oxygenBindingRemainingMbarEq:Math.max(0,capacity-state.bound.o2)};
}
export function diagnoseAtmosphere(state,options){
  validate(state);
  return diagnose(state,capacityOf(options));
}
/** Daily deterministic step. Work only with conserved mass equivalents. Oxygen binding
 * records O₂-derived oxygen material retained in the mineral pool; it is not the mass
 * of the entire oxide. This is a finite simplified uptake, no re-emission or phototrophy.
 * The degassing equation, reservoir activity and equal escape fraction follow climate-v3.
 */
export function stepAtmosphere(old,{
  tempC,weather,volatiles,initialGasMbarEq,oxygenOxidationFraction=ATMOSPHERE_PARAMETERS.defaultOxidationFraction,
  oxygenBindingCapacityMbarEq=ATMOSPHERE_PARAMETERS.oxygenBindingCapacityMbarEq,
  escapeFraction=ATMOSPHERE_PARAMETERS.escapeFraction,escapeOperator=null,compensateEscape=false,escapeCarry=null
}){
  validate(old);
  const capacity=capacityOf({oxygenBindingCapacityMbarEq});
  if(![weather,volatiles,initialGasMbarEq].every(finite)||
     !unit(oxygenOxidationFraction)||!unit(escapeFraction)||(tempC!==undefined&&!Number.isFinite(tempC)))
    throw Error('Некорректные параметры шага атмосферы');
  const state=Object.fromEntries(RESERVOIRS.map(r=>[r,{...old[r]}]));
  const flows={degassed:map(()=>0),bound:map(()=>0),escaped:map(()=>0)};
  const oldPressure=sum(old.air),deepTotal=sum(old.deep);
  const gasActivity=initialGasMbarEq>0?Math.sqrt(clamp(deepTotal/initialGasMbarEq)):0;
  const requested=Math.max(0,(198-oldPressure)*.007*volatiles*weather)*gasActivity;
  const degasFraction=deepTotal&&gasActivity>0?Math.min(deepTotal,requested)/deepTotal:0;
  const beforeO2=partial(state.air,'o2'),beforeCO2=partial(state.air,'co2');
  // One release from the finite stock. No direct oxygen generation.
  for(const k of KEYS){
    const q=Math.min(state.deep[k],state.deep[k]*degasFraction);
    flows.degassed[k]=q;state.deep[k]-=q;state.air[k]+=q;
  }
  const afterDegasO2=partial(state.air,'o2'),afterDegasCO2=partial(state.air,'co2');
  const oxygenUptake=Math.min(state.air.o2*oxygenOxidationFraction,Math.max(0,capacity-state.bound.o2),state.air.o2);
  flows.bound.o2=oxygenUptake;state.air.o2-=oxygenUptake;state.bound.o2+=oxygenUptake;
  const afterBoundO2=partial(state.air,'o2'),afterBoundCO2=partial(state.air,'co2');
  // V5 keeps its original arithmetic. The optional newer operator returns only the
  // resolved outgoing mass (not partial pressure, not products of photochemistry).
  // It sees the air left after the unchanged source and O₂ mineral uptake.
  const proposal=escapeOperator?.(Object.freeze({...state.air}));
  if(escapeOperator&&(!proposal?.removed||Object.keys(proposal.removed).length!==KEYS.length||
    KEYS.some(k=>!finite(proposal.removed[k])||proposal.removed[k]>state.air[k])))
    throw Error('Некорректный перенос массы в космос');
  // A tiny VI loss at O(100 mbar) can round to the same ulp on every step,
  // biasing integrated escape. Carry that rounding error in both affected sums.
  // This is numerical state, not a physical reservoir, power or extra flux.
  const carry=compensateEscape?{air:{},escaped:{}}:null;
  if(carry&&(!escapeOperator||escapeCarry&&['air','escaped'].some(r=>KEYS.some(k=>!Number.isFinite(escapeCarry[r]?.[k])))))
    throw Error('Некорректная поправка округления утечки');
  const transfer=(r,k,delta,empty=false)=>{
    const a=state[r][k],res=escapeCarry?.[r]?.[k]??0;
    if(empty){state[r][k]=0;carry[r][k]=0;return;}
    if(delta===0){carry[r][k]=res;return;}
    const y=delta-res,next=Math.max(0,a+y);
    state[r][k]=next;carry[r][k]=next===0?0:(next-a)-y;
  };
  for(const k of KEYS){
    const q=escapeOperator?proposal.removed[k]:state.air[k]*escapeFraction;
    flows.escaped[k]=q;
    if(carry){
      transfer('air',k,-q,q===state.air[k]);transfer('escaped',k,q);
    }else{state.air[k]-=q;state.escaped[k]+=q;}
  }
  validate(state);
  const diagnostics=diagnose(state,capacity);
  return {state,diagnostics,flows,...(escapeOperator?{escapeDiagnosis:proposal.diagnostics}:{}),...(carry?{escapeCarry:carry}:{}),gasActivity,degassedMbarEq:sum(flows.degassed),escapedMbarEq:sum(flows.escaped),boundMbarEq:sum(flows.bound),
    oxygenPartialChanges:{mixing:afterDegasO2-beforeO2,binding:afterBoundO2-afterDegasO2,escape:proposal?.diagnostics?.oxygenPartialDeltaMbar??(diagnostics.oxygenMbar-afterBoundO2)},
    carbonDioxidePartialChanges:{mixing:afterDegasCO2-beforeCO2,binding:afterBoundCO2-afterDegasCO2,escape:diagnostics.species.co2.partialMbar-afterBoundCO2}};
}
/** Fractional archive interpolation of MASS, never the derived mole fraction or p_i.
 * At a given snapshot all displayed pressure, proportions and stocks describe one instant.
 */
export function observeAtmosphere(opening,closing,f,options){
  validate(opening);validate(closing);
  if(!unit(f))throw Error('Некорректная доля суток атмосферы');
  const state=Object.fromEntries(RESERVOIRS.map(r=>[r,map(k=>{
    const a=opening[r][k],b=closing[r][k];
    return f===0?a:f===1?b:a+(b-a)*f;
  })]));
  return {state,diagnostics:diagnoseAtmosphere(state,options)};
}
