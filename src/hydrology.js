import {NACL_BINARY_ID,MAX_WT,MAX_DEP,binaryMeltPoint,binaryEquilibrate,wtAtDepression} from './nacl-liquidus.js';
// climate-v4: three independent 1 m² hydrological columns, not a SWIM inventory.
// Local H₂O never enters the planet-wide atmospheric ledger. No lateral flow or escape.
const T0=273.15, TRIPLE_K=273.16, TRIPLE_MBAR=6.11657;
const LF=.334, LV=2.500, LS=LF+LV; // constant approximate latent heats MJ/kg near freezing
const RV=.0004615, MOLAR_WATER=.01801528; // MJ/(kg K), kg/mol
const EUT_C=-21.1, EUT_WT=.233, A=-EUT_C/EUT_WT, SEC_DAY=86400;
const clamp=(v,lo,hi)=>Math.max(lo,Math.min(hi,v));
const nn=v=>Number.isFinite(v)&&v>=0;
const validT=t=>Number.isFinite(t)&&t> -T0;
const EPS=1e-12; // presentation only; never used to delete a stock

// Scenario coefficients. Dry gas is a finite mixing parcel in pressure contact with the
// atmosphere (volume can change); never multiply these site columns by the area of Mars.
const profile=(ice,salt,retention,depth,area,capacity,conductance,dryMoles,exchange)=>Object.freeze({
  iceKgM2:ice,saltKgM2:salt,poreRetentionKgM2:retention,filmDepthKgM2:depth,
  maxWetFraction:area,heatCapacityMJ:capacity,conductanceWPerK:conductance,
  dryGasMolM2:dryMoles,vaporExchangeFraction:exchange
});
export const HYDROLOGY_SITES=Object.freeze({
  valles:profile(8,.12,1.0,12,.73,.60,1.5,35,.30),
  hellas:profile(24,.24,2.2,18,1,.95,1.25,45,.22),
  olympus:profile(2,.025,.5,8,.14,.40,1.75,22,.36)
});
function spec(id,overrides){
  if(!Object.hasOwn(HYDROLOGY_SITES,id))throw Error('Неизвестная водная колонка');
  const base=HYDROLOGY_SITES[id];
  if(overrides==null)return base;
  if(typeof overrides!=='object'||Array.isArray(overrides)||Object.keys(overrides).some(k=>!Object.hasOwn(base,k)))throw Error('Неизвестный параметр водной колонки');
  const p={...base,...overrides};
  if(!Object.values(p).every(nn)||p.maxWetFraction>1||p.vaporExchangeFraction>1||!(p.heatCapacityMJ>0&&p.filmDepthKgM2>0&&p.dryGasMolM2>0))throw Error('Некорректный параметр водной колонки');
  return p;
}
export function initialHydrology(siteId,overrides,initialLocalTempC=-63){
  const p=spec(siteId,overrides);
  if(!validT(initialLocalTempC))throw Error('Некорректная температура водной колонки');
  return {ice:p.iceKgM2,liquid:0,vapor:0,groundTempC:initialLocalTempC};
}
const sat=(t,latent)=>TRIPLE_MBAR*Math.exp((latent/RV)*(1/TRIPLE_K-1/Math.max(1e-6,t+T0)));
// Effective binary NaCl analogue, not a salt identification. The approximate liquidus
// is 0°C at 0 salt, −21.1°C at 23.3 wt%; no credit for salt above effective solubility.
const wt=(liq,s)=>s>0?Math.min(EUT_WT,s/(s+liq)):0;
const freezing=(liq,s)=>-A*wt(liq,s);
const melt=(liq,s,binary)=>binary?binaryMeltPoint(liq,s):freezing(liq,s);
const activity=(liq,s,binary)=>Math.exp(-LF/RV*(1/(T0+melt(liq,s,binary))-1/T0));
function useBinary(id){if(id===undefined||id==='v6-linear')return false;if(id===NACL_BINARY_ID)return true;throw Error('Неизвестная диаграмма плавления');}
const partial=(v,P,dryMoles)=>P*v/(dryMoles*MOLAR_WATER+v);
// Cap NEW melting: local bulk pressure has to exceed the solution's equilibrium vapour
// pressure at the liquidus. An existing exposed liquid is allowed to boil, not turned
// instantly into ice on depressurisation. No inferred lithostatic or sealed-pore pressure.
function liquidPressureCeiling(P,S,binary){
  if(P>TRIPLE_MBAR)return Infinity;
  if(!S||!P)return 0;
  // Inverse of p_liq(T,c)*a_w(c), evaluated at T=Tf(c).
  const invT=(LV/TRIPLE_K+LF/T0-RV*Math.log(P/TRIPLE_MBAR))/LS;
  const depression=T0-1/invT;
  if(depression>=(binary?MAX_DEP:-EUT_C))return 0;
  if(depression<=0)return Infinity;
  const frac=binary?wtAtDepression(depression):depression/A;
  return S*(1-frac)/frac;
}
// Derived thermodynamic diagnostics at exactly the sampled stocks and ground temperature,
// not from the endpoint of a future step. Pure observation; no phase/heat transfer.
function instantaneousDiagnostics({ice,liquid,vapor,groundTempC:T},P,p,binary=false){
  const S=p.saltKgM2,total=ice+liquid+vapor,cap=liquidPressureCeiling(P,S,binary);
  const tf=melt(liquid,S,binary),aw=liquid>0?activity(liquid,S,binary):null;
  const pEq=sat(T,LV)*(aw??activity(0,S,binary));
  const bulkCanRetainLiquid=cap>0&&T>=tf-1e-8&&P>=pEq;
  const poreRetainedKgM2=Math.min(liquid,p.poreRetentionKgM2);
  // Geometry accounts for all existing liquid even if temporary conditions favour
  // freezing or boiling. An interpolated state may lie just below the curved liquidus.
  const exposedLiquidKgM2=Math.max(0,liquid-poreRetainedKgM2);
  const coverage=Math.min(p.maxWetFraction,exposedLiquidKgM2/p.filmDepthKgM2);
  const maxWt=binary?MAX_WT:EUT_WT,saltDissolved=Math.min(S,liquid*maxWt/(1-maxWt));
  const reason=total<=EPS?'В этой колонке нет запаса H₂O.'
    :liquid>EPS&&!bulkCanRetainLiquid?'Жидкость присутствует, но её устойчивость при этих температуре и давлении не подтверждается; возможен фазовый переход.'
    :cap<=0?'При таком давлении устойчивая жидкая фаза этого состава невозможна.'
    :T<tf-1e-6?'Грунт холоднее порога плавления; лёд может переходить сразу в пар.'
    :liquid<=EPS?(vapor>=total-EPS?'Весь запас H₂O сейчас в паре.':'Для заметного таяния не хватает тепла.')
    :exposedLiquidKgM2<=EPS?'Жидкая фаза помещается в порах; открытой воды нет.'
    :'Часть раствора превысила вместимость пор и может оставаться на поверхности.';
  return {groundTempC:T,localPressureMbar:P,meltPointC:tf,waterActivity:aw,
    availableLiquidFraction:total?liquid/total:0,poreRetainedKgM2,exposedLiquidKgM2,coverage,bulkCanRetainLiquid,
    vaporPartialMbar:partial(vapor,P,p.dryGasMolM2),saltTotal:S,saltDissolved,
    reason};
}
/** Observe local H₂O stocks and phase conditions without advancing or re-equilibrating state. */
export function diagnoseHydrology(state,{siteId,localTempC,pressureMbar,liquidus},overrides){
  const p=spec(siteId,overrides);
  if(!state||![state.ice,state.liquid,state.vapor,pressureMbar].every(nn)||!validT(state.groundTempC)||!validT(localTempC))throw Error('Некорректное состояние водной колонки');
  return instantaneousDiagnostics(state,pressureMbar,p,useBinary(liquidus));
}
/** Earth-day enthalpy step, no clock or hidden history. H = C*T + Lf*liquid + Ls*vapor,
 * in MJ per m² relative to ice at 0°C. H changes only by reported boundaryHeatMJ.
 * The regional air/contact temperature and total pressure force the model, not vice versa.
 * No conversion of arbitrary geological °C-equivalents to joules.
 */
export function stepHydrology(old,{siteId,localTempC,pressureMbar,liquidus},overrides){
  return stepHydrologyAtSeconds(old,{siteId,localTempC,pressureMbar,liquidus},SEC_DAY,overrides);
}
/** Empirical vapor response fraction per elapsed physical time, not measured kinetics.
 * The old fraction is per Earth day, not per Martian sol. A frozen target and
 * unchanged daily parameters give exactly the same relaxation over 24h.
 * The actual phase/enthalpy target is nonlinear, so this is not a semigroup
 * guarantee for the whole column. No new response at dt=0. */
export function vaporExchangeFractionForSeconds(fday,seconds){
  if(!(nn(fday)&&fday<=1&&nn(seconds)&&seconds<=SEC_DAY))throw Error('Некорректная длительность или доля обмена');
  if(seconds===0||fday===0)return 0;
  if(fday===1||seconds===SEC_DAY)return fday;
  return -Math.expm1(Math.log1p(-fday)*seconds/SEC_DAY);
}
/** Timed local candidate with explicit prescribed boundary T/P throughout dt;
 * no implied hourly insolation, atmosphere or water source. Not canonical.
 * Fast pressure-infeasibility exchange remains an algebraic phase adjustment
 * with bounded latent heat and stock, not a resolved boiling/sublimation rate.
 */
export function stepHydrologyTimed(old,conditions,seconds,overrides){
  if(!(Number.isFinite(seconds)&&seconds>0&&seconds<=SEC_DAY))throw Error('Допустимый шаг – до 86400 секунд');
  return stepHydrologyAtSeconds(old,conditions,seconds,overrides);
}
function stepHydrologyAtSeconds(old,{siteId,localTempC,pressureMbar,liquidus},seconds,overrides){
  const binary=useBinary(liquidus),p=spec(siteId,overrides),S=p.saltKgM2,C=p.heatCapacityMJ,P=pressureMbar;
  if(!old||![old.ice,old.liquid,old.vapor,P].every(nn)||!validT(old.groundTempC)||!validT(localTempC))throw Error('Некорректное состояние водной колонки');
  let {ice,liquid,vapor}=old;
  const total=ice+liquid+vapor,flows={melt:0,freeze:0,sublimation:0,evaporation:0,deposition:0,condensation:0};
  const coupling=-Math.expm1(-p.conductanceWPerK*seconds*1e-6/C);
  const boundaryHeatMJ=C*(localTempC-old.groundTempC)*coupling;
  let T=old.groundTempC+boundaryHeatMJ/C;
  const cap=liquidPressureCeiling(P,S,binary);
  // Fixed-enthalpy ice/brine partition. For partial melt above the eutectic,
  // h−Lf*q = −C*A*S/(S+q), solved analytically. A trace of salt cannot melt all the ice.
  function equilibrateFusion(){
    const upper=Math.max(liquid,Math.min(ice+liquid,cap)),h=C*T+LF*liquid;
    if(!upper)return;
    let desired;
    if(binary)desired=binaryEquilibrate(upper,h,C,LF,S);
    else if(h<=C*freezing(0,S))desired=0;
    else if(h-LF*upper>=C*freezing(upper,S))desired=upper;
    else if(!S)desired=h/LF;
    else{
      const eutecticWater=S*(1-EUT_WT)/EUT_WT,plateau=(h-C*EUT_C)/LF;
      if(plateau<=eutecticWater)desired=plateau;
      else{
        const b=LF*S-h,c=-S*(h+C*A),disc=Math.sqrt(Math.max(0,b*b-4*LF*c));
        desired=b>=0?-2*c/(b+disc):(disc-b)/(2*LF);
      }
    }
    const delta=clamp(desired,0,upper)-liquid;
    if(delta>0){const m=Math.min(ice,delta);ice-=m;liquid+=m;T-=LF*m/C;flows.melt+=m;}
    else if(delta<0){const m=Math.min(liquid,-delta);liquid-=m;ice+=m;T+=LF*m/C;flows.freeze+=m;}
  }
  equilibrateFusion();
  // Finite vapour reservoir. The WATER PARTIAL pressure tends towards saturation over
  // the actual condensed phase. Each transfer accounts for evaporative cooling or
  // condensation heating; the same heat cannot pay two latent costs.
  function exchange(isLiquid){
    const L=isLiquid?LV:LS,condensed=isLiquid?liquid:ice;
    const eq=(temp,liq)=>isLiquid?sat(temp,LV)*activity(liq,S,binary):sat(temp,LS);
    const pEq=eq(T,liquid),diff=partial(vapor,P,p.dryGasMolM2)-pEq;
    if(Math.abs(diff)<1e-13)return false;
    const dir=diff<0?1:-1; // + creates vapour; − creates condensed water
    let hi=dir>0?Math.min(condensed,(T+T0-1e-6)*C/L):vapor;
    if(!(hi>0))return false;
    const stockLimited=hi,t0=T;
    function residual(m){
      const d=dir*m;
      return dir*(partial(vapor+d,P,p.dryGasMolM2)-eq(t0-L*d/C,isLiquid?Math.max(0,liquid-d):liquid));
    }
    let rHi=residual(hi);
    const exhausted=rHi<=0;
    if(!exhausted){
      let lo=0,rLo=dir*diff;
      for(let k=0;k<29;k++){const mid=(lo+hi)*.5,r=residual(mid);if(r<0){lo=mid;rLo=r;}else{hi=mid;rHi=r;}}
      hi=clamp(rHi>rLo?lo-rLo*(hi-lo)/(rHi-rLo):(lo+hi)*.5,lo,hi);
    }
    const frac=dir>0&&P<pEq?1:vaporExchangeFractionForSeconds(p.vaporExchangeFraction,seconds);
    const m=Math.min(stockLimited,hi*frac),d=dir*m;
    if(!m)return false;
    if(isLiquid){liquid-=d;if(dir>0)flows.evaporation+=m;else flows.condensation+=m;}
    else{ice-=d;if(dir>0)flows.sublimation+=m;else flows.deposition+=m;}
    vapor+=d;T-=L*d/C;
    return dir>0&&exhausted&&m===condensed;
  }
  if(total>0&&p.vaporExchangeFraction>0){
    // At exactly the melting point a dry, all-ice column must still sublimate.
    // Select a *new* condensed phase by T only if there is no condensed mass.
    const liqPhase=liquid>0||(ice===0&&T>=melt(liquid,S,binary)&&cap>0);
    const depleted=exchange(liqPhase);
    if(depleted&&(liqPhase?ice:liquid)>0)exchange(!liqPhase);
  }
  // Evaporative cooling can freeze brine, deposition can liberate heat for melting.
  equilibrateFusion();
  const state={ice,liquid,vapor,groundTempC:T};
  const diagnostics={...instantaneousDiagnostics(state,P,p,binary),
    sensibleHeatMJ:C*(T-old.groundTempC),boundaryHeatMJ,latentHeatMJ:LF*(liquid-old.liquid)+LS*(vapor-old.vapor)};
  return {state,flows,diagnostics,coverage:diagnostics.coverage};
}
