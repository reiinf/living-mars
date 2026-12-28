// Q11. Independent pressure-depletion / porous-gas transport control.
// Never specify a new gas, geological impulse, or extra heat source.
export const R=8.31446261815324,G=3.71,RADIUS=3389500,DAY=86400;
export const AREA=4*Math.PI*RADIUS**2, KG_PER_MBAR=100*AREA/G, CRATER_AREA=Math.PI*6000**2;
export const meanDeepMolarKg=1/(.92/.0440095+.06/.0280134+.018/.039948+.002/.0280101);
export const RS=R/meanDeepMolarKg;
const finite=(x,label)=>{if(!Number.isFinite(x)||x<0)throw RangeError(label);return x;};
const positive=(x,label)=>{if(!(Number.isFinite(x)&&x>0))throw RangeError(label);return x;};
export const trialDefaults=Object.freeze({tempK:300,viscosityPaS:1.5e-5,riseM:0,backFactor:1});
/** k*A/L is m³, not area or volume of reservoir. For a heterogeneous channel
 * this represents hydraulic conductance, not k inferred from the map.
 * For a uniform isothermal ideal gas with vertical hydrostatic rise H, let
 * z=2gH/RT. Integration of d(p²)/dzeta+(2g/RT)*p²=-2μRT*m_dot/(k*A)
 * gives C*[p_r² exp(-z)-p_a²]*z/(1-exp(-z))/(2μRT).
 * This is a linear porous-flow regime, not an erupting nozzle.
 */
export function createDegas(opts){
 const {pressurePa,conductanceM3,tempK,viscosityPaS,riseM,backFactor}=({...trialDefaults,...opts});
 positive(pressurePa,'p0, Pa');finite(conductanceM3,'k*A/L, m³');positive(tempK,'T, K');positive(viscosityPaS,'mu, Pa s');
 finite(riseM,'H, m');positive(backFactor,'local P/reference P');
 if(riseM>1e6||tempK<200||tempK>600||pressurePa>2e6||conductanceM3>10)throw RangeError('outside declared trial regime');
 const z=2*G*riseM/(RS*tempK),ratio=z===0?1:z/(-Math.expm1(-z)), hydroFactor=Math.exp(-z/2);
 const K=conductanceM3*ratio/(2*viscosityPaS*RS*tempK*KG_PER_MBAR);
 function terms({deepTotal,initialGasMbarEq,oldPressure,volatiles=1,seconds=DAY}){
  finite(deepTotal,'deep, mbar-eq');finite(initialGasMbarEq,'opening deep, mbar-eq');
  if(deepTotal>initialGasMbarEq+1e-10)throw RangeError('unaccounted stock');
  finite(oldPressure,'air, mbar');finite(seconds,'dt');finite(volatiles,'open multiplier');
  const pr=initialGasMbarEq===0?0:pressurePa*(deepTotal/initialGasMbarEq)*hydroFactor;
  const pa=oldPressure*100*backFactor,alpha=initialGasMbarEq>0?pressurePa/initialGasMbarEq*hydroFactor:0,beta=100*backFactor;
  // x as transferred mbar-eq: p_r=P_r-alpha*x; p_back=P_a+beta*x.
  const A=pr-pa,S=pr+pa,a=alpha+beta,b=beta-alpha;
  const eq=Math.min(deepTotal,Math.max(0,A/a)), coeff=K*volatiles;
  return {pr,pa,A,S,a,b,eq,coeff,seconds};
 }
 function step(ctx){
  const t=terms(ctx);
  if(t.eq===0||t.coeff===0||t.seconds===0)return 0;
  // Exact integration in the transfer-only substep, including back pressure from x.
  // Stable for small and large times; no numerical overshoot or crossing equilibrium.
  const h=t.coeff*(t.b*t.A+t.a*t.S)*t.seconds;
  const transfer=t.A*t.S*(-Math.expm1(-h))/(t.a*t.S+t.b*t.A*Math.exp(-h));
  return Math.max(0,Math.min(t.eq,transfer));
 }
 function openingRateKgS(ctx){let t=terms(ctx);return Math.max(0,t.A*t.S)*t.coeff*KG_PER_MBAR;}
 return {step,openingRateKgS,params:{pressurePa,conductanceM3,tempK,viscosityPaS,riseM,backFactor},hydroFactor,ratio};
}
// Inverting the initial instantaneous rate tests how open a channel must be.
// Given the required rate, no fitted geometry is inferred. A 12km projected
// mouth is only a scale comparison, not the known connected pore area.
export function geometryBounds({massKg,pressurePa,tempK=300,porosity=.1,depthM=1000,footprintM2=CRATER_AREA}){
 finite(massKg,'kg');positive(pressurePa,'Pa');positive(tempK,'K');positive(depthM,'m');positive(footprintM2,'m²');
 if(!(porosity>0&&porosity<=1))throw RangeError('porosity');
 const voidM3=massKg*RS*tempK/pressurePa,bulkM3=voidM3/porosity;
 return {voidM3,bulkM3,globallyEquivalentPorousThicknessM:bulkM3/AREA,
  porousThicknessUnderFootprintM:bulkM3/footprintM2,
  minimumFootprintAtChosenDepthM2:bulkM3/depthM};
}
// Independent energetic/transport warning. Approximate flow speed needed at a
// full projected mouth if it is in equilibrium with ambient air (not a nozzle).
export function ambientExit({rateKgS,pressurePa,tempK=300,apertureM2=CRATER_AREA,gamma=1.30}){
 positive(pressurePa,'Pa');positive(tempK,'K');positive(apertureM2,'m²');positive(gamma,'gamma');finite(rateKgS,'kg/s');
 const rho=pressurePa/(RS*tempK),v=rateKgS/(apertureM2*rho),sound=Math.sqrt(gamma*RS*tempK);
 return {densityKgM3:rho,exitSpeedMS:v,soundMS:sound,machRequired:v/sound};
}
export function legacyTransfer({oldPressure,deepTotal,initialGasMbarEq,weather,volatiles}){
 const activity=initialGasMbarEq>0?Math.sqrt(Math.min(1,deepTotal/initialGasMbarEq)):0;
 return Math.min(deepTotal,Math.max(0,(198-oldPressure)*.007*volatiles*weather)*activity);
}

