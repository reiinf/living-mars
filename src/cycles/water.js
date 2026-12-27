// Finite paired microfacets; reference state/vertical solver are injected, not rewritten.
// Each stock is kg/m² of *facet*. Each facet is 0.5 m² => each PAIR occupies 1 m².
// No cell represents a map square and no pair can draw mass from another region.
export const AREA = 0.5, SEC = 86400, YEAR = 687;
const LS=2.834, LF=.334, D=Math.PI/180, SIGMA=5.670374419e-8;
const valid=(x,lo,hi)=>Number.isFinite(x)&&x>=lo&&x<=hi;
const pairHeat=(c,profile)=>AREA*c.reduce((s,x)=>s+profile.heatCapacityMJ*x.groundTempC+LS*x.vapor+LF*x.liquid,0);
export const waterMass=c=>AREA*c.reduce((s,x)=>s+x.ice+x.vapor+x.liquid,0);
export function makePair(initial){
  if(![initial.ice,initial.vapor,initial.liquid].every(x=>Number.isFinite(x)&&x>=0)||
     !valid(initial.groundTempC,-273.14999,500))throw Error('Invalid initial state');
  return [{...initial},{...initial}];
}
export function validate(opts={}){
  const o={tiltDeg:0, northVisible:1,southVisible:1, exchangeHours:Infinity,
           albedo:.25,transmission:.75,emissivity:.97, ...opts};
  if(!valid(o.tiltDeg,0,85)||![o.northVisible,o.southVisible,o.albedo,o.transmission].every(x=>valid(x,0,1))
     ||!valid(o.emissivity,.01,1)||!(o.exchangeHours>0))throw Error('Invalid physical options');
  return o;
}
// Daily mean incidence on two opposed facets; sun below the local horizontal contributes zero.
// Circular orbit with an explicit initial phase, NOT a reconstruction of current ephemerides.
const HOUR_COS=Array.from({length:48},(_,k)=>Math.cos(2*Math.PI*(k+.5)/48));
export function absorbedAnomaly(lat,day,o){
  if(!valid(lat,-90,90)||!Number.isFinite(day))throw Error('Invalid solar geometry');
  if(o.tiltDeg===0&&o.northVisible===1&&o.southVisible===1)return [0,0];
  const el=25.2*D,phase0=Math.asin(Math.sin(12*D)/Math.sin(el));
  const dec=Math.asin(Math.sin(el)*Math.sin(2*Math.PI*day/YEAR+phase0));
  const sl=Math.sin(lat*D),cl=Math.cos(lat*D),sd=Math.sin(dec),cd=Math.cos(dec);
  const st=Math.sin(o.tiltDeg*D),ct=Math.cos(o.tiltDeg*D);
  let flat=0,n=0,s=0;
  for(const ch of HOUR_COS){
    const z=sl*sd+cl*cd*ch, north=cl*sd-sl*cd*ch;
    if(z<=0)continue;
    flat+=z;n+=Math.max(0,ct*z+st*north);s+=Math.max(0,ct*z-st*north);
  }
  const k=586*(1-o.albedo)*o.transmission/HOUR_COS.length;
  return [(n*o.northVisible-flat)*k,(s*o.southVisible-flat)*k];
}
// Steady differential boundary temperature, not the temperature of the ice. Increment
// G·dT + emissivity·sigma·[(Tref+dT)^4-Tref^4] equals only the shortwave anomaly
// over a horizontal reference. Feeding the absolute insolation into V6 a second time is wrong.
export function boundaryShift(tC,deltaW,g,emissivity){
  if(deltaW===0)return 0;
  const t=tC+273.15, outer=g*t+emissivity*SIGMA*t**4;
  if(!(t>0&&g>0&&emissivity>0)||deltaW<=-outer)throw Error('Outside boundary approximation');
  let k=Math.max(1,t+deltaW/(g+4*emissivity*SIGMA*t**3));
  for(let i=0;i<8;i++)k-=(g*(k-t)+emissivity*SIGMA*(k**4-t**4)-deltaW)/(g+4*emissivity*SIGMA*k**3);
  return k-t;
}
// Two-way equal exchange of dry-air parcels. Same dry moles in both facets of the same
// site, so mass density difference is proportional to the difference of mixing ratios.
// Solves d(vNorth-vSouth)/dt=-(vNorth-vSouth)/tau. Only the NET moisture mass moves.
// Positive = north -> south. Opposing air flows cancel for identical mixing ratios.
export function mixVapor(pair,hours,tau){
  if(!(Number.isFinite(hours)&&hours>=0&&tau>0))throw Error('Invalid mixing time');
  if(!Number.isFinite(tau)||!hours)return 0;
  const difference=pair[0].vapor-pair[1].vapor;
  const movedPerM2=.5*(-Math.expm1(-hours/tau))*difference;
  pair[0].vapor-=movedPerM2;pair[1].vapor+=movedPerM2;
  return AREA*movedPerM2;
}
const flowKeys=['melt','freeze','sublimation','deposition','evaporation','condensation'];
export const zeroBudget=()=>Object.fromEntries(['northToSouth','southToNorth','latentNorthToSouthMJ','referenceHeatMJ','exposureHeatMJ','boundaryHeatMJ','wetNorthDays','wetSouthDays',...flowKeys].map(k=>[k,0]));
export function advancePair(pair,{site,profile,stepHydrology},forcing,o,dt=1){
  if(!(dt>0&&dt<=1)||!valid(forcing.p,0,1e5)||!valid(forcing.t,-273.14,500))throw Error('Invalid forcing or timestep');
  const openingHeat=pairHeat(pair,profile),openingMass=waterMass(pair);
  const c=pair.map(x=>({...x})),b=zeroBudget(),coef=profile.conductanceWPerK,cap=profile.heatCapacityMJ,
    a=-Math.expm1(-coef*SEC*1e-6*dt/cap);
  // Hydrology's public step is one Earth day. For substeps, scale integrated conductance
  // & exchange relaxation, not the kg, heat capacity, salinity or saturation threshold.
  const overrides=dt===1?undefined:{conductanceWPerK:coef*dt,
    vaporExchangeFraction:-Math.expm1(dt*Math.log1p(-profile.vaporExchangeFraction))};
  const note=x=>{if(x>0)b.northToSouth+=x;else b.southToNorth-=x;b.latentNorthToSouthMJ+=x*LS;};
  note(mixVapor(c,dt*12,o.exchangeHours)); // half transport, V6 vertical, half transport
  const q=absorbedAnomaly(site.lat,forcing.day,o);
  for(let i=0;i<2;i++){
    const delta=boundaryShift(forcing.t,q[i],coef,o.emissivity),before=c[i];
    const {state,flows,diagnostics}=stepHydrology(before,{siteId:site.id,localTempC:forcing.t+delta,pressureMbar:forcing.p},overrides);
    c[i]=state;
    for(const k of flowKeys)b[k]+=AREA*flows[k];
    b.referenceHeatMJ+=AREA*cap*(forcing.t-before.groundTempC)*a;
    b.exposureHeatMJ+=AREA*cap*delta*a;
    b.boundaryHeatMJ+=AREA*diagnostics.boundaryHeatMJ;
    if(state.liquid>=1e-6)b[i?'wetSouthDays':'wetNorthDays']+=dt;
  }
  note(mixVapor(c,dt*12,o.exchangeHours));
  return {state:c,budget:b,massResidual:waterMass(c)-openingMass,
    energyResidual:pairHeat(c,profile)-openingHeat-b.boundaryHeatMJ,
    splitResidual:b.boundaryHeatMJ-b.referenceHeatMJ-b.exposureHeatMJ};
}
