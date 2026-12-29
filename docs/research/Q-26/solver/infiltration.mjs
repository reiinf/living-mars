// Finite Green-Ampt sharp-front stand, not calibrated Martian regolith.
// SI: metres, seconds, kg (H2O and NaCl separately), mol passive tracer, Pa, m², Pa·s.
// Single warm liquid. Unsaturated initial liquid is a fixed background, excluded from the
// moving increment Δθ; no redistribution, mixing with that background, precipitation or freezing.
// Open displaced-gas vent REQUIRED for the time-integrated branch. A distinct sealed pressure
// balance is an upper-limit diagnostic, not a time solution.
const nn=x=>Number.isFinite(x)&&x>=0, pos=x=>Number.isFinite(x)&&x>0;
const defaults={directionDownCos:1,externalDiffPa:0,headMode:'falling',imposedHeadM:0,connected:true,gasVent:'open',
 allowUnsupportedTension:false};
export function parameters(q){
 const p={...defaults,...q};
 for(const n of ['areaM2','depthM','deltaTheta','viscosityPaS','densityKgM3','ambientPa'])if(!pos(p[n]))throw new RangeError(n);
 for(const n of ['permeabilityM2','gravityMS2','capillaryPa','vaporPa','imposedHeadM'])if(!nn(p[n]))throw new RangeError(n);
 if(p.deltaTheta>1||!Number.isFinite(p.directionDownCos)||Math.abs(p.directionDownCos)>1||!Number.isFinite(p.externalDiffPa))throw new RangeError('porosity/orientation/pressure');
 if(!['falling','fixed'].includes(p.headMode)||!['open','sealed'].includes(p.gasVent)||typeof p.connected!=='boolean')throw new RangeError('boundary');
 if(p.headMode==='falling'&&!pos(p.pondAreaM2))throw new RangeError('pondAreaM2');
 return p;
}
export function normalize(q,p){
 const s={frontM:0,receiverWaterKg:0,receiverSaltKg:0,donorSaltKg:0,donorTracerMol:0,receiverTracerMol:0,...q};
 for(const n of ['frontM','receiverWaterKg','receiverSaltKg','donorWaterKg','donorSaltKg','donorTracerMol','receiverTracerMol'])if(!nn(s[n]))throw new RangeError(n);
 if((s.donorWaterKg===0&&(s.donorSaltKg>0||s.donorTracerMol>0))||(s.receiverWaterKg===0&&(s.receiverSaltKg>0||s.receiverTracerMol>0)))throw new RangeError('no solute or tracer without carrier liquid');
 // Explicit conservative warm NaCl stand limit; not a temperature-dependent solubility curve.
 if(s.donorSaltKg>.30*s.donorWaterKg||s.receiverSaltKg>.30*s.receiverWaterKg)throw new RangeError('solute outside declared single-phase mass-ratio domain');
 if(s.frontM>p.depthM+1e-12)throw new RangeError('front outside layer');
 const filled=p.areaM2*p.deltaTheta*s.frontM*p.densityKgM3, mr=s.receiverWaterKg+s.receiverSaltKg;
 if(Math.abs(filled-mr)>2e-11*Math.max(1,filled,mr))throw new RangeError('receiver incremental volume disagrees with front');
 return s;
}
export function coefficients(s,p){
 const Vd=(s.donorWaterKg+s.donorSaltKg)/p.densityKgM3;
 const b=p.headMode==='falling'?p.areaM2*p.deltaTheta/p.pondAreaM2:0,
       h=p.headMode==='falling'?Vd/p.pondAreaM2:p.imposedHeadM;
 const rg=p.densityKgM3*p.gravityMS2;
 // Pressure head contribution decreases with donor volume, separately from Pc in Pa.
 const alpha=p.capillaryPa+p.externalDiffPa+rg*(h+b*s.frontM),
       beta=rg*(p.directionDownCos-b);
 return {Vd,headM:h,alpha,beta,cap:Math.min(p.depthM,s.frontM+Vd/(p.areaM2*p.deltaTheta)),mobility:p.permeabilityM2/(p.viscosityPaS*p.deltaTheta)};
}
const L=u=>{
 if(Math.abs(u)<.001){let s=0;for(let i=8;i>=0;i--)s=s*(-u)+1/(i+1);return s;}
 return Math.log1p(u)/u;
};
const M=u=>{
 if(Math.abs(u)<.001){let s=0;for(let i=8;i>=0;i--)s=s*(-u)+1/(i+2);return s;}
 return (1-L(u))/u;
};
// Exact ∫ z/(α+β z) dz on a monotone admissible branch, evaluated with a
// shifted dimensionless log1p primitive to avoid cancellation near β=0.
export function elapsed(z0,z1,alpha,beta,mobility){
 if(![z0,z1,alpha,beta,mobility].every(Number.isFinite)||z0<0||z1<z0||mobility<0)throw new RangeError('elapsed domain');
 if(z1===z0)return 0;
 if(mobility===0)return Infinity;
 if(alpha===0&&z0===0&&beta>0)return z1/(beta*mobility);
 const N=alpha+beta*z0;
 if(!(N>0))return Infinity;
 const d=z1-z0,u=beta*d/N;
 if(!(u>-1))return Infinity;
 return (d/N)*(z0*L(u)+d*M(u))/mobility;
}
function phaseGate(p){
 const sourceSurfacePa=p.ambientPa+p.externalDiffPa,frontLiquidPa=p.ambientPa-p.capillaryPa;
 const tension=frontLiquidPa<p.vaporPa;
 if(sourceSurfacePa<p.vaporPa)return {supported:false,reason:'bulk-liquid-phase-unsupported',tension,sourceSurfacePa,frontLiquidPa};
 if(tension&&!p.allowUnsupportedTension)return {supported:false,reason:'capillary-tension/cavitation-unresolved',tension,sourceSurfacePa,frontLiquidPa};
 return {supported:true,reason:null,tension,sourceSurfacePa,frontLiquidPa};
}
function limitOpen(s,c){
 let limit=c.cap,asymptotic=false;const N0=c.alpha+c.beta*s.frontM;
 if(!(N0>0)&&!(s.frontM===0&&c.alpha===0&&c.beta>0))return {limit:s.frontM,asymptotic:false,reason:'nonpositive-driving-pressure'};
 if(c.beta<0){
   const stall=-c.alpha/c.beta;
   if(stall<=limit){limit=Math.max(s.frontM,stall);asymptotic=true;}
 }
 return {limit,asymptotic,reason:asymptotic?'pressure-balance':'finite-capacity-or-donor'};
}
function frozenOutput(s,p,c,gate,reason,limit=s.frontM){
 return {...s,transferredWaterKg:0,transferredSaltKg:0,transferredTracerMol:0,transferredSolutionM3:0,
  usedSeconds:0,frontLimitM:limit,reason,headBeforeM:c.headM,headAfterM:c.headM,gate,
  pressureNumeratorBeforePa:c.alpha+c.beta*s.frontM,pressureNumeratorAfterPa:c.alpha+c.beta*s.frontM};
}
export function advance(q,params,seconds){
 if(!nn(seconds))throw new RangeError('finite nonnegative duration');
 const p=parameters(params),s=normalize(q,p),c=coefficients(s,p),gate=phaseGate(p);
 if(p.gasVent!=='open')throw new RangeError('time path requires open displaced gas; use sealedCapacity for a distinct static pressure diagnostic');
 if(!gate.supported)return frozenOutput(s,p,c,gate,gate.reason);
 if(!p.connected)return frozenOutput(s,p,c,gate,'disconnected-receiver');
 if(c.Vd===0)return frozenOutput(s,p,c,gate,'donor-empty');
 if(s.frontM>=p.depthM)return frozenOutput(s,p,c,gate,'receiver-full');
 if(c.mobility===0)return frozenOutput(s,p,c,gate,'impermeable');
 const lim=limitOpen(s,c);
 if(lim.limit<=s.frontM||seconds===0)return frozenOutput(s,p,c,gate,seconds===0?'zero-time':lim.reason,lim.limit);
 const to=t=>elapsed(s.frontM,t,c.alpha,c.beta,c.mobility);
 const tmax=lim.asymptotic?Infinity:to(lim.limit);
 let z=lim.limit;
 if(tmax>seconds){
   let lo=s.frontM,hi=lim.limit;for(let i=0;i<100;i++){const m=lo+(hi-lo)/2;if(m===lo||m===hi)break;
    if(to(m)>seconds)hi=m;else lo=m;}
   // Choose last lower admissible endpoint: never cross finite-time pressure stall.
   z=lo;
 }
 const vd=Math.min(c.Vd,Math.max(0,p.areaM2*p.deltaTheta*(z-s.frontM)));
 const r=c.Vd>0?Math.max(0,Math.min(1,vd/c.Vd)):0,w=s.donorWaterKg*r,salt=s.donorSaltKg*r,tr=s.donorTracerMol*r;
 const state={frontM:s.frontM+vd/(p.areaM2*p.deltaTheta),donorWaterKg:s.donorWaterKg-w,donorSaltKg:s.donorSaltKg-salt,
  donorTracerMol:s.donorTracerMol-tr,receiverWaterKg:s.receiverWaterKg+w,receiverSaltKg:s.receiverSaltKg+salt,receiverTracerMol:s.receiverTracerMol+tr};
 // Each element's mass closed separately by transfer, no donor solute transported without carrier.
 normalize(state,p);
 const reason=z===lim.limit?'finite-capacity-or-donor':'elapsed';
 return {...state,transferredWaterKg:w,transferredSaltKg:salt,transferredTracerMol:tr,transferredSolutionM3:vd,
  usedSeconds:Math.min(seconds,tmax),frontLimitM:lim.limit,reason,
  headBeforeM:c.headM,headAfterM:p.headMode==='falling'?(state.donorWaterKg+state.donorSaltKg)/p.densityKgM3/p.pondAreaM2:c.headM,
  pressureNumeratorBeforePa:c.alpha+c.beta*s.frontM,pressureNumeratorAfterPa:c.alpha+c.beta*state.frontM,
  gate};
}
// Completely sealed, initially ambient, connected gas, isothermal Boyle-law only.
// No dissolution/leak, zero reaction, no cavitation. Compression opposes entry. Return
// maximum statically reachable monotone fill, NOT a proved transfer or filling duration.
export function sealedCapacity(q,params,gasVolumeM3){
 const p=parameters({...params,gasVent:'sealed'}),s=normalize(q,p),c=coefficients(s,p),gate=phaseGate(p);
 const minGas=p.areaM2*p.deltaTheta*(p.depthM-s.frontM);
 if(!pos(gasVolumeM3)||gasVolumeM3<minGas-1e-12)throw new RangeError('initial connected gas volume must include unfilled pore increment');
 if(!gate.supported||!p.connected||!p.permeabilityM2||c.cap<=s.frontM)return {maxFrontM:s.frontM,maxSolutionM3:0,gate,gasPressureAtLimitPa:p.ambientPa,reason:'no supported connected capacity'};
 const A=p.areaM2*p.deltaTheta,fun=z=>{
  const dv=A*(z-s.frontM);if(dv>=gasVolumeM3)return -Infinity;
  // Pressure numerator N(z): capillary plus liquid head plus gravity*depth. Gas back-pressure
  // is a pressure difference (Pa), so it is NOT multiplied by the penetrated length here.
  return c.alpha+c.beta*z-p.ambientPa*dv/(gasVolumeM3-dv);
 };
 const f0=fun(s.frontM),der0=c.beta-p.ambientPa*A/gasVolumeM3;
 if(f0<0||(f0===0&&!(s.frontM===0&&der0>0)))return {maxFrontM:s.frontM,maxSolutionM3:0,gate,gasPressureAtLimitPa:p.ambientPa,reason:'nonpositive sealed drive'};
 let z=c.cap,reason='finite-capacity-or-donor';if(fun(z)<=0){
    let lo=s.frontM,hi=z;for(let i=0;i<100;i++){const m=lo+(hi-lo)/2;if(m===hi||m===lo)break;if(fun(m)>0)lo=m;else hi=m;}z=lo;reason='compression balance';
 }
 const V=A*(z-s.frontM),gasPressureAtLimitPa=p.ambientPa*gasVolumeM3/(gasVolumeM3-V);
 return {maxFrontM:z,maxSolutionM3:V,gasPressureAtLimitPa,gate,reason,
  pressureResidualPa:fun(z),noDynamics:true};
}
