// Q12 natural suspended dust: conservative plane-parallel two-stream sensitivity.
// All tau are dimensionless extinctions (SW) or absorptions (LW), not Pa or kg.
const f=(v,k)=>{if(!Number.isFinite(v)||v<0)throw RangeError(k);return v;};
const unit=(v,k)=>{if(f(v,k)>1)throw RangeError(k);return v;};
export const REFERENCE=Object.freeze({omega:.93,g:.65,visToIR93:2.6,mu:.5,lwDiffusivity:1.66,
  rhoKgM3:2500,radiusM:1.5e-6,Qext:2});
/** Symmetric homogeneous two-flux slab. Both streams use one effective
 * slant factor mu (not an exact direct+diffuse or delta-Eddington solution).
 * Forward scatter does not leave its stream. Reverse leakage per extinction:
 * omega*(1-g)/2. A slab's absorption never exceeds its incident flux.
 * Source-free slab matrix solution with flux incident on either face.
 */
export function slabSW({tauVis,mu=REFERENCE.mu,omega=REFERENCE.omega,g=REFERENCE.g}){
 f(tauVis,'visible extinction tau');if(!(mu>0&&mu<=1))throw RangeError('effective mu');
 unit(omega,'single scattering albedo');if(!Number.isFinite(g)||g< -1||g>1)throw RangeError('asymmetry');
 const x=(1-omega)*tauVis/mu,y=omega*(1-g)*tauVis/(2*mu),k=Math.sqrt(x*(x+2*y));
 let r,t;
 if(k===0){r=y/(1+y);t=1/(1+y);}
 else{
  // Scaling by exp(-k) keeps even optically thick controls finite.
  const sh=-.5*Math.expm1(-2*k),ch=.5*(1+Math.exp(-2*k)),den=k*ch+(x+y)*sh;
  r=y*sh/den;t=k*Math.exp(-k)/den;
 }
 const a=Math.max(0,1-r-t);
 if(![r,t,a].every(Number.isFinite)||Math.abs(r+t+a-1)>1e-12)throw RangeError('nonfinite transfer');
 return {r,t,a};
}
// Multi-reflection at Lambertian gray surface (no separate empirical swAir).
export function shortwave({S,albedo,...params}){
 f(S,'incident SW W/m²');unit(albedo,'surface albedo');
 if(S===0)return {surfaceAbsorbed:0,airAbsorbed:0,reflected:0};
 const {r,t,a}=slabSW(params),den=1-r*albedo;
 if(!(den>0))throw RangeError('singular perfect reflector');
 const D=t*S/den,U=albedo*D;
 return {surfaceAbsorbed:(1-albedo)*D,airAbsorbed:a*(S+U),reflected:r*S+t*U};
}
// Distinguish τ_9.3-µm absorption inferred from observed visible extinction,
// and its uncertain use as broadband gray LW. No direct measurement of grayFactor.
export function dustIR({tauVis,visToIR93=REFERENCE.visToIR93,grayFactor=1,diffusivity=REFERENCE.lwDiffusivity}){
 f(tauVis,'visible tau');f(grayFactor,'gray sensitivity');if(!(visToIR93>0&&Number.isFinite(visToIR93)))throw RangeError('vis/IR ratio');
 if(!(diffusivity>0&&Number.isFinite(diffusivity)))throw RangeError('diffusivity');
 const tau93=tauVis/visToIR93,tauGray=grayFactor*tau93;
 return {tau93,tauGray,transmission:Math.exp(-diffusivity*tauGray)};
}
// Only an approximate mixture at the same T: gas+particle transmissions multiply.
export function dustLW({co2Emissivity,...p}){
 unit(co2Emissivity,'gas emissivity');return 1-(1-co2Emissivity)*dustIR(p).transmission;
}
// Pressure-coordinate dust fractions are assumed, not retrieved from column tau.
// Sum-one ensures no creation of optical mass by adding vertical levels.
export function splitOpticalDepth(tau,weights){
 f(tau,'column tau');if(!Array.isArray(weights)||weights.length===0||weights.some(w=>!Number.isFinite(w)||w<0)||Math.abs(weights.reduce((a,b)=>a+b,0)-1)>1e-12)throw RangeError('normalized fractions');
 return weights.map(w=>w*tau);
}
// Spherical-equivalent size proxy. Optical depth DOES NOT measure mass directly:
// μ_m=τ/κ, κ=3 Qext/(4ρ r_eff). Real shape/size distribution/Q vary.
// Return mass per m² only; caller cannot inject it or multiply by pressure.
export function dustMassM2({tauVis,radiusM=REFERENCE.radiusM,rhoKgM3=REFERENCE.rhoKgM3,Qext=REFERENCE.Qext}){
 f(tauVis,'visible tau');for(const v of [radiusM,rhoKgM3,Qext])if(!(Number.isFinite(v)&&v>0))throw RangeError('positive mass-optics parameters');
 const massExtinctionM2Kg=3*Qext/(4*rhoKgM3*radiusM);
 return {massKgM2:tauVis/massExtinctionM2Kg,massExtinctionM2Kg};
}

