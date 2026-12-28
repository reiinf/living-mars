// Q-08. Bodnar (1993), Eq. 1/table 1, DOI 10.1016/0016-7037(93)90378-A.
// Pure H2O–NaCl ice branch only: 0 ≤ d=-T/°C ≤ 21.2. No extrapolation to
// mixed salts, brine evaporation precipitates, hydrohalite kinetics or Mars mineralogy.
export const NACL_BINARY_ID='bodnar-1993',MAX_DEP=21.2;
const fraction=d=>d*(1.78+d*(-.0442+.000557*d))/100;
export const MAX_WT=fraction(MAX_DEP); // 23.1779 wt% as given by the fit, not a universal solubility.
export function wtAtDepression(d){
 if(!Number.isFinite(d)||d<0||d>MAX_DEP)throw RangeError('Вне ледовой ветви NaCl–H₂O');
 return fraction(d);
}
export function binaryMeltPoint(liquid,salt){
 if(!salt)return 0;
 const w=salt/(salt+liquid);if(w>=MAX_WT)return -MAX_DEP;
 // Positive derivative throughout [0,21.2]; guarded Newton, fitted curve only.
 let d=MAX_DEP*w/MAX_WT;
 for(let k=0;k<8;k++){const next=Math.max(0,Math.min(MAX_DEP,d-(fraction(d)-w)*100/(1.78+d*(-.0884+.001671*d))));
  if(Math.abs(next-d)<1e-13)return -next;d=next;}
 return -d;
}
// Equilibrium with fixed sensible+fusion heat, finite accessible water and salt.
// Bisection compares temperature to the inverse liquidus without extrapolating.
export function binaryEquilibrate(upper,h,C,Lf,S){
 const canMelt=q=>{const t=(h-Lf*q)/C;
  return t>=0||t>=-MAX_DEP&&S>0&&S/(S+q)>=fraction(-t);};
 if(!canMelt(0))return 0;if(canMelt(upper))return upper;
 let a=0,b=upper;for(let i=0;i<55;i++){const m=(a+b)*.5;if(canMelt(m))a=m;else b=m;}
 return (a+b)*.5;
}
