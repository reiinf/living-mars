// Closed instantaneous binary NaCl–H2O control. Not a forecast, salt inventory measurement or replacement solver.
// Hold vapor, condensed H2O, total salt and H fixed; solve for common T of coexisting ice/brine.
// Form energy monotonic in temperature. This implementation does not call either hydrology stepper.
const L=.334, LS=2.834, dMax=21.2;
export const fractionAt=d=>{
 if(!(d>=0&&d<=dMax))throw RangeError('Outside ice-branch calibration');
 return (.000557*d**3-.0442*d**2+1.780*d)/100;
};
function solve(lo,hi,increases,f){for(let i=0;i<80;i++){let t=(lo+hi)/2;if((f(t)<0)===increases)lo=t;else hi=t;}return (lo+hi)/2;}
export function repartition({ice,liquid,vapor,T,salt,C,pressure}){
 if(![ice,liquid,vapor,salt].every(x=>Number.isFinite(x)&&x>=0)||!Number.isFinite(T)||!(T> -273.15)||!(C>0&&Number.isFinite(C))||!(pressure>6.11657))throw RangeError('High-bulk-pressure finite-state control only');
 const W=ice+liquid,h=C*T+L*liquid,H=h+LS*vapor;
 let q=0,t=h/C;
 if(W>0){
  if(salt===0){q=Math.max(0,Math.min(W,h/L));t=(h-L*q)/C;}
  else {
   const qAt=d=>Math.min(W,salt*(1/fractionAt(d)-1));
   const qe=qAt(dMax),he=-C*dMax;
   if(h<=he){q=0;t=h/C;}
   else if(h<=he+L*qe){q=(h-he)/L;t=-dMax;}
   else if(h>=L*W){q=W;t=(h-L*q)/C;}
   else {const d=solve(0,dMax,false,k=>-C*k+L*qAt(k)-h);t=-d;q=qAt(d);}
  }
 }
 const dissolved=Math.min(salt,q*fractionAt(dMax)/(1-fractionAt(dMax)));
 return {T:t,ice:W-q,liquid:q,vapor,H_MJm2:C*t+L*q+LS*vapor,
   waterResidual:W-q+q+vapor-(ice+liquid+vapor),energyResidual:C*t+L*q+LS*vapor-H,
   dissolvedSalt:dissolved,solidSalt:salt-dissolved,latentReleaseMJm2:(liquid-q)*L};
}
