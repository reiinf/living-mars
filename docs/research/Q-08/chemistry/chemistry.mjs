// Q-08 read-only, binary SLE and inventories. kg H2O != kg solution.
export const NaClM=.05844277,H2OM=.01801528,Lf=.334,Lv=2.500,Ls=Lf+Lv,T0=273.15,Tr=273.16,Pt=6.11657,Rv=.0004615;
const nn=v=>Number.isFinite(v)&&v>=0;
export function checkNN(...a){if(!a.every(nn))throw RangeError('Требуется конечное неотрицательное количество');}
const poly=d=>d*(1.78+d*(-.0442+.000557*d))/100; // Bodnar 1993, wt fraction; d>=0
const deriv=d=>(1.78+d*(-.0884+.001671*d))/100;
export const curves=Object.freeze({
 V6:{id:'V6',maxDep:21.1,maxWt:.233},
 Bodnar:{id:'Bodnar',maxDep:21.2,maxWt:poly(21.2)},
 BodnarMatched:{id:'BodnarMatched',maxDep:21.1,maxWt:.233} // sensitivity only; exact V6 endpoint
});
export function requiredWt(d,c=curves.Bodnar){
 if(!Object.values(curves).includes(c)||!nn(d)||d>c.maxDep)throw RangeError('Вне ледовой ветви бинарной диаграммы');
 if(c.id==='V6')return c.maxWt*d/c.maxDep;
 if(c.id==='BodnarMatched'&&d>20)return poly(20)+(c.maxWt-poly(20))*(d-20)/(c.maxDep-20);
 return poly(d);
}
// Given a finite kg salt/kg solution, interpolate only on the accepted ice branch.
// Once saturated, excess salt stays solid; this kinetic-free stand does not assign mineralogy.
export function depression(wt,c){
 if(!Number.isFinite(wt)||wt<0||wt>1)throw RangeError('Недопустимая массовая доля');
 if(wt>=c.maxWt)return c.maxDep;
 if(c.id==='V6')return c.maxDep*wt/c.maxWt;
 if(c.id==='BodnarMatched'&&wt>poly(20))return 20+(wt-poly(20))*(c.maxDep-20)/(c.maxWt-poly(20));
 let d=c.maxDep*wt/c.maxWt;
 for(let k=0;k<8;k++){const next=Math.max(0,Math.min(c.maxDep,d-(poly(d)-wt)/deriv(d)));
  if(Math.abs(next-d)<1e-13)return next;d=next;}
 return d;
}
export function solution(W,S,c){
 checkNN(W,S);const salt=W===0?0:Math.min(S,W*c.maxWt/(1-c.maxWt));
 const wt=S>0?Math.min(c.maxWt,S/(W+S)):0,tf=-depression(wt,c);
 return {wt:W?wt:null,tf,dissolved:salt,solid:S-salt,
   // Same activity proxy as V6: thermodynamic estimate AT THE LIQUIDUS carried unchanged off it.
   aw:Math.exp(-Lf/Rv*(1/(T0+tf)-1/T0))};
}
// Independent Murphy & Koop (2005), eqs 7 and 10; Pa; restrict to 190..273.16 K.
export function saturationMK(k){
 if(!Number.isFinite(k)||k<190||k>273.16)throw RangeError('Температура вне исследуемого диапазона');
 const ln=Math.log(k),icePa=Math.exp(9.550426-5723.265/k+3.53068*ln-.00728332*k),
   liquidPa=Math.exp(54.842763-6763.22/k-4.210*ln+.000367*k+Math.tanh(.0415*(k-218.8))*(53.878-1331.22/k-9.44523*ln+.014025*k));
 return {icePa,liquidPa,iceCoexistenceAw:icePa/liquidPa};
}
export function headTest(tempC,aw,partialMbar,totalMbar){
 if(!Number.isFinite(aw)||aw<=0||aw>1)throw RangeError('0 < активность ≤ 1');checkNN(partialMbar,totalMbar);
 if(partialMbar>totalMbar)throw RangeError('Парциальное давление выше полного');
 const sat=saturationMK(T0+tempC),eqMbar=aw*sat.liquidPa/100,diff=eqMbar-partialMbar;
 return {eqMbar,partialMbar,totalMbar,iceCoexistenceAw:sat.iceCoexistenceAw,diffMbar:diff,
  tendency:Math.abs(diff)<1e-8?'equilibrium':diff>0?'evaporation':'condensation',boilingFavoured:totalMbar<eqMbar,
  // Unknown areas/transport of outside air and its boundary do not determine an evaporation rate.
  externalMassFluxKgM2s:null};
}
export function splitSurface(liquidKg,poreCap,solubleSaltKg){
 checkNN(liquidKg,poreCap,solubleSaltKg);if(!liquidKg&&solubleSaltKg)throw RangeError('Растворённая соль без воды');
 const open=Math.max(0,liquidKg-poreCap),openSalt=liquidKg?solubleSaltKg*(open/liquidKg):0;
 return {openWaterKg:open,poreWaterKg:liquidKg-open,openSaltKg:openSalt,poreSaltKg:solubleSaltKg-openSalt};
}
// Separate cold endpoint: how much H2O COULD be bound in NaCl·2H2O if equilibrated
// BELOW the eutectic. Not a day-to-day kinetic or heat prediction.
export function coldSolidEndpoint(waterKg,saltKg){
 checkNN(waterKg,saltKg);const m=Math.min(saltKg/NaClM,waterKg/(2*H2OM)),boundH2O=m*2*H2OM,hydrateNaCl=m*NaClM;
 return {boundH2O,hydrateNaCl,unboundH2O:Math.max(0,waterKg-boundH2O),unhydratedNaCl:Math.max(0,saltKg-hydrateNaCl),liquidAtBinaryEquilibriumKg:0};
}
// Separate finite inventory comparisons per dry kilogram; do not add them together or to Mars.
export function materialEnvelopes(soilKg=1){
 checkNN(soilKg);const Mcl=.03545,Mo=.015999,Mg=.024305,Ca=.040078,N=.014007,anion=Mcl+4*Mo,mNO3=N+3*Mo;
 function phoenix(f,M,mg){
  const perchlorate=soilKg*f,n=perchlorate/anion,cat=n/2*M,drySalt=perchlorate+cat;
  return {perchlorateAnionKg:perchlorate,cationKg:cat,drySaltEquivalentKg:drySalt,
   cationMol:n/2,anionMol:n,netMolCharge:2*(n/2)-n,
   // 44 wt% Mg salt at its eutectic; this is a supply ceiling IF every ion goes into that solution, NOT a phase calculation.
   eutecticWaterUpperKg:mg?drySalt*(1-.44)/.44:null};
 }
 function fixedN(lo,hi){return [lo,hi].map(ppm=>soilKg*ppm*1e-6*N/mNO3);}
 return {basisDryKg:soilKg,phoenixMg:[phoenix(.004,Mg,true),phoenix(.006,Mg,true)],
  phoenixCa:[phoenix(.004,Ca,false),phoenix(.006,Ca,false)],
  galeTotalNequivalentKg:{Rocknest:fixedN(110,300),JohnKlein:fixedN(70,260),Cumberland:fixedN(330,1100)},
  hellasNDeliverableKg:null,hellasPDeliverableKg:null,localDonorAcceptorActivities:null,chemicalWorkJ:null,biosignature:null};
}

// Independent water-only transfer tests on a segregated film, not a velocity law.
// Within the water-rich branch we may report the new salinity and ice liquidus;
// beyond its calibrated range DO NOT assume the eutectic is the evaporite solubility.
export function filmConcentration(w0,s0,remove,mode){
 checkNN(w0,s0,remove);if(remove>w0||!['freeze','evaporate'].includes(mode))throw RangeError('Недопустимый перенос');
 const left=w0-remove,w=left>0?s0/(left+s0):null,supported=w!==null&&w<=curves.Bodnar.maxWt;
 return {remainingWaterKg:left,transferredToIceKg:mode==='freeze'?remove:0,transferredToVaporKg:mode==='evaporate'?remove:0,
   retainedSaltKg:s0,soluteExportKg:0,dissolvedWtIfOnIceBranch:supported?w:null,
   liquidusCIfOnIceBranch:supported?-depression(w,curves.Bodnar):null,
   latentHeatIntoFilmJ:(mode==='freeze'?-Lf:Lv)*remove*1e6,
   partitionOutsideIceBranch:left===0?'dry; solid phase not assigned':supported?null:'requires salt-side phase/solubility data'};
}
