// Independent shadow inventory verification; uses exported end-day values, not reported solver residuals.
import {G} from './reference.mjs';import {reference,geometryCheck} from './audit.mjs';
export function shadowLedger(data,f){
 if(f.sourceSeriesSha!==reference.csvSHA256||f.nDays!==687||f.daySeconds!==86400)throw Error('boundary provenance');geometryCheck(data.sectors);const result={},s=data.sectors;
 const sum=(a)=>a.reduce((x,y)=>x+y,0);const initialStock=f.gas0KgGlobalM2+f.otherIce0KgGlobalM2+sum(s.map(q=>q.weight*f.bands[q.bandIndex-6].openingMass));
 for(const [key,c] of Object.entries(data.cases)){
  if(c.m.length!==687||c.shadowGasKgM2.length!==687)throw Error(key+' incomplete mass trajectory');let worst=0,worstP=0,minGas=Infinity,maxProjection=0;
  for(let d=0;d<687;d++){const r=reference.rows[d],m=c.m[d],gas=c.shadowGasKgM2[d];if(m.length!==24||m.some(v=>!Number.isFinite(v)||v<0)||!(Number.isFinite(gas)&&gas>=0))throw Error(key+' unphysical inventory');const local=sum(s.map((q,i)=>q.weight*m[i])),ref=sum(s.map(q=>q.weight*r[q.bandIndex-3]));
   const projected=r[2]-(local-ref)*G/100,fromStock=gas*G/100+f.nonCO2mbar;worst=Math.max(worst,Math.abs(initialStock-f.otherIceKgGlobalM2[d]-gas-local));worstP=Math.max(worstP,Math.abs(projected-fromStock));minGas=Math.min(minGas,gas);maxProjection=Math.max(maxProjection,Math.abs(fromStock-r[2]));}
  result[key]={fixedWholeStockGlobalKgM2:initialStock,maxAbsEndDayResidualGlobalKgM2:worst,maxAbsProjectedPressureDifferenceUsingQ15RoundedCSVMbar:worstP,minGaseousStockGlobalKgM2:minGas,maxAbsPressureDepartureFromPrescribedMbar:maxProjection,passedRoundedOutputConsistency:worst<9e-8&&worstP<1e-6};
 }return result;
}
