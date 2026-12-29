import {warmK0} from './empirical.mjs';
// He & Morse, GCA 1993, measured neutral CO2 molality: independent of Harned-Davis 1943.
// 0,25,50 C, each predeclared NaCl m=.5,1,2,3 (inside H-D domain). No fitting or tuning.
// IUPAC-NIST 62_171 labels P as pCO2 and m1 as molality CO2; estimated rel. error 1.2%,
// coarse published rounding; comparison tests only molecular dissolution, not aqueous pH.
export const observations=[[0,.966,[63.6,57.8,45.7,39.5]],[25,.039,[1.20,1.10,.90,.80]],[50,.854,[15.5,14.7,13.3,10.6]]];
export function holdouts(){
 const rows=[];for(const [tempC,pCO2Atm,meas] of observations)
  [.5,1,2,3].forEach((mNaCl,i)=>{const molal=meas[i]/1000,KM=warmK0(tempC,mNaCl),pure=warmK0(tempC,0);
    rows.push({tempC,pCO2Atm,mNaCl,observedMolPerKgWater:molal,predicted:KM*pCO2Atm,
       pureWaterControl:pure*pCO2Atm,errPct:100*(KM*pCO2Atm/molal-1),pureWaterErrPct:100*(pure*pCO2Atm/molal-1)});});
 function score(rows){const M=key=>rows.reduce((n,r)=>n+Math.abs(r[key]),0)/rows.length;return {n:rows.length,mapePct:M('errPct'),pureWaterMapePct:M('pureWaterErrPct'),maxAbsPct:Math.max(...rows.map(r=>Math.abs(r.errPct)))};}
 return {source:'https://srdata.nist.gov/solubility/sol_detail.aspx?sysID=62_171',boundary:'neutral CO2 only; gas buffered in experiments; vessel near 1 atm TOTAL; no pH or site validation',all:score(rows),partial039atm:score(rows.filter(r=>r.pCO2Atm===.039)),rows};
}
