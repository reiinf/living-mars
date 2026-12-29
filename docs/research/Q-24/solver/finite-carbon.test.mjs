import test from 'node:test';import assert from 'node:assert/strict';
import {solve,liquidAtPressure,MW,uptakeFraction} from './finite-carbon.mjs';import {warmK0,warmAcid,warmConstants,warmKw} from './empirical.mjs';
const a={pressureAtm:.1,gasCO2Mol:.09,nonCO2DryMol:.01,waterVaporMol:.004,waterKg:2,dissolvedSaltKg:.06,drySaltKg:.01};
const k={K0:.07,K1:1e-6,K2:1e-10,Kw:1e-14},ke={...k,K1:0,K2:0};
const eq=(a,b,tol=3e-13)=>assert.ok(Math.abs(a-b)<=tol*Math.max(1,Math.abs(a),Math.abs(b)),a+' != '+b);
test('finite, distinct closure formulas; analytic piston and rigid molecular-only',()=>{
 for(let law of ['piston','rigid','imposed']){
  let r=solve(a,ke,{law}),w=a.waterKg/(1+MW*Math.sqrt(ke.Kw)),q=w*k.K0*a.pressureAtm, B=a.nonCO2DryMol+a.waterVaporMol,C=a.gasCO2Mol;
  let ans=law==='rigid'?C/(1+q/(C+B)):law==='piston'?2*C*B/(B+q-C+Math.sqrt((B+q-C)**2+4*C*B)):null;
  if(ans!==null){eq(r.finalGasCO2Mol,ans);eq(r.aqMol,C-ans);}else eq(r.aqMol,w*k.K0*a.pressureAtm*C/(C+B));
 }
});
test('dry, decarbonated, no solubility, pure water, carbon initially dissolved',()=>{
 let dry=solve({...a,waterKg:0,dissolvedSaltKg:0},k);eq(dry.aqMol,0);assert.equal(dry.pHm,null);
 for(let acid of [0,.001]){let unc=solve({...a,gasCO2Mol:0,HClmol:acid},k);eq(unc.aqMol,0);eq(unc.chargeResidualMol,0);eq(unc.formalWaterResidualKg,0);}
 eq(solve(a,{...k,K0:0}).aqMol,0);
 let transfer=solve({...a,gasCO2Mol:0,liquidCarbonMol:.01},k);assert(transfer.finalGasCO2Mol>0&&transfer.finalGasCO2Mol<.01);
 eq(transfer.carbonResidualMol,0);eq(solve({...a,HClmol:.01},k).chargeResidualMol,0);
});
test('piston collapse: no physical gas pressure in empty headspace',()=>{
 for(let C of [.0002,.7]){
  let x=solve({...a,gasCO2Mol:C,nonCO2DryMol:0,waterVaporMol:0},ke);
  if(C<.001){assert.equal(x.phase,'no-gas');assert.equal(x.gasCO2PartialAtm,null);assert(x.equivalentAqueousPressureAtm<a.pressureAtm);eq(x.volumeRatio,0);}
  else{assert.equal(x.phase,'gas-present');eq(x.gasCO2PartialAtm,a.pressureAtm);}
  eq(x.carbonResidualMol,0);
 }
});
test('invariance with complete scaling, not scaling water alone',()=>{
 for(let f of [.001,.24,7,1000])for(let law of ['piston','rigid','imposed']){
  let u={...a,NaOHmol:.001,liquidCarbonMol:.007},r=solve(u,k,{law}),uq=Object.fromEntries(Object.entries(u).map(([name,v])=>[name,v*(name==='pressureAtm'?1:f)])),x=solve(uq,k,{law});
  eq(x.pHm,r.pHm);eq(x.aqMol,r.aqMol*f);eq(x.gasCO2PartialAtm,r.gasCO2PartialAtm);
 }
 assert.notEqual(solve({...a,waterKg:a.waterKg*10},k).gasCO2PartialAtm,solve(a,k).gasCO2PartialAtm);
});
test('closed C/charge/formal H & O/salt inventories, finite residuals',()=>{
 for(let p of [.001,.15,1])for(let c of [0,1e-9,.001,4,50])for(let acid of [-.03,0,.001,.1])for(let water of [.2,10,24])for(let law of ['piston','rigid']){
  let u={...a,pressureAtm:p,gasCO2Mol:c,waterKg:water,NaOHmol:Math.max(acid,0)*water,HClmol:Math.max(-acid,0)*water};
  let x=solve(u,k,{law});eq(x.aqMol+x.finalGasCO2Mol,c);eq(x.chargeResidualMol,0);
  eq(x.H+2*x.freeWaterKg/MW+x.HCO3+x.OH,2*water/MW+u.NaOHmol+u.HClmol);
  eq(x.freeWaterKg/MW+2*(x.finalGasCO2Mol+x.CO2star)+3*(x.HCO3+x.CO3)+x.OH,water/MW+2*c+u.NaOHmol);
  eq(x.saltLiquidKg+x.saltDryKg,u.dissolvedSaltKg+u.drySaltKg);assert(x.freeWaterKg>0);eq(x.formalWaterResidualKg,0);
 }
});
test('same saline medium & pCO2, increasing strong base changes DIC and molal acidity; CO2* molality stays conditional',()=>{
 let y=solve(a,k,{law:'imposed'}),x=solve({...a,NaOHmol:.01},k,{law:'imposed'});
 assert(x.aqMol>y.aqMol);assert(x.pHm>y.pHm);eq(x.CO2star/x.freeWaterKg,y.CO2star/y.freeWaterKg);
});
test('independent source ranges, salting-out sign and parameter sentinel',()=>{
 for(let x of [-21.2,-.01,51]){assert.equal(warmK0(x,.2),null);assert.equal(warmAcid(x,.2),null);}
 assert.equal(warmK0(10,4),null);assert.equal(warmAcid(10,.02),null);assert.equal(warmK0(10,NaN),null);
 assert(Math.abs(warmK0(0,0)-.07726)<.0008);assert(warmK0(0,1)<warmK0(0,0));
 assert(warmConstants(25,1).K2>0);eq(uptakeFraction(0),0);eq(uptakeFraction(Infinity),1);
 assert.throws(()=>solve({...a,waterKg:-1},k));assert.throws(()=>solve({...a,waterKg:0},k));
});

test('same-scale warm water ion products (1935 EMF in NaCl, table substrate and solvent activity only once)',()=>{
 eq(warmKw(25,0)/1e-14,1.007);eq(warmKw(10,.51)/1e-14,.2919/.520);eq(warmKw(40,2.01)/1e-14,2.914/.654);
 assert.equal(warmKw(-1,.11),null);assert.equal(warmKw(25,3.02),null);assert(warmKw(1,.17)>0);
 // Separate older (same lab) numbers Harned 1925 JACS Table V: not a blind external validation.
 const ref=[[.1,1.324],[1,1.353],[2,1.199],[3,1.056]];
 for(const [m,hTimes1e7] of ref){const old=hTimes1e7*hTimes1e7*1e-14;
   assert(Math.abs(warmKw(25,m)/old-1)<.13);}
});
