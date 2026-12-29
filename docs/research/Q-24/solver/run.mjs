import {writeFile} from 'node:fs/promises';import {pathToFileURL} from 'node:url';import {resolve} from 'node:path';import assert from 'node:assert/strict';
import {holdouts} from './holdouts.mjs';import {solve,MW,uptakeFraction} from './finite-carbon.mjs';import {warmSeries,warmK0,warmConstants,warmAcid} from './empirical.mjs';import {ixModel} from './ix.mjs';
export const SNAPSHOT=101.30457465,N=36525,FLOOR=1e-6;
const n=()=>({count:0,sum:0,min:Infinity,max:-Infinity,atMax:null,atMin:null});
function put(s,x,age){if(!Number.isFinite(x))throw Error('nonfinite stat');s.count++;s.sum+=x;if(x<s.min){s.min=x;s.atMin=age;}if(x>s.max){s.max=x;s.atMax=age;}}
function finish(s){return {count:s.count,min:s.min===Infinity?null:s.min,atMin:s.atMin,max:s.max===-Infinity?null:s.max,atMax:s.atMax,mean:s.count?s.sum/s.count:null};}
const NC=.0120107,MC=.0440095;
const spec=(s,extra={})=>({...s.packet,...extra});
const strongDelta=(s,w,A)=>({...s,waterKg:w,NaOHmol:Math.max(A,0)*w,HClmol:Math.max(-A,0)*w});
function gasPV(u,r){return r.finalTotalPressureAtm*u.waterVaporMol/(r.finalGasCO2Mol+u.nonCO2DryMol+u.waterVaporMol);}
export function warmProbe(s,{law='piston',A=0,kw=undefined,m=s.saltMolal,gasShare=1,wetShare=1,molecular=false}={}){
 const k=warmConstants(s.groundC,m,{kw});if(!k||s.packet.waterKg<FLOOR)return null;
 if(molecular){k.K1=0;k.K2=0;}
 const u=strongDelta(spec(s),s.packet.waterKg*wetShare,A);
 // Inaccessible water and its proportional solute remain outside the experiment rather than disappearing.
 u.dissolvedSaltKg*=wetShare;u.gasCO2Mol*=gasShare;u.nonCO2DryMol*=gasShare;u.waterVaporMol*=gasShare;
 const r=solve(u,k,{law}),pr=r.gasCO2PartialAtm,p0=r.initialPartialAtm;
 const evap0=u.pressureAtm*u.waterVaporMol/(u.gasCO2Mol+u.nonCO2DryMol+u.waterVaporMol);
 return {r,summary:{aqMol:r.aqMol,co2starMol:r.CO2star,bicarbonateMol:r.HCO3,carbonateMol:r.CO3,gramsElementC:r.aqMol*NC*1000,
  gramsCO2Eq:r.aqMol*MC*1000,pHm:r.pHm,fractionOfStartingPacketCO2:r.aqMol/u.gasCO2Mol,pCO2dropMbar:(p0-pr)*1013.25,
  vapourPartialChangeMbar:law==='imposed'?null:(gasPV(u,r)-evap0)*1013.25,
  formalChemBoundWaterKg:r.formalChemBoundWaterKg,volumeRatio:r.volumeRatio,waterKg:u.waterKg,
  maxResidual:{C:r.carbonResidualMol,charge:r.chargeResidualMol,waterKg:r.formalWaterResidualKg}}};
}
function summaryProbe(s,opt){return warmProbe(s,opt)?.summary??null;}
function chemistry(s){
 const ref=summaryProbe(s);const src={age:s.age,site:s.site,TgC:s.groundC,liquidKg:s.packet.waterKg,exposedKg:s.exposedWaterKg,
 saltDissolvedKg:s.packet.dissolvedSaltKg,saltGkgSolution:s.saltGkgSolution,saltMolal:s.saltMolal,Pmb:s.packet.pressureAtm*1013.25,
 initialPco2Mbar:s.initialPco2Atm*1013.25,dryCO2Mol:s.packet.gasCO2Mol,nativeDryGasMol:s.dryMoles};
 if(!ref)return {...src,warmParameterSupportOnly:false,conditional:null,reason:s.packet.waterKg<FLOOR?'no-reportable-liquid':'outside-warm-NaCl-T/m-support'};
 const exposed=Math.min(1,s.exposedWaterKg/s.packet.waterKg);
 return {...src,warmParameterSupportOnly:true,conditional:ref,controls:{
 pureWaterCoefficientControl:summaryProbe(s,{m:0}),physicalOnlyHenry:summaryProbe(s,{molecular:true}),
 fixedVolume:summaryProbe(s,{law:'rigid'}),fixedPco2:summaryProbe(s,{law:'imposed'}),
 surfaceAccessibleOnly:summaryProbe(s,{wetShare:exposed}),onePercentSameMixGas:summaryProbe(s,{gasShare:.01}),
 onePermilleSameMixGas:summaryProbe(s,{gasShare:.001}),kwLow:summaryProbe(s,{kw:1e-16}),kwHigh:summaryProbe(s,{kw:1e-12}),
 acid1meq:summaryProbe(s,{A:-.001}),base1meq:summaryProbe(s,{A:.001}),base5meq:summaryProbe(s,{A:.005})}};
}
function st(){const acc={};for(const k of ['carbonG','co2EqG','fraction','molecularContribution','pureWaterDICDifferenceG','imposedVsSealedPct','pHUnbuffered',
 'kwEndMemberPHSpan','kwEndMemberAqRelative','Aplus5vs0PH','Aplus5vs0Cmol','noContactToFullCmol','vapourPartialChangeMbar','singleUptakeApparentThermalScaleK',
 'freeWaterNaClShiftMolal','closureC','closureCharge','closureW','fractionSmallGas','imposedPHm7RequiredBaseMeqPerKg','biasIfWaterVaporIgnoredMbar'])acc[k]=n();return acc;}
function compareStats(acc,s){
 const v=summaryProbe(s),mol=summaryProbe(s,{molecular:true}),pure=summaryProbe(s,{m:0}),op=summaryProbe(s,{law:'imposed'}),
 b5=summaryProbe(s,{A:.005}),kl=summaryProbe(s,{kw:1e-16}),kh=summaryProbe(s,{kw:1e-12}),small=summaryProbe(s,{gasShare:.01});
 const k=warmConstants(s.groundC,s.saltMolal);
 const u=s.packet,c=k.K0*s.initialPco2Atm,hFixed=1e-7;
 const fixed7Missing=1000*(c*k.K1/hFixed+2*c*k.K1*k.K2/(hFixed*hFixed)+k.Kw/hFixed-hFixed);
 const tc=s.groundC,T=tc+273.15, dt=.001,lg=(T0)=>Math.log(warmK0(T0,s.saltMolal));
 const deltaH=8.314462618*T*T*(tc>dt?(lg(tc+dt)-lg(tc-dt))/(2*dt):(lg(tc+dt)-lg(tc))/dt);
 const pH2Oignore=u.pressureAtm*s.dryCO2Fraction*1013.25;
 const all={carbonG:v.gramsElementC,co2EqG:v.gramsCO2Eq,fraction:v.fractionOfStartingPacketCO2,molecularContribution:v.co2starMol/v.aqMol,
 pureWaterDICDifferenceG:pure.gramsElementC-v.gramsElementC,imposedVsSealedPct:100*(op.aqMol/v.aqMol-1),pHUnbuffered:v.pHm,
 kwEndMemberPHSpan:Math.abs(kl.pHm-kh.pHm),kwEndMemberAqRelative:Math.abs(kh.aqMol/kl.aqMol-1),
 Aplus5vs0PH:b5.pHm-v.pHm,Aplus5vs0Cmol:b5.aqMol-v.aqMol,noContactToFullCmol:v.aqMol,
 vapourPartialChangeMbar:v.vapourPartialChangeMbar,singleUptakeApparentThermalScaleK:Math.abs(deltaH)*v.co2starMol/(s.columnHeatCapacityMJperK*1e6),
 freeWaterNaClShiftMolal:s.saltMolal*(u.waterKg/(u.waterKg-v.formalChemBoundWaterKg)-1),
 closureC:Math.abs(v.maxResidual.C),closureCharge:Math.abs(v.maxResidual.charge),closureW:Math.abs(v.maxResidual.waterKg),
 fractionSmallGas:small.fractionOfStartingPacketCO2,imposedPHm7RequiredBaseMeqPerKg:fixed7Missing,biasIfWaterVaporIgnoredMbar:pH2Oignore-s.initialPco2Atm*1013.25};
 // Only the *initial* dry-vs-total bias, not chemistry-induced pressure change.

 for(const [k,x] of Object.entries(all))put(acc[k],x,s.age);
}
// Laboratory T/S convex envelope (necessary, not sufficient) of the seven Bailey et al.
// setting pairs. Never treat T,S bounding rectangle or pressure as a joint validation.
export function coldHull(tc,S){if(!Number.isFinite(tc)||!Number.isFinite(S)||tc< -10||tc> -1)return false;
 const sLow=34.9+(-1-tc)*(151.9-34.9)/9;
 return S>=sLow-1e-9&&S<=151.9+1e-9;
}
function buildWindows(rows){let chain=[],best=[];for(const row of rows){if(chain.length&&chain.at(-1).age+1!==row.age){if(chain.length>best.length)best=chain;chain=[];}chain.push(row);}
 return chain.length>best.length?chain:best;}
export function finiteWindow(rows,xi){
 if(!rows.length)return null;
 // Isolated column for this window. Fix all starting gaseous carbon and nonCO2 inert
 // moles once; global composition is *not* newly imposed or recharged each day.
 // H2O, salt, air mechanical pressure and temperature are prescribed observations of IX,
 // no climate feedback. Mixing between gas and liquid uses same carbon ledger throughout.
 const C=rows[0].packet.gasCO2Mol,I=rows[0].packet.nonCO2DryMol,f=uptakeFraction(xi);
 let aq=0,grossIn=0,grossOut=0,maxAq=0,maxNoReset=0,sumSnapshot=0,last=null,maxC=0;
 for(const s of rows){
   const u=spec(s,{gasCO2Mol:C-aq,liquidCarbonMol:aq,nonCO2DryMol:I}),k=warmConstants(s.groundC,s.saltMolal);if(!k)throw Error('dynamic window outside domain');
   const target=solve(u,k);const d=(target.aqMol-aq)*f;
   aq+=d;if(d>=0)grossIn+=d;else grossOut-=d;maxAq=Math.max(maxAq,aq);maxC=Math.max(maxC,Math.abs((C-aq)+aq-C));
   const native=summaryProbe(s);sumSnapshot+=native.aqMol;maxNoReset=Math.max(maxNoReset,Math.abs(native.aqMol-target.aqMol));last=target;
 }
 return {first:rows[0].age,last:rows.at(-1).age,steps:rows.length,exposurePerDay:xi===Infinity?'instant-equilibrium':xi,
 startCMol:C,startOtherDryMol:I,terminalAqMol:aq,terminalGasMol:C-aq,peakAqMol:maxAq,grossUptakeMol:grossIn,grossOutgasMol:grossOut,
 netMol:grossIn-grossOut,balanceResidual:Math.abs(grossIn-grossOut-aq),worstCResidual:maxC,
 invalidSumOfIndependentSnapshotsMol:sumSnapshot, maxEqDifferenceNativeVsNoRefillMol:maxNoReset};
}
export async function research(repo){
 const w=await ixModel(repo), sites=['valles','hellas','olympus'];let rows=Object.fromEntries(sites.map(s=>[s,[]]));
 const agg=Object.fromEntries(sites.map(s=>[s,{wet:0,warm:0,coldRectangle:0,coldHull:0,coldHullAndObservedPartialRange:0,outsideWarm:0,underMinus10:0,
 fullHorizonFrames:N+1,range:{temp:n(),sal:n(),p:n()},stats:st()}]));
 const requested=new Set([0,103,687]), details={};
 for(let day=0;day<=N;day++){
  const S=w.sample(day);if(requested.has(day))details[day]=S.map(chemistry);
  for(const s of S){const a=agg[s.site];if(s.packet.waterKg<FLOOR)continue;
   a.wet++;put(a.range.temp,s.groundC,day);put(a.range.sal,s.saltMolal,day);put(a.range.p,s.initialPco2Atm,day);
   if(s.groundC< -10)a.underMinus10++;
   if(s.groundC>=-10&&s.groundC<=-1&&s.saltGkgSolution>=34.9&&s.saltGkgSolution<=151.9)a.coldRectangle++;
   if(coldHull(s.groundC,s.saltGkgSolution))a.coldHull++;
   if(coldHull(s.groundC,s.saltGkgSolution)&&s.initialPco2Atm>=.001309&&s.initialPco2Atm<=.002488)a.coldHullAndObservedPartialRange++;
   if(!warmConstants(s.groundC,s.saltMolal)){a.outsideWarm++;continue;}
   a.warm++;rows[s.site].push(s);compareStats(a.stats,s);
  }}
 for(const s of sites){for(let k of Object.keys(agg[s].range))agg[s].range[k]=finish(agg[s].range[k]);
 for(let k of Object.keys(agg[s].stats))agg[s].stats[k]=finish(agg[s].stats[k]);}
 const windows={};for(const s of sites){const r=buildWindows(rows[s]);windows[s]=[0,.01,.1,1,Infinity].map(xi=>finiteWindow(r,xi));}
 return {baseline:"1b15ef4be902cccef845b9cb1f706c1fee47ce12",sourceEngine:'coupled-water-genesis-v1',snapshotAge:SNAPSHOT,
 snapshotUTC:new Date(w.observedUTC(SNAPSHOT)).toISOString(),exportedWarmHoldouts:holdouts(),snapshot:w.sample(SNAPSHOT).map(chemistry),
 scanNote:'All IX integer completed days, >=1 mg/m2 liquid; each instantaneous trial is an independent hypothetical equilibrium, not cumulative transfer. Warm support is temperature and NaCl strength only, never actual site/pressure validation.',
 horizon:N,rows:agg,windows,selectedFrames:details};
}
if(process.argv[1]&&pathToFileURL(resolve(process.argv[1])).href===import.meta.url){
 const [repo,out]=process.argv.slice(2);if(!repo||!out)throw Error('node run.mjs <pinned-repo> <out.json>');
 const res=await research(repo);await writeFile(out,JSON.stringify(res,null,2)+'\n');console.log('Full IX simulation completed.');for(let s of Object.keys(res.rows))console.log(s,res.rows[s].wet,res.rows[s].warm,res.rows[s].coldHull);
}
