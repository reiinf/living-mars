// Read-only driver. Frozen flow boundary from V7, not a second climate world or Earth ephemeris.
import fs from 'node:fs';import path from 'node:path';import {pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';
import {KG,YEAR,DAY,G,A,L,init,step,pp,caps,sumQ} from './carbon.mjs';import {mola,root,api,canonicalQ} from './validate.mjs';
const {createWorld,DAY:MS}=await api('world.js'),{openAtmosphere,stepAtmosphere}=await api('atmosphere.js'),{v6Escape}=await api('species-escape.js');
const specRaw=fs.readFileSync(new URL('./world-v7-c501226e.json',import.meta.url));if(createHash('sha256').update(specRaw).digest('hex')!=='fb088a9ba2aa981c5ca3d2aa80f9f9c66141cd9dcbfd46d36f87fe9e92c81361')throw Error('wrong baseline');const spec=JSON.parse(specRaw);
const trained=JSON.parse(fs.readFileSync(new URL("./calibration.json",import.meta.url))).selected;
export function reference(h){
 const w=createWorld(spec),p=[];let endHeat=0,exSpend=0;for(let i=0;i<=h;i++){
  const z=w.sample(w.epoch+i*MS),r=z.atmosphere.state,f=z.atmosphere.flows, oxy=r.air.o2+f.degassed.o2;
  p.push([z.daily.weather,z.daily.heat,oxy?f.bound.o2/oxy:0,sumQ(f.degassed),z.pressure,sumQ(r.deep)]);if(z.daily.heat>0)endHeat=i+1;exSpend+=z.daily.heat;}
 return {p,endHeat,exSpend};}
function spin(c,qCO2){const s=init(mola,{...canonicalQ,co2:qCO2},{...trained,...c});
 for(let k=0;k<12*YEAR/s.c.dt;k++)step(s);s.day=0;s.ix=0;return s;}
export function matchOpening(c={}){
 // Isolate phase-appropriate inventory. Keep starting masses of *all other* gases,
 // target the pressure, and explicitly disclose the added pre-existing seasonal solid.
 const target=canonicalQ.co2;let x=target+.5,s;
 for(let i=0;i<8;i++){s=spin(c,x);const error=s.q.co2-target;if(Math.abs(error)<1e-8)break;x-=error;}
 if(Math.abs(s.q.co2-target)>1e-6)throw Error('starting pressure not matched');
 return s;}
const add=(a,b)=>a+b;
function ledgerSrc(ledger,dm){const total=sumQ(ledger.deep);if(dm<0||dm>total+1e-8)throw Error('deep overdraw');
 for(const k in ledger.deep){let x=total?Math.min(ledger.deep[k],ledger.deep[k]*dm/total):0;ledger.deep[k]-=x;ledger.air[k]+=x;}}
export function replay(ref,opts={}){
 const {h=3652,valve='frozen V7 source',impact=true,mature=false,phase=true,heatUnitJ=2e6,...cfg}=opts;const c={...trained,orbit:'world',...cfg,phase};
 let s=mature?matchOpening(c):init(mola,canonicalQ,c);if(!mature)for(const col of s.cols)col.T.fill(273.15+spec.genesis.temperatureC);
 let led=openAtmosphere(6.36,.008268,260),carry=null;
 // Numerical tolerance <1e-8 mbar on relative root: use the actual spin-up air. No other change.
 led.air={...s.q};const c0=caps(s),cap0=c0.reduce(add,0),budget0=Object.values(led).reduce((t,r)=>t+sumQ(r),cap0);
 const last=[],key=new Set([0,8,45,75,180,365,687,ref.endHeat,3652,h]),snap=[],res0={mass:0,species:0,capMin:Infinity},bySpecies={};
 const totals=()=>Object.fromEntries(Object.keys(s.q).map(k=>[k,Object.values(led).reduce((t,r)=>t+r[k],k==='co2'?caps(s).reduce(add,0):0)]));Object.assign(bySpecies,totals());
 const record=d=>{if(key.has(d))snap.push({day:d,P:sumQ(s.q),pCO2:pp(s.q),capN:caps(s)[0],capS:caps(s)[1],deep:sumQ(led.deep),controlP:ref.p[d][4]});};record(0);
 let spentHeat=0,ageFirst=null,absDeg=0,maxPDiff=0,kgSolidInOut=[0,0], maxPeakPre=[0,0],maxPeakPost=[0,0],peakYear;
 for(let i=0;i<h;i++){
  const [weather,hK,ox,fV7,pV7]=ref.p[i],P=sumQ(led.air),deep=sumQ(led.deep);
  // One pass through the same deep stock. Use exact canonical released flow for no-pump comparator,
  // never use P_air + cap_weight as a physical measurement at Cerberus.
  const source=!impact?0:valve==='instant air'?Math.min(deep,Math.max(0,198-P)*.007*weather*Math.sqrt(Math.min(1,deep/260))):valve==='frozen V7 source'?fV7:NaN;
  if(!Number.isFinite(source))throw Error('unknown valve');absDeg+=source;
  ledgerSrc(led,source);let g=stepAtmosphere(led,{weather,volatiles:0,initialGasMbarEq:260,oxygenOxidationFraction:ox,escapeOperator:v6Escape,compensateEscape:true,escapeCarry:carry});
  carry=g.escapeCarry;led=g.state;s.q={...led.air};const dHeat=impact?hK:0,ir=dHeat*heatUnitJ/DAY;spentHeat+=dHeat;
  for(let j=0;j<1/s.c.dt;j++){step(s,{heatW:ir});if(i>=h-YEAR){for(let n=0;n<s.N;n++){const dm=s.Dm[n]*s.bands[n].w*G/100;kgSolidInOut[dm>0?0:1]+=Math.abs(dm);}}}led.air={...s.q};
  const ca=caps(s),sum=ca.reduce(add,0),tot=totals();
  res0.mass=Math.max(res0.mass,Math.abs(Object.values(led).reduce((t,r)=>t+sumQ(r),sum)-budget0));res0.species=Math.max(res0.species,...Object.keys(tot).map(k=>Math.abs(tot[k]-bySpecies[k])));
  res0.capMin=Math.min(res0.capMin,...s.cols.map(c=>c.m));if(sum>1e-8&&ageFirst===null)ageFirst=i+1;
  let m=i<ref.endHeat?maxPeakPre:maxPeakPost;for(let j=0;j<2;j++)m[j]=Math.max(m[j],ca[j]);
  const p=sumQ(s.q);if(!phase&&impact&&!mature)maxPDiff=Math.max(maxPDiff,Math.abs(p-ref.p[i+1][4]));
  if(i>=h-YEAR)last.push([p,...ca,pp(s.q)]);
  record(i+1);
 }
 const rng=j=>[Math.min(...last.map(x=>x[j])),Math.max(...last.map(x=>x[j]))];
 const pR=rng(0), lastCaps=[rng(1),rng(2)];return {opts,cap0N:c0[0],cap0S:c0[1],day0Air:budget0-cap0-260,initialAccountMbar:budget0,heatSpentDegreeEq:spentHeat,sourceIntegratedMbar:absDeg,ageFirst,deepEnd:sumQ(led.deep),maxPeakPre,maxPeakPost,finalYear:{P:pR,pressureSwing:pR[1]-pR[0],capN:lastCaps[0],capS:lastCaps[1],partialCO2:rng(3),grossCondensedMbarInLastMY:kgSolidInOut[0],grossSublimatedMbarInLastMY:kgSolidInOut[1]},res0,maxEnergyJm2:s.maxGE,maxTransportW:s.maxDiff,maxClosingMass:s.maxEE,maxFrostK:s.maxTf,maxPDiff,snap};}
export function batch(){const h=36525,ref=reference(h),rows={};
 for(const [id,opts] of Object.entries({
  passive:{h,phase:false},thermalOnlyNoImpact:{h:6870,impact:false},reference:{h},actualPValve:{h,valve:'instant air'},coolRedistribution:{h,D0:.0075,tauHi:.265},warmRedistribution:{h,D0:.03,tauHi:.8},unmixedWeakValve:{h,D0:.0075,tauHi:.265,valve:'instant air'},weakTransportOnly:{h:6870,D0:.0075},lowOpacityOnly:{h:6870,tauHi:.265},highTransportOnly:{h:6870,D0:.03},highOpacityOnly:{h:6870,tauHi:.8},modernOrbit:{h:6870,orbit:'modern'},noHeatButDegas:{h:6870,heatUnitJ:0},warmStartWithCap:{h:6870,mature:true},refined:{h:6870,n:72,dt:.5}
 }))rows[id]=replay(ref,opts);
 const stock={};for(const orbit of ['modern','world']){const s=matchOpening({orbit});stock[orbit]={N:caps(s)[0],S:caps(s)[1],gas:sumQ(s.q),totalActiveCO2E16:(s.q.co2+caps(s).reduce(add,0))*KG/1e16};}
 return {baseline:{release:'0.9.18',worldDigest:createHash('sha256').update(specRaw).digest('hex'),lastHeatDeliveryDay:ref.endHeat,spent:ref.exSpend,canonicalDeep:ref.p[h][5]},openingAtSteadySeason:stock,rows};}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url)console.log(JSON.stringify(batch(),null,2));
