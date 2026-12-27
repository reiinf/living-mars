// Q-02E: an isolated, dry post-source climate experiment. No engine imports, clock,
// event injection, hydrology, life, configuration writes or publication.
import {ATMOSPHERE_SPECIES, openAtmosphere} from './atmosphere.js';
import {KG_PER_GLOBAL_MBAR} from './climate-feedback.js';
import {MARS_AREA_M2,STEFAN_BOLTZMANN as SIGMA} from './energy.js';

export const YEAR_DAYS=687; // rounded sidereal-season reference, circular orbit experiment
const DAY_S=86400, S=586.2, LATENT=590000, AMU=1.66053906660e-27;
const KEYS=['co2','n2','ar','o2','co'], ELEMENTS=['c','n','ar','o'];
const M=KEYS.map(k=>ATMOSPHERE_SPECIES[k].molarMass);
const EL=[[12.011/44.0095,0,0,1-12.011/44.0095],[0,1,0,0],[0,0,1,0],[0,0,0,1],[12.011/28.0101,0,0,1-12.011/28.0101]];
const kgPerMbarM2=KG_PER_GLOBAL_MBAR/MARS_AREA_M2;
const capFraction=(1-Math.sin(70*Math.PI/180))/2, lowFraction=1-2*capFraction;
const weights=[lowFraction,capFraction,capFraction];
const sum=a=>a.reduce((s,x)=>s+x,0), clamp=(x,a,b)=>Math.max(a,Math.min(b,x));
const range=(key,x,a=0,b=Infinity)=>{
  if(!Number.isFinite(x)||x<a||x>b) throw new RangeError(key);return x;
};
const freezeObj=x=>Object.freeze(Object.fromEntries(Object.entries(x).map(([k,v])=>[k,Object.freeze(v)])));
export const POST_IMPULSE_V5_FIXTURE=Object.freeze({
  day:1723,tempC:-60.06499450878786,
  state:freezeObj({
    air:{co2:135.79884636034404,n2:8.695235041344779,ar:2.6534046304305834,o2:3.876470812378431e-13,co:.2892025124918935,other:0},
    deep:{co2:0,n2:0,ar:0,o2:0,co:0,other:0},
    bound:{co2:0,n2:0,ar:0,o2:.0058906247985156,co:0,other:0},
    escaped:{co2:109.58776730142064,n2:6.958289398864561,ar:2.1399765263437622,o2:.0001923323091569341,co:.23119527165158682,other:0}
  })
});
const molar=(q)=>q.reduce((s,v,i)=>s+v/M[i],0);
const co2p=q=>{const n=molar(q);return n>0?sum(q)*(q[0]/M[0])/n:0;};
const elWeights=q=>ELEMENTS.map((_,j)=>q.reduce((s,v,i)=>s+v*EL[i][j],0));
const fromRecord=r=>{
  if(!r||!KEYS.every(k=>Number.isFinite(r[k])&&r[k]>=0)||r.other!==0) throw new TypeError('Неразрешённый сухой газ');
  return KEYS.map(k=>r[k]);
};
const toRecord=(keys,a)=>Object.fromEntries(keys.map((k,i)=>[k,a[i]]));

// Particle-rate scale for modern Mars: Lo (2021), Lillis (2017),
// Leblanc (2018), odd-N modeling (2025). Rates are INTERPRETIVE test inputs,
// not measurements of our 0.15-bar atmosphere and not a full photochemical model.
export const ESCAPE_REFERENCE=Object.freeze({
  atomicC:4.68e23, atomicO:4.3e25, atomicN:3.3e23+5.4e23,
  molecularCO2:9.6e22,molecularCO:4.7e23,molecularN2:1.2e23,atomicAr:4.2e22
});
// The individual daily packets are tiny compared with 135 mbar of CO2. Do not
// infer the packet from oldAir-newAir: its systematic rounding made identical
// imposed escape rates depend on the *size* of a reservoir that was still full.
const addTo=(a,round,i,q)=>{
  const y=q-round[i],next=a[i]+y;
  round[i]=(next-a[i])-y;a[i]=next;
};
const debit=(s,i,q)=>{
  if(q<=0)return 0;
  if(q>=s.air[i]){
    const rem=Math.max(0,s.air[i]-s.airRound[i]);s.air[i]=0;s.airRound[i]=0;
    return Math.min(rem,q);
  }
  addTo(s.air,s.airRound,i,-q);return q;
};
const transferPacket=(s,i,q)=>{
  const taken=debit(s,i,q);
  for(let j=0;j<4;j++)if(EL[i][j])addTo(s.escaped,s.escapedRound,j,taken*EL[i][j]);
  return taken;
};
/** C photochemical proxy CO2->C(space)+O2(retained);
 * O proxy CO2->O(space)+CO(retained). No double-count of escaped atoms.
 * Rates bound to parent availability; real dissociation/recombination routes unresolved.
 */
function escapeAtoms(s,sec,multiplier) {
  const scale=AMU*sec*multiplier/KG_PER_GLOBAL_MBAR,r=ESCAPE_REFERENCE;
  const carbon=12.011, oxygen=M[0]-M[4];
  let take=debit(s,0,r.atomicC*scale*M[0]);const c=take*carbon/M[0];
  addTo(s.air,s.airRound,3,take-c);addTo(s.escaped,s.escapedRound,0,c);
  take=debit(s,0,r.atomicO*scale*M[0]);
  const o=take*oxygen/M[0];addTo(s.air,s.airRound,4,take-o);addTo(s.escaped,s.escapedRound,3,o);
  transferPacket(s,0,r.molecularCO2*scale*M[0]);
  transferPacket(s,1,(r.atomicN*.5+r.molecularN2)*scale*M[1]);
  transferPacket(s,2,r.atomicAr*scale*M[2]);
  transferPacket(s,4,r.molecularCO*scale*M[4]);
  return {carbon:c,oxygen:o};
}

// Mean daily sunlight, equally spaced in sin(latitude) gives equal surface area.
// The broad low-latitude box is a spherical residual; globally exactly S/4.
// The orbit is deliberately circular at today's mean distance, Ls=0 at start.
function capSun(sign,sinDecl){
  const n=24,lo=1-2*capFraction,d=(1-lo)/n,cosDecl=Math.sqrt(1-sinDecl*sinDecl);
  let u=0;
  for(let j=0;j<n;j++){
    const s=sign*(lo+(j+.5)*d),a=s*sinDecl,b=Math.sqrt(1-s*s)*cosDecl;
    const omega=Math.acos(clamp(-a/b,-1,1));
    u+=S/Math.PI*(a*omega+b*Math.sin(omega));
  }
  return u/n;
}
export function solarCycleAt(day){
  range('Сутки',day,0,YEAR_DAYS*1e4);
  const sinDecl=Math.sin(25.19*Math.PI/180)*Math.sin(2*Math.PI*(day%YEAR_DAYS)/YEAR_DAYS);
  const north=capSun(1,sinDecl),south=capSun(-1,sinDecl);
  return [(S/4-capFraction*(north+south))/lowFraction,north,south];
}
/** Solid CO2 phase equilibrium in the valid bracket, Kieffer 2013 low-p then
 * NIST/Giauque-Egan high-p. Below 135 K/outside the solid fit -> no evaluated
 * phase step. This is a threshold, not a pressure clamp.
 */
export function frostTemperature(pMbar) {
  range('pCO2',pMbar);
  if(pMbar===0)return null;
  const low=3182.48/(27.9546-Math.log(100*pMbar));
  if(low>=135&&low<155)return low;
  const high=3.494+1301.679/(6.81228-Math.log10(pMbar/1000));
  return high>=154.26&&high<=195.89?high:null;
}
/** Published pure-CO2 grey curve 6-100 mbar; below/above are NOT a fit.
 * H2 has reference opacity, H3 couples to pressure with three explicitly bounded
 * hypothetical extensions (tau high endpoints at 200 mbar, not confidence).
 */
export function pressureOpacity(pMbar,mode='variable',highTau=.45){
  range('pCO2',pMbar);range('Tau200',highTau,.2646,.8);
  const tau=p=>.004*(100*p)**.4551;
  if(mode==='reference')return {tau:tau(6),status:'reference-only'};
  if(mode!=='variable') throw new RangeError('Opacity mode');
  if(pMbar<6)return {tau:tau(6)*pMbar/6,status:'hypothesis-below-fit'};
  if(pMbar<=100)return {tau:tau(pMbar),status:'pure-co2-fit-used-as-proxy'};
  const a=clamp((pMbar-100)/100,0,1);
  return {tau:tau(100)+(highTau-tau(100))*a,status:'hypothesis-above-fit'};
}
function implicitTemp(t0,c,dt,absorbedPlusTransport,k,latentJ=0){
  // Solve the monotone energy balance with safeguarded Newton. Heating/cooling
  // is finite; absolute zero is a hard lower bound, no flux clipping.
  const rhs=c*t0+dt*absorbedPlusTransport+latentJ;
  if(rhs<0) throw new Error('Вне области энергии теплообмена; уменьшите шаг');
  let low=0,high=Math.max(1,rhs/c),t=clamp(t0,low,high);
  for(let i=0;i<32;i++){
    const f=c*t+dt*k*t**4-rhs;
    if(Math.abs(f)<=1e-5)return t;
    if(f>0)high=t; else low=t;
    const next=t-f/(c+4*dt*k*t**3);
    if(next===t)return t;
    t=next>low&&next<high?next:(low+high)*.5;
  }
  return t;
}
/** Each cap is an enthalpy store C*T - L*ice [J/m² local].
 * Ice mass in kg/m²; air weights in global mbar. Both request transfers from
 * one CO2 stock at the old pressure. Reserve simultaneously, then heat/phase
 * solve with the actual allocated mass. No direct input except solar.
 */
function phaseStep(s,dt,sun,p){
  const n=s.air;
  const pp=co2p(n),pressure=sum(n),frost=frostTemperature(pp);
  const optical=pressureOpacity(pp,p.coupled?'variable':'reference',p.highTau);
  if(optical.status==='hypothesis-above-fit')s.highPressureDays+=dt/DAY_S;
  const k=SIGMA/(1+.75*optical.tau);
  // D based on the form in Marinova (2005) eq15, scaled by a declared sensitivity.
  const d=.5*100*(p.coupled?pressure:p.referencePressure)*1.3e-4*p.transportScale;
  const transport=[0,d*(s.t[0]-s.t[1]),d*(s.t[0]-s.t[2])];
  transport[0]=-capFraction*(transport[1]+transport[2])/lowFraction;
  const oldIce=s.ice.slice(),oldT=s.t.slice();
  const solar=oldT.map((_,i)=>sun[i]*(1-(i===0?p.lowAlbedo:
     p.lowAlbedo+(p.frostAlbedo-p.lowAlbedo)*oldIce[i]/(oldIce[i]+p.transitionIceKgM2))));
  const q=solar.map((x,i)=>x+transport[i]);
  const need=[0,0,0]; // + = deposit; - = sublime
  if(p.polarCycle&&frost!==null){
    for(let i=1;i<3;i++){
      const targetJ=p.capacity*(frost-oldT[i])+dt*(k*frost**4-q[i]);
      need[i]=Math.max(-oldIce[i], targetJ/LATENT);
    }
    const available=n[0]*kgPerMbarM2/capFraction;
    const deposited=Math.max(0,need[1])+Math.max(0,need[2]);
    const sublimed=-Math.min(0,need[1])-Math.min(0,need[2]);
    const frac=deposited>0?clamp((available+sublimed)/deposited,0,1):1;
    for(let i=1;i<3;i++){
      if(need[i]>0)need[i]*=frac;
      s.ice[i]=Math.max(0,oldIce[i]+need[i]);need[i]=s.ice[i]-oldIce[i];
    }
    const signed=capFraction*(need[1]+need[2])/kgPerMbarM2;
    addTo(n,s.airRound,0,-signed);if(n[0]<-1e-10)throw Error('Перерасход CO2');
    if(n[0]<0){n[0]=0;s.airRound[0]=0;}
  }
  let stepResidual=0,incoming=0,outgoing=0;
  for(let i=0;i<3;i++){
    const t=implicitTemp(oldT[i],p.capacity,dt,q[i],k,LATENT*need[i]);
    s.t[i]=t;
    const absorbed=solar[i]*dt,emitted=k*t**4*dt,
      sensible=p.capacity*(t-oldT[i]),latent=-LATENT*need[i];
    incoming+=weights[i]*absorbed;outgoing+=weights[i]*emitted;
    stepResidual+=weights[i]*(sensible+latent-(absorbed-emitted+dt*transport[i]));
  }
  const transferWm2=sum(weights.map((w,i)=>w*transport[i]));
  if(Math.abs(transferWm2)>1e-9)throw Error('Незамкнутый перенос энергии');
  s.phaseResidualJm2+=stepResidual;s.maxEnergyResidualJm2=Math.max(s.maxEnergyResidualJm2,Math.abs(stepResidual));
  // Integrate the net flux directly as well as both gross fluxes: the latter
  // are ~1e13 J/m² over the run and subtracting them loses significant digits.
  addTo(s.radiative,s.radiativeRound,0,incoming);
  addTo(s.radiative,s.radiativeRound,1,outgoing);
  addTo(s.radiative,s.radiativeRound,2,incoming-outgoing);
  s.turnover+=capFraction*(Math.abs(need[1])+Math.abs(need[2]))/kgPerMbarM2;
  s.frostUnknownDays+=frost===null?dt/DAY_S:0;
}
const cloneOpening=opening=>{
  const o=opening??POST_IMPULSE_V5_FIXTURE.state;
  const air=fromRecord(o.air),deep=fromRecord(o.deep),bound=fromRecord(o.bound),priorEscaped=fromRecord(o.escaped);
  return {air,deep,bound,priorEscaped};
};
const totalElements=s=>{
  const all=s.air.map((x,i)=>x+s.deep[i]+s.bound[i]+s.priorEscaped[i]+(i===0?capFraction*(s.ice[1]+s.ice[2])/kgPerMbarM2:0));
  return elWeights(all).map((x,i)=>x+s.escaped[i]);
};
const enthalpy=(s,c)=>sum(weights.map((w,i)=>w*(c*s.t[i]-LATENT*s.ice[i])));
function metrics(s,initial,annual,startTurnover,p) {
 const el=totalElements(s),err=el.map((x,i)=>x-initial.elements[i]);
 const iceMbar=capFraction*(s.ice[1]+s.ice[2])/kgPerMbarM2;
 const turnover=s.turnover-startTurnover, netIce=iceMbar-annual.openingIceMbarEq;
 return {
   yearMars:Math.round(s.day/YEAR_DAYS*1e9)/1e9,day:s.day,
   totalAirMbar:sum(s.air),co2PartialMbar:co2p(s.air),co2AirIceMbarEq:s.air[0]+iceMbar,
   polarIceMbarEq:iceMbar,escapedNewMbarEq:sum(s.escaped),
   priorEscapedMbarEq:sum(s.priorEscaped),closedDeepMbarEq:sum(s.deep),oldBoundMbarEq:sum(s.bound),airMbarEq:toRecord(KEYS,s.air),escapedElementMbarEq:toRecord(ELEMENTS,s.escaped),
   elementsResidualMbarEq:toRecord(ELEMENTS,err),maxAbsElementResidualMbarEq:Math.max(...err.map(Math.abs)),
   temperatureC:s.t[0]-273.15,meanC:sum(weights.map((w,i)=>w*s.t[i]))-273.15,polarTempC:s.t.slice(1).map(t=>t-273.15),
   maxAnnualPressureMbar:annual.maxP,minAnnualPressureMbar:annual.minP,annualPSpanMbar:annual.maxP-annual.minP,
   annualMeanK:annual.tempSum/annual.sampleDays,annualGlobalMinC:annual.minMean-273.15,annualGlobalMaxC:annual.maxMean-273.15,
   annualCO2TurnoverMbarEq:turnover,annualCO2ToIceMbarEq:(turnover+netIce)/2,
   annualCO2ToAirMbarEq:(turnover-netIce)/2,annualNetCO2ToIceMbarEq:netIce,co2TurnoverSinceOpeningMbarEq:s.turnover,
   annualCapFrostMaxKgM2:annual.frostMax,annualCapFrostMinKgM2:annual.frostMin,
   annualMaxLowC:annual.maxLow-273.15,annualMinLowC:annual.minLow-273.15,
   highPressureDays:s.highPressureDays,frostUnknownDays:s.frostUnknownDays,
   energyClosureJm2:p.hypothesis==='H1'?null:enthalpy(s,p.capacity)-initial.enthalpy-s.radiative[2],
   maxStepEnergyResidualJm2:p.hypothesis==='H1'?null:s.maxEnergyResidualJm2,
   solarJm2:p.hypothesis==='H1'?null:s.radiative[0],outgoingJm2:p.hypothesis==='H1'?null:s.radiative[1],
   netRadiativeJm2:p.hypothesis==='H1'?null:s.radiative[2],
   geothermalAfterSourceJm2:0
 };
}
/** Same finite stock; H0 counterfactual closed background; H1 original loss law
 * (constant weather for thermal relaxation), H2 seasonal transport fixed IR
 * at today's CO2, H3 pressure-coupled transport + bounded opacity sensitivity.
 * Times are whole Mars-years of 687 Earth days from a common seasonal phase.
 */
export function simulateLongCycle({
 hypothesis='H3',years=[1,3,10,100,1000],stepDays=1,escapeMultiplier=1,highTau=.45,
 lowAlbedo=.23,frostAlbedo=.55,capacityJm2K=2e6,transportScale=1,transitionIceKgM2=10,
 opening,tempC,polarCycle=true,seasonalForcing=true,h0Physics='reference'
}={}){
 if(!['H0','H1','H2','H3'].includes(hypothesis))throw Error('Вариант');
 if(!Array.isArray(years)||!years.length||years.some((y,i)=>!Number.isInteger(y)||y<1||y>1000||(i&&y<=years[i-1])))throw Error('Годы');
 range('Шаг',stepDays,1/1440,1);range('Стресс ухода',escapeMultiplier,0,1e6);
 range('C',capacityJm2K,1e5,1e8);range('Альбедо',lowAlbedo,0,1);range('Альбедо инея',frostAlbedo,lowAlbedo,1);
 range('Перенос',transportScale,0,3);range('Порог наледи',transitionIceKgM2,1e-5);
 range('Tau200',highTau,.2646,.8);
 if(hypothesis==='H1'&&stepDays!==1)throw Error('V5 сравнивается только по целому дню');
 if(hypothesis==='H0'&&(opening!==undefined||tempC!==undefined))throw Error('H0 имеет собственный закрытый контролируемый старт');
 if(typeof seasonalForcing!=='boolean'||typeof polarCycle!=='boolean')throw TypeError('Флаг физики');
 if(!['reference','pressure-coupled'].includes(h0Physics)||(hypothesis!=='H0'&&h0Physics!=='reference'))throw Error('Физика контрольной H0');
 const o=cloneOpening(hypothesis==='H0'?openAtmosphere(6.36,6.36*.0013,260):opening);
 if(hypothesis!=='H0'&&sum(o.deep)>1e-8)throw Error('Сначала завершить источник; опыт не рассчитывает теплоту дегазации');
 if(hypothesis==='H0')tempC=-63;else tempC=tempC??POST_IMPULSE_V5_FIXTURE.tempC;
 range('T K',tempC+273.15,100,350);
 // Same uniform initial thermal state and no resolved polar stock. No new ice is added.
 const s={...o,t:[tempC+273.15,tempC+273.15,tempC+273.15],ice:[0,0,0],escaped:[0,0,0,0],
   airRound:[0,0,0,0,0],escapedRound:[0,0,0,0],radiative:[0,0,0],radiativeRound:[0,0,0],
   day:0,turnover:0,maxEnergyResidualJm2:0,phaseResidualJm2:0,highPressureDays:0,frostUnknownDays:0};
 const p={hypothesis,coupled:hypothesis==='H3'||(hypothesis==='H0'&&h0Physics==='pressure-coupled'),referencePressure:sum(o.air),highTau,lowAlbedo,frostAlbedo,
   capacity:capacityJm2K,transportScale,transitionIceKgM2,polarCycle};
 const initial={elements:totalElements(s),enthalpy:enthalpy(s,p.capacity),pressure:sum(o.air),air:toRecord(KEYS,s.air)};
 const results=[],maxYear=years.at(-1),perDay=Math.ceil(1/stepDays),grid=YEAR_DAYS*perDay;
 if(maxYear*grid>2e7)throw Error('Слишком много подшагов для автономного стенда');
 // Cache an entire seasonal solar sequence; all sampled years share one orbital phase.
 const solarGrid=hypothesis==='H1'?null:Array.from({length:grid},(_,i)=>solarCycleAt((i+.5)*YEAR_DAYS/grid));
 // Matched no-season control: same annual incident energy in EACH box; no
 // annual warm/cold excursion. Do not compare to an unilluminated planet.
 const staticSun=solarGrid&&!seasonalForcing?[0,1,2].map(j=>solarGrid.reduce((v,row)=>v+row[j],0)/grid):null;
 for(let y=1;y<=maxYear;y++){
   let annual={maxP:sum(s.air),minP:sum(s.air),tempSum:0,sampleDays:0,
       openingIceMbarEq:capFraction*(s.ice[1]+s.ice[2])/kgPerMbarM2,
       maxLow:s.t[0],minLow:s.t[0],minMean:sum(weights.map((w,j)=>w*s.t[j])),maxMean:sum(weights.map((w,j)=>w*s.t[j])),frostMax:Math.max(s.ice[1],s.ice[2]),frostMin:Math.min(s.ice[1],s.ice[2])};
   const start=s.turnover,step=YEAR_DAYS/grid,dt=step*DAY_S;
   for(let i=0;i<grid;i++){
     if(hypothesis==='H1'){
       for(let j=0;j<KEYS.length;j++)transferPacket(s,j,s.air[j]*.00045);
       const target=210.15+.017*(co2p(s.air)-6.0738),T=s.t[0]+.012*(target-s.t[0]);s.t=[T,T,T];
     }else{
       // The very slow reservoirs are debited once per physical Earth day.
       // Subdividing the thermal step must not round tiny atom transfers to zero.
       if(i%perDay===0)escapeAtoms(s,DAY_S,escapeMultiplier);
       phaseStep(s,dt,staticSun??solarGrid[i],p);
     }
     const airP=sum(s.air);annual.maxP=Math.max(annual.maxP,airP);annual.minP=Math.min(annual.minP,airP);
     const mean=sum(weights.map((w,j)=>w*s.t[j]));annual.tempSum+=step*mean;annual.sampleDays+=step;
     annual.minMean=Math.min(annual.minMean,mean);annual.maxMean=Math.max(annual.maxMean,mean);
     annual.maxLow=Math.max(annual.maxLow,s.t[0]);annual.minLow=Math.min(annual.minLow,s.t[0]);
     annual.frostMax=Math.max(annual.frostMax,s.ice[1],s.ice[2]);
     annual.frostMin=Math.min(annual.frostMin,s.ice[1],s.ice[2]);
   }
   s.day=y*YEAR_DAYS;
   if(years.includes(y))results.push(metrics(s,initial,annual,start,p));
 }
 return {status:'dry-seasonal-shadow-not-live',hypothesis,initial:{airMbarEq:initial.air,pressureMbar:initial.pressure},
   params:{stepDays:YEAR_DAYS/grid,escapeMultiplier,highTau,lowAlbedo,frostAlbedo,capacityJm2K,transportScale,polarCycle,
      seasonalForcing:hypothesis!=='H1'&&seasonalForcing,h0Physics:hypothesis==='H0'?h0Physics:null},
   results};
}
