// Q-03E — shadow experiment, NOT imported by world.js. Equal-area connected patches.
// Local extensive variables are divided by the common patch area during integration;
// totals() restores kg and J. No previous world stock is appropriated or multiplied.
export const DAY_S=86400, MY_DAYS=686.98, MY_S=MY_DAYS*DAY_S;
const TM=273.16, PT=611.657, RV=461.5, LF=334000, LS=2834000,
  CI=2000, CL=4180, CV=1850, CS=800, G=3.71, EPS_SIGMA=.95*5.670374419e-8;
const SOLAR=586.2*.75/4, TAU=2*Math.PI;
const number=(k,x,lo=0,hi=Infinity)=>{if(!Number.isFinite(x)||x<lo||x>hi)throw new RangeError(k);return x;};
const skinG=[.030,.055,.12], rockC=[220000,174000,150000], elevations=[30,12,0];
const initialK=[218,216,205], names=['fracture','lens','cold-trap'];
// A pair of adjacent slope aspects can have different amplitudes/seasonal phases.
// These unmeasured absorbed-flux factors are hypotheses, not a local meteorological record.
const swFactor=[1,.98,.89], amp=[.24,.30,-.31];
const hs=[.10,.06,.12], retention=[1.5,1.0,Infinity];

// Clausius-Clapeyron with constant latent heat: an approximation, not the IAPWS EOS.
export function saturatedVaporKgM3(T){
  number('temperature outside toy vapor law',T,120,400);
  return PT*Math.exp(((T<=TM?LS:LS-LF)/RV)*(1/TM-1/T))/(RV*T);
}
const UVT=LS-RV*TM, hV=t=>LS+CV*(t-TM), uV=t=>hV(t)-RV*t, hL=t=>LF+CL*(t-TM);
function specificE(m,t,cap,v,isLiquid){return cap*(t-TM)+(m-v)*(isLiquid?hL(t):CI*(t-TM))+v*uV(t);}

// Rigid pore gas/condensed water + matrix inversion, from combined internal energy.
// The saturation mass is bounded by the actual finite inventory. Partial melting is
// resolved on the plateau; unsaturated vapour below the triple point is allowed.
export function phaseAt(m,H,cap,volume,pDryAt220=900){
  number('water kg/m2',m);number('enthalpy',H,-Infinity);number('matrix heat capacity',cap,1);number('pore volume',volume,1e-12);number('dry-gas reference',pDryAt220);
  const vt=Math.min(m,volume*PT/(RV*TM)), bottom=vt*UVT, top=bottom+(m-vt)*LF;
  let t,v,l;
  if(H>=bottom&&H<=top){t=TM;v=vt;l=Math.min(m-vt,(H-bottom)/LF);}
  else {
    const melted=H>top, cp=melted?CL:CI, l0=melted?LF:0;
    // All-vapour branch is analytic (also covers the dry-cell control).
    t=TM+(H-m*UVT)/(cap+m*(CV-RV));
    if(t>=120&&t<=400&&m<=volume*saturatedVaporKgM3(t)){v=m;l=0;}
    else {
      let a=melted?TM:120, b=melted?400:TM;
      t=Math.max(a,Math.min(b,TM+(H-m*l0)/(cap+m*cp)));
      let ok=false;
      for(let it=0;it<36;it++){
        const sat=volume*saturatedVaporKgM3(t); v=Math.min(m,sat);
        const err=specificE(m,t,cap,v,melted)-H;
        if(Math.abs(err)<1e-5){ok=true;break;}
        if(err>0)b=t;else a=t;
        const dv=sat<m?sat*((melted?LS-LF:LS)/(RV*t*t)-1/t):0;
        const deriv=cap+(m-v)*cp+v*(CV-RV)+dv*(uV(t)-(l0+cp*(t-TM)));
        const n=t-err/deriv; t=n>a&&n<b?n:(a+b)/2;
      }
      if(!ok)throw new RangeError('enthalpy outside calibrated temperature range or no convergence');
      l=melted?m-v:0;
    }
  }
  const vaporPa=v*RV*t/volume;
  return {K:t,ice:Math.max(0,m-v-l),liquid:l,vapor:v,vaporPa,pressurePa:pDryAt220*t/220+vaporPa};
}
function startH(m,t,cap,vol){const v=Math.min(m,vol*saturatedVaporKgM3(t));return specificE(m,t,cap,v,t>TM);}

// Thin massless skin: absorbed shortwave = outgoing longwave + heat to the pore patch.
// 3 Newton corrections from radiative equilibrium, then use surface/column flux
// (rather than subtracting two large nearly equal cumulative radiation totals).
function boundary(absorbed,g,T){
  let t=Math.sqrt(Math.sqrt(absorbed/EPS_SIGMA));
  for(let n=0;n<3;n++){const b=EPS_SIGMA*t*t*t;t-=(b*t+g*(t-T)-absorbed)/(4*b+g);}
  return g*(t-T);
}

export function createHydrothermal(options={}){
  const {mode='H2',areaM2=1e6,fluxWm2=5,stockJm2=5e7,initialWater=[10,4,0],
    sedimentKgM2=.02,loadKgPerKg=.001,seasonScale=1,seasonStartTurns=0,crackScale=1,rockReferenceK=220,thermalMassScale=1,roofLeakScale=1,
    vaporScale=1,liquidScale=1,headspaceScale=1,dryPaAt220=900,confinementPa=10000}=options;
  if(!['H0','H1','H2'].includes(mode))throw new RangeError('mode');
  if(!Array.isArray(initialWater)||initialWater.length!==3)throw new RangeError('three zones');
  for(const [k,v,lo,hi] of [['area',areaM2,1e-8,1e12],['flux',fluxWm2,0,5],['stock',stockJm2,0,6.72e9],
    ['season scale',seasonScale,0,1.5],['starting season (turns)',seasonStartTurns,0,1],['crack scale',crackScale,0,3],['vapour scale',vaporScale,0,3],['liquid scale',liquidScale,0,3],
    ['volume scale',headspaceScale,.01,1e6],['dry pressure',dryPaAt220,0,1e5],['sediment stock',sedimentKgM2,0,10],['loading',loadKgPerKg,0,.1],['absolute pressure ceiling',confinementPa,1,1e9],['pre-impact rock reference',rockReferenceK,200,285],['matrix mass factor',thermalMassScale,.25,8],['roof conductance factor',roofLeakScale,.25,4]])number(k,v,lo,hi);
  const open=mode==='H2'?crackScale:0, available=mode!=='H0'?stockJm2:0;
  // 100 K usable rock temperature drop; q is also limited by downhill heat transfer.
  // No basal refill. Stock/100 is the finite rock areal heat capacity.
  const cells=initialWater.map((raw,i)=>{const m=number('water per cell',raw,0,5000), grains=i===0?sedimentKgM2:0;
    const vol=hs[i]*headspaceScale, H=startH(m,initialK[i],rockC[i]*thermalMassScale+CS*grains,vol);
    return {id:names[i],m,H,grains,vol,p:phaseAt(m,H,rockC[i]*thermalMassScale+CS*grains,vol,dryPaAt220)};});
  const q={t:0,remaining:available,burnout:available===0?0:null,bedJm2:0,skyInJm2:0,skyOutJm2:0,
    swJm2:0,lwJm2:0,rockUsedJm2:0,fallJm2:0,sedimentMoved:0,liquidPass:[0,0],vaporForward:[0,0],vaporReverse:[0,0],
    liquidSeconds:[0,0,0],wetWindows:[0,0,0],wetNow:[false,false,false],firstWetS:[null,null,null],maxLiquid:[0,0,0],maxPorePa:Math.max(...cells.map(c=>c.p.pressurePa)),maxT:cells.map(c=>c.p.K),pressureOutS:cells.some(c=>c.p.pressurePa>confinementPa)?0:null};
  function inventory(){let water=0,grain=0,e=q.remaining;for(let i=0;i<3;i++){const c=cells[i];water+=c.m;grain+=c.grains;e+=c.H+(c.m+c.grains)*G*elevations[i];}return {water,grain,e};}
  const orig=inventory();
  function step(dt){
    number('step seconds (<= 1 Earth day)',dt,1e-9,DAY_S+1e-5);
    const cos=Math.cos(TAU*((q.t+dt/2)%MY_S)/MY_S + TAU*seasonStartTurns), p=cells.map(c=>c.p);
    for(let i=0;i<3;i++){
      const sw=SOLAR*swFactor[i]*(1+amp[i]*seasonScale*cos), b=boundary(sw,skinG[i]*roofLeakScale,p[i].K), e=b*dt;
      cells[i].H+=e;q.bedJm2+=e;if(e>0)q.skyInJm2+=e;else q.skyOutJm2-=e;
      q.swJm2+=sw*dt;q.lwJm2+=(sw-b)*dt;
    }
    for(let i=0;i<2;i++){const ej=[.007,.010][i]*(p[i].K-p[i+1].K)*dt;cells[i].H-=ej;cells[i+1].H+=ej;}
    if(q.remaining>0){const tRock=rockReferenceK+100*q.remaining/available, power=Math.min(fluxWm2,Math.max(0,tRock-p[0].K)*.40), e=Math.min(q.remaining,power*dt);
      if(e===q.remaining&&power>0)q.burnout=q.t+e/power;
      q.remaining-=e;q.rockUsedJm2+=e;cells[0].H+=e;
    }
    if(open>0){
      const demand=[0,0,0], req=[], rate=1.5e-7*open*vaporScale; // effective exchange m3/(m2 s).
      for(let i=0;i<2;i++){
        const j=i+1, vi=cells[i].vol,vj=cells[j].vol;
        // Effective vapour concentration in a common height datum; gravity correction
        // is <0.001 here. If BOTH walls have sufficient condensate their vapour is
        // saturation-buffered, not an isolated pair of freely diluting gases.
        const b=Math.exp(G*(elevations[i]-elevations[j])/(RV*(p[i].K+p[j].K)*.5));
        const k=b/vi+1/vj,gradient=b*p[i].vapor/vi-p[j].vapor/vj,trial=gradient*rate*dt;
        const buffered=Math.min(p[i].ice+p[i].liquid,p[j].ice+p[j].liquid)>Math.abs(trial);
        const d=buffered?trial:gradient*(-Math.expm1(-rate*k*dt))/k;
        const from=d>=0?i:j,to=d>=0?j:i;demand[from]+=Math.abs(d);req.push([from,to,Math.abs(d),i]);
      }
      const advect=(a,b,m,h)=>{cells[a].m-=m;cells[b].m+=m;cells[a].H-=m*h;cells[b].H+=m*(h+G*(elevations[a]-elevations[b]));};
      for(const [a,b,w,edge] of req){const m=w*Math.min(1,demand[a]>0?p[a].vapor/demand[a]:1);
        advect(a,b,m,hV(p[a].K));(a<b?q.vaporForward:q.vaporReverse)[edge]+=m;}
      for(let i=0;i<2;i++){
        const m=Math.max(0,p[i].liquid-retention[i])*(-Math.expm1(-open*liquidScale*dt/(3*DAY_S)));
        if(m<=0)continue;advect(i,i+1,m,hL(p[i].K));q.liquidPass[i]+=m;q.fallJm2+=m*G*(elevations[i]-elevations[i+1]);
        // Optional finite, already loose inert grains. A settling trap, not chemistry:
        // source only; deposition in the next patch, no reverse entrainment in this closure.
        if(i===0){const s=Math.min(cells[0].grains,loadKgPerKg*m), h=CS*(p[0].K-TM);
          cells[0].grains-=s;cells[1].grains+=s;cells[0].H-=s*h;cells[1].H+=s*(h+G*(elevations[0]-elevations[1]));q.sedimentMoved+=s;}
      }
    }
    q.t+=dt;
    for(let i=0;i<3;i++){const c=cells[i];if(c.m<0&&c.m>-1e-14)c.m=0;
      c.p=phaseAt(c.m,c.H,rockC[i]*thermalMassScale+CS*c.grains,c.vol,dryPaAt220);
      const n=c.p, wet=n.liquid>=.001; // operational survey floor, not a phase-law threshold.
      if(wet!==q.wetNow[i]){if(wet){q.wetWindows[i]++;if(q.firstWetS[i]===null)q.firstWetS[i]=q.t;}}
      if(wet)q.liquidSeconds[i]+=dt;q.wetNow[i]=wet;
      q.maxLiquid[i]=Math.max(q.maxLiquid[i],n.liquid);q.maxT[i]=Math.max(q.maxT[i],n.K);q.maxPorePa=Math.max(q.maxPorePa,n.pressurePa);
      if(q.pressureOutS===null&&n.pressurePa>confinementPa)q.pressureOutS=q.t;
    }
  }
  function advanceTo(t,stepSeconds=null){number('end time',t,q.t);if(stepSeconds!==null)number('fixed maximum step',stepSeconds,1e-6,DAY_S);
    while(q.t<t){const left=t-q.t;if(left<1e-6){q.t=t;break;}const dt=stepSeconds??((q.remaining>0&&fluxWm2>0)||cells.some(c=>c.p.liquid>0)?900:10800);step(Math.min(dt,left));}return totals();}
  function totals(){const now=inventory(), A=areaM2, mul=a=>a.map(x=>x*A);
    return {timeS:q.t,mode,footprintPerCellM2:A,phase:cells.map(c=>({id:c.id,K:c.p.K,pressurePa:c.p.pressurePa,vaporPa:c.p.vaporPa,
      iceKg:c.p.ice*A,liquidKg:c.p.liquid*A,vaporKg:c.p.vapor*A,waterKg:c.m*A,grainsKg:c.grains*A})),
      initialWaterKg:orig.water*A,waterKg:now.water*A,massResidualKg:(now.water-orig.water)*A,grainResidualKg:(now.grain-orig.grain)*A,
      initialRockJ:available*A,unusedRockJ:q.remaining*A,releasedRockJ:q.rockUsedJm2*A,rockExhaustedAtS:q.burnout,
      boundaryNetJ:q.bedJm2*A,boundaryGainJ:q.skyInJm2*A,boundaryLossJ:q.skyOutJm2*A,solarAbsorbedJ:q.swJm2*A,thermalRadiatedJ:q.lwJm2*A,
      energyResidualJ:(now.e-orig.e-q.bedJm2)*A,downhillLiquidDissipationJ:q.fallJm2*A,
      downhillLiquidKg:mul(q.liquidPass),vaporForwardKg:mul(q.vaporForward),vaporReverseKg:mul(q.vaporReverse),settledGrainsKg:q.sedimentMoved*A,
      wetEarthDays:q.liquidSeconds.map(x=>x/DAY_S),firstWetDays:q.firstWetS.map(x=>x===null?null:x/DAY_S),wetWindows:[...q.wetWindows],
      peakLiquidKg:mul(q.maxLiquid),peakK:[...q.maxT],peakPorePa:q.maxPorePa,assumedConfinementPa:confinementPa,outsideConfinementAtS:q.pressureOutS,pressureStatus:q.pressureOutS===null?'within-assumed-seal':'outside-assumed-seal-not-a-forecast',scope:'isolated-local-counterfactual'};}
  return {advanceTo,totals};
}

/** Full read-only experiment: absolute clocks and paired same-season windows. No wall clock. */
export function runLongCycleStudy({long=true}={}){
  const cases=[['H0',0],['H1',5],['H2',0],...([.05,.5,1,5].map(x=>['H2',x]))];
  const sweep=cases.map(([mode,fluxWm2])=>{
    const o={mode,fluxWm2,...(fluxWm2===0?{stockJm2:0}:{})}, probe=createHydrothermal(o), burn=probe.advanceTo(18*MY_S).rockExhaustedAtS;
    if(burn===null)throw new Error('incomplete source accounting');
    const h=createHydrothermal(o), atCut=h.advanceTo(burn), after3=h.advanceTo(burn+3*MY_S);
    const differential=(end,start)=>({vaporToTrapKg:end.vaporForwardKg[1]-start.vaporForwardKg[1],vaporBackKg:end.vaporReverseKg[1]-start.vaporReverseKg[1],
      sourceWetDays:end.wetEarthDays[0]-start.wetEarthDays[0],flowKg:end.downhillLiquidKg[0]-start.downhillLiquidKg[0]});
    const summary=r=>({timeMY:r.timeS/MY_S,iceKg:r.phase.map(p=>p.iceKg),liquidKg:r.phase.map(p=>p.liquidKg),waterKg:r.phase.map(p=>p.waterKg),
       firstWetEarthDays:r.firstWetDays,peakK:r.peakK.map(t=>+t.toFixed(3)),
       peakPorePa:r.peakPorePa,wetDays:r.wetEarthDays[0],liquidWindows:r.wetWindows,liquidFlowKg:r.downhillLiquidKg,settledKg:r.settledGrainsKg,residuals:[r.massResidualKg,r.energyResidualJ],
       remainingJ:r.unusedRockJ,confinementViolation:r.outsideConfinementAtS!==null});
    const horizons={},earthHorizons={};
    if(long)for(const [unit,y] of [['E',100],['M',100],['E',1000],['M',1000]]){
      const t=y*(unit==='E'?365.25*DAY_S:MY_S),a=h.advanceTo(t-MY_S),b=h.advanceTo(t);
      (unit==='E'?earthHorizons:horizons)[y]={...summary(b),lastMY:differential(b,a)};}
    return {mode,fluxWm2,burnoutDay:burn/DAY_S,after3:summary(after3),postCut3MY:differential(after3,atCut),horizons,earthHorizons};
  });
  const steps=[1440,720,360,60,15,5].map(minutes=>{const r=createHydrothermal().advanceTo(600*DAY_S,minutes*60);
    return {minutes,burnoutDay:r.rockExhaustedAtS===null?null:r.rockExhaustedAtS/DAY_S,firstWetDay:r.firstWetDays[0],daysWet:r.wetEarthDays[0],flowKg:r.downhillLiquidKg[0],
      peakK:r.peakK[0],residualJ:r.energyResidualJ};});
  const controls=[['dry',{initialWater:[0,0,0]}],['closed',{crackScale:0}],['source off',{stockJm2:0}],['constant sun',{seasonScale:0}],
    ['start a quarter-orbit later',{seasonStartTurns:.25}],['start half an orbit later',{seasonStartTurns:.5}],['start three quarters later',{seasonStartTurns:.75}],
    ['weak crack',{crackScale:.25}],['no vapour exchange',{vaporScale:0}],['no flow',{liquidScale:0}],['no heating path, finite stock',{fluxWm2:0}],['twice matrix inertia',{thermalMassScale:2}],['fourfold roof leakage',{roofLeakScale:4}],['preheated donor sensitivity',{rockReferenceK:285}],['low stock',{initialWater:[1,0,0]}],
    ['more ice',{initialWater:[50,4,0]}],['thick ice',{initialWater:[458.5,4,0]}],['leaky lid unsupported',{confinementPa:1500}],['no sediment',{sedimentKgM2:0}]
  ].map(([label,p])=>{const h=createHydrothermal(p), before=h.advanceTo(3*MY_S),r=h.advanceTo(4*MY_S);return {case:label,daysWet:r.wetEarthDays[0],
    flowKg:r.downhillLiquidKg,settledKg:r.settledGrainsKg,iceKg:r.phase.map(p=>p.iceKg),lastYearBackKg:r.vaporReverseKg[1]-before.vaporReverseKg[1],
    unusedRockJ:r.unusedRockJ,firstWetEarthDays:r.firstWetDays,beyondPressureAtDay:r.outsideConfinementAtS===null?null:r.outsideConfinementAtS/DAY_S,
    pressureStatus:r.pressureStatus,err:[r.massResidualKg,r.energyResidualJ]};});
  // Change ONLY direct heat: the unheated control has the same open fracture, ice,
  // sun and recorded times. Never compare the three-years-after-burn snapshots
  // between cases: source exhaustion differs and hence the seasonal phase differs.
  const hot=sweep.find(s=>s.mode==='H2'&&s.fluxWm2===5), cold=sweep.find(s=>s.mode==='H2'&&s.fluxWm2===0);
  const paired=long?['earthHorizons','horizons'].flatMap(key=>[100,1000].map(year=>{
    const h=hot[key][year],c=cold[key][year];
    return {years:year,unit:key==='horizons'?'Mars year (686.98 Earth days)':'Julian year (365.25 Earth days)',timeMY:h.timeMY,
      heatedLensIceKg:h.iceKg[1],unheatedLensIceKg:c.iceKg[1],deltaLensIceKg:h.iceKg[1]-c.iceKg[1],
      heatedTrapIceKg:h.iceKg[2],unheatedTrapIceKg:c.iceKg[2],deltaTrapIceKg:h.iceKg[2]-c.iceKg[2],
      deltaWaterKgByCell:h.waterKg.map((kg,i)=>kg-c.waterKg[i]),lastMYHeated:h.lastMY,lastMYUnheated:c.lastMY};
  })):[];
  return {study:'Q-03E | shadow only; day = 86400 s; MY = 686.98 Earth days',sweep,steps,controls,paired};
}
if(typeof process!=='undefined'&&process.argv?.[1]&&import.meta.url===(await import('node:url')).pathToFileURL(process.argv[1]).href){
  console.log(JSON.stringify(runLongCycleStudy({long:!process.argv.includes('--quick')}),null,2));
}
