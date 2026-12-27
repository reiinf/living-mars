// M-02: isolated non-canonical two-column experiment. Never reads or writes a world snapshot.
// SI (per one square metre of each local compartment), time in model Earth days.
const D=86400, TM=273.15, LF=333500, CI=2050, CW=4180, LV=2500000, EM=.96*5.670374419e-8;
export const COUPLED_CLOCK=Object.freeze({solDays:1.027491, marsYearDays:686.98, earthYearDays:365.25, liveRate:7});
const SOL=COUPLED_CLOCK.solDays, MY=COUPLED_CLOCK.marsYearDays, Y=COUPLED_CLOCK.earthYearDays;
export const COUPLED_DEFAULTS=Object.freeze({case:'H2', waterKg:10, rockMol:.6, gasMol:.8, heatJ:26e6, heatFluxW:4,
  hydraulicMPerDay:.00015, // Darcy effective conductivity; gravity head 0..2 m, 1 m path
  transmission:.75, seasonalAmplitude:.16, iceAlbedoRise:.16, leakKgPerWetDay:0,
  reactionMolPerWetDay:.00002, initialHeadM:.8, sunScale:1, iceLeakAt250K:0, cementSealsOutlet:0, stepsPerSol:24, albedo:.22});
const STRATA=['H0','H1','H2','H3'];
function options(input){const p={...COUPLED_DEFAULTS,...input};if(!STRATA.includes(p.case))throw new RangeError('case');
  for(const [k,v] of Object.entries(p)){if(k!=='case'&&(!Number.isFinite(v)||v<0))throw new RangeError(k);}
  if(p.stepsPerSol<4||p.stepsPerSol>300||!Number.isInteger(p.stepsPerSol))throw new RangeError('stepsPerSol');
  for(const k of ['transmission','seasonalAmplitude','albedo','iceAlbedoRise'])if(p[k]>1)throw new RangeError(k);
  if(![0,1].includes(p.cementSealsOutlet)||p.sunScale>1)throw new RangeError('optical boundary');
  if(p.albedo+p.iceAlbedoRise>1)throw new RangeError('albedo');return p;}
function part(m,e,c){const melt=m*LF;return e<0?[TM+e/(c+CI*m),0]:e<=melt?[TM,e/LF]:[TM+(e-melt)/(c+CW*m),m];}
// x = E_new + dt [epsilon*sigma*T_new^4 + h*(T_new-Tref)] or without radiation for cell A.
// Phase plateau checked exactly; the monotone dry/wet branch is solved with Newton. The
// returned E is reconstructed from T; independent flux integration exposes solver residuals.
function stepE(m,e,c,dt,absorbed,h,ref,em){const r=e+dt*(absorbed+h*ref),edge=dt*(h*TM+em*TM**4),latent=m*LF;
  if(r>=edge && r<=edge+latent)return r-edge;
  const warm=r>edge+latent, cp=c+m*(warm?CW:CI), offset=warm?latent:0;
  if(!em)return (r-offset-dt*h*TM)/(1+dt*h/cp)+offset;
  let t=TM+(r-edge-offset)/(cp+dt*(h+4*em*TM**3));
  for(let n=0;n<4;n++){const q=t*t,err=cp*(t-TM)+offset+dt*(h*t+em*q*q)-r;t-=err/(cp+dt*(h+4*em*q*t));}
  return cp*(t-TM)+offset;}
const primitive=x=>{const n=Math.floor(x),u=x-n;return n/Math.PI+(u<.5?(1-Math.cos(2*Math.PI*u))/(2*Math.PI):1/Math.PI);};
// Closed local headspace. Equalised partial pressure, not ambient pressure, sets the flux.
// The two gas parcels are isothermal; the energy ledger here is for the thermal columns,
// with a lumped effective reaction heat. No planetary gas budget or atmospheric forcing.
function meter(){return{meltKg:0,freezeKg:0,wetDays:0,wetSols:0,flowKg:0,carbonateMol:0,maxLiquidKg:0,peakK:0,heaterJ:0,sunJ:0};}
const copy=s=>({...s});
export function coupledWallDays(modelDays){if(!Number.isFinite(modelDays)||modelDays<0)throw new RangeError('modelDays');return modelDays/7;}
export function runCoupled(input={},recordDays=null){const p=options(input),open=p.case==='H2'||p.case==='H3',hit=p.case!=='H0',feedback=p.case==='H3';
  const pulse=hit&&p.heatFluxW>0?p.heatJ/(p.heatFluxW*D):0;
  const schedule=[...new Set((recordDays??[pulse,pulse+MY,pulse+2*MY,pulse+3*MY,100*Y,100*MY,1000*Y,1000*MY]).concat(0))].sort((a,b)=>a-b);
  if(schedule.some(t=>!Number.isFinite(t)||t<0))throw new RangeError('recordDays');
  // The deterministic origin and all registered inputs travel with archive frames. Comparing
  // a different branch (or a different integration grid) is not an interval of this planet.
  const comparable={...p,case:feedback&&p.iceAlbedoRise===0?'H2':p.case,iceAlbedoRise:feedback?p.iceAlbedoRise:0};
  const experimentKey=JSON.stringify(['M-02/two-column/v2',...Object.keys(COUPLED_DEFAULTS).map(k=>comparable[k])]);
  const ca=60000,cb=56000, baseA=220, ga=.035, gb=.45, air=220, sky=28, rho=1000, porosity=.2;
  const reactionHeat=87000, rock0=p.rockMol, gas0=p.gasMol, receivedInitial=0;
  let a=p.waterKg,b=receivedInitial,ea=(ca+CI*a)*(baseA-TM),eb=(cb+CI*b)*(baseA-TM),initE=ea+eb,
      hot=hit?p.heatJ:0,heater=0,evaporated=0,sublimed=0, gasA=gas0,gasB=0,product=0,rock=rock0,lossWater=0,
      sun=0,inIR=0,outIR=0,ground=0,csun=0,cinIR=0,coutIR=0,cground=0,rxHeat=0,escapedEnthalpy=0,energyComp=0,energyCheck=0,firstFlow=null,firstWet=null,firstMineral=null,
      firstRefreeze=null,firstHalfRock=null,firstSealed=null,t=0,lastWetSol=-1,everWet=false;
  const all=meter(),frames=[],dtSol=SOL/p.stepsPerSol;
  // Extrema of the same piecewise-linear mass/enthalpy path used by every observation.
  // T is monotone within each phase branch; max liquid may lie at a fusion boundary
  // inside the interval if total water and enthalpy move in opposite directions.
  const blend=(a,b,u)=>u===0?a:u===1?b:a+(b-a)*u;
  const extrema=(m0,e0,m1,e1,u0=0,u1=1)=>{
    const ma=blend(m0,m1,u0),ea=blend(e0,e1,u0),mb=blend(m0,m1,u1),eb=blend(e0,e1,u1);
    const [t0,l0]=part(ma,ea,cb),[t1,l1]=part(mb,eb,cb);
    const d0=e0-LF*m0,d1=e1-LF*m1;
    const crossing=(d0<0&&d1>0)||(d0>0&&d1<0);
    const u=crossing?d0/(d0-d1):-1;
    // The crossing uses the ORIGINAL canonical endpoints, not separately rounded
    // endpoints of each requested interval, so a previously counted peak never shifts.
    const tip=u>=u0&&u<=u1?blend(m0,m1,u):0;
    return {peakK:Math.max(t0,t1),maxLiquidKg:Math.max(l0,l1,tip)};
  };
  const extent=(left,right,from,to)=>extrema(left.waterReceiverKg,left.enthalpyB,right.waterReceiverKg,right.enthalpyB,
    (from-left.days)/(right.days-left.days),(to-left.days)/(right.days-left.days));
  const peaks=(target,segment)=>{target.peakK=Math.max(target.peakK,segment.peakK);
    target.maxLiquidKg=Math.max(target.maxLiquidKg,segment.maxLiquidKg);};
  all.peakK=part(b,eb,cb)[0];
  let windowPeak={peakK:all.peakK,maxLiquidKg:0};
  const snap=()=>{const [tempA,liqA]=part(a,ea,ca),[tempB,liqB]=part(b,eb,cb);
    const energyChanges=ea+eb-initE,altNet=heater+sun+inIR-outIR+ground+rxHeat-escapedEnthalpy;
    return {experimentKey,days:t,readout:{kind:'canonical-node',bracketDays:[t,t]},enthalpyA:ea,enthalpyB:eb,tempA,tempB,waterSourceKg:a,waterReceiverKg:b,liquidA:liqA,liquidB:liqB,waterColdTrapKg:lossWater,evaporatedKg:evaporated,sublimedKg:sublimed,
      sourceHeatRemainingJ:hot,rockMol:rock,gasSourceMol:gasA,gasReceiverMol:gasB,carbonateMol:product,silicaMol:product,
      // 30% of calcite product in illustrative pre-existing 3 cm3 narrow side channel, molar volume 36.9 cm3/mol;
      // the rest and SiO2 lie in a larger reaction compartment. Local cement need not fill the donor's full void.
      sidePoreFilled:Math.min(1,.3*36.9*product/3),
      balances:{waterKg:a+b+lossWater-p.waterKg,Cmol:gasA+gasB+product-gas0,CaMol:rock+product-rock0,
        SiMol:rock+product-rock0,Omol:3*rock+2*(gasA+gasB)+5*product-(3*rock0+2*gas0),
        energyResidualJ:energyChanges-energyCheck,grossFluxResidualJ:energyChanges-altNet,
        heaterResidualJ:hot+heater-(hit?p.heatJ:0),heatJ:heater,solarJ:sun,skyIRJ:inIR,outIRJ:outIR,groundJ:ground,
        chemistryJ:rxHeat,escapedEnthalpyJ:escapedEnthalpy,thermalDeltaJ:energyChanges},all:copy(all)};};
  // Every recorded time is a read of one canonical integration. A fractional readout
  // distributes the step-integrated totals linearly between its two adjacent nodes;
  // it is not a separately solved, competing partial trajectory. Wet-sol counts and
  // first-event times are completed-node samples, not fractional counts or exact onset times.
  const at=(left,right,day)=>{
    if(day===right.days)return right;
    const u=(day-left.days)/(right.days-left.days);
    const frame={experimentKey,days:day,readout:{kind:'interpolated-step',bracketDays:[left.days,right.days]}};
    for(const k of Object.keys(left))if(typeof left[k]==='number'&&k!=='days')frame[k]=blend(left[k],right[k],u);
    for(const k of ['balances','all']){
      frame[k]={};
      for(const field of Object.keys(left[k]))frame[k][field]=blend(left[k][field],right[k][field],u);
    }
    [frame.tempA,frame.liquidA]=part(frame.waterSourceKg,frame.enthalpyA,ca);
    [frame.tempB,frame.liquidB]=part(frame.waterReceiverKg,frame.enthalpyB,cb);
    frame.sidePoreFilled=Math.min(1,.3*36.9*frame.carbonateMol/3);
    frame.all.wetSols=left.all.wetSols;
    frame.all.peakK=left.all.peakK;frame.all.maxLiquidKg=left.all.maxLiquidKg;
    peaks(frame.all,extent(left,right,left.days,day));
    return frame;
  };
  const observe=(frame)=>{
    const previous=frames.at(-1),stats={...windowPeak};
    for(const k of Object.keys(all))if(k!=='peakK'&&k!=='maxLiquidKg')stats[k]=previous?frame.all[k]-previous.all[k]:frame.all[k];
    frame.window=stats;frames.push(frame);
    windowPeak={peakK:frame.tempB,maxLiquidKg:frame.liquidB};
  };
  observe(snap());let nextRecord=1;
  while(nextRecord<schedule.length){const i=Math.floor((t+1e-8)/dtSol), next=(i+1)*dtSol;
      const boundary=Math.min(next,pulse>t+1e-8?pulse:Infinity);
      const hasRead=schedule[nextRecord]<=boundary, left=hasRead?snap():null,oldB=b,oldEb=eb;
      const dd=boundary-t,dt=D*dd,mid=t+.5*dd;
      if(dd<=0)throw Error('clock stall');const season=Math.cos(2*Math.PI*mid/MY), dayrate=(primitive((t+dd)/SOL)-primitive(t/SOL))*SOL/dd;
      const oldL=part(b,eb,cb)[1],oldIce=b-oldL;
      const localAlbedo=p.albedo+(feedback?p.iceAlbedoRise*oldIce/(oldIce+.5):0);
      // These are boundary assumptions for this site, not a reconstruction of current or ancient Martian climate.
      const sw=586*p.sunScale*p.transmission*(1+p.seasonalAmplitude*season)*dayrate*(1-localAlbedo);
      const use=hit?Math.min(hot,p.heatFluxW*dt):0;hot-=use;heater+=use;
      const ma=stepE(a,ea,ca,dt/2,use/dt,ga,baseA,0),mb=stepE(b,eb,cb,dt/2,sw+sky,gb,air,EM);
      const tam=part(a,ma,ca)[0],tbm=part(b,mb,cb)[0];
      ea=2*ma-ea;eb=2*mb-eb;
      const [ta,la]=part(a,ea,ca),lb=part(b,eb,cb)[1];
      const g=dt*(ga*(baseA-tam)+gb*(air-tbm)), outgoing=dt*EM*tbm**4;
      let net=use+dt*(sw+sky)-outgoing+g;
      // Centuries of day/night fluxes are orders of magnitude larger than the stored heat.
      // Independently compensate the four large gross meters as well as the net thermal ledger.
      const ys=sw*dt-csun,ns=sun+ys;csun=(ns-sun)-ys;sun=ns;
      const yi=sky*dt-cinIR,ni=inIR+yi;cinIR=(ni-inIR)-yi;inIR=ni;
      const yo=outgoing-coutIR,no=outIR+yo;coutIR=(no-outIR)-yo;outIR=no;
      const yg=g-cground,ng=ground+yg;cground=(ng-ground)-yg;ground=ng;
      // Darcy upper bound; residual head from local water depths, never borrow frozen water.
      const head=Math.max(0,p.initialHeadM+(la-lb)/(rho*porosity));
      const f=open?Math.min(la,dd*p.hydraulicMPerDay*rho*head):0;
      if(f>0){const adv=f*(LF+CW*Math.max(0,ta-TM));a-=f;b+=f;ea-=adv;eb+=adv;if(firstFlow===null)firstFlow=t+dd;}
      if(hit){const eq=gasA-(gasA+gasB)/3; // VA=.12 m3, VB=.24 m3, conductance timescale 60 Earth days
        const transfer=eq*(-Math.expm1(-dd/60));gasA-=transfer;gasB+=transfer;}
      const lB=part(b,eb,cb)[1],wet=lB>1e-6;
      // CaSiO3 + CO2 -> CaCO3 + SiO2. Water is medium, not a consumed reactant for this net reaction.
      const r=wet?Math.min(rock,gasB,dd*p.reactionMolPerWetDay*lB/(lB+.2)*rock/(rock+.1)*gasB/(gasB+.03)):0;
      if(r){gasB-=r;rock-=r;product+=r;const qr=reactionHeat*r;eb+=qr;net+=qr;rxHeat+=qr;if(firstMineral===null)firstMineral=t+dd;}
      if(firstHalfRock===null&&rock0>0&&product>=rock0/2)firstHalfRock=t+dd;
      if(firstSealed===null&&.3*36.9*product>=3)firstSealed=t+dd; // geometry diagnostic only, never forces a water event
      // Optional uncondensed export from wet surface to a distant cold trap. Bounded by liquid and sensible+latent
      // energy above the all-ice fusion datum. No replacement water; exports stay counted, no return path here.
      const [te,le]=part(b,eb,cb),specific=LF+CW*Math.max(0,te-TM)+LV;
      // A cylindrical side conduit of fixed length: remaining cross-section is proportional to remaining void.
      // Test its *causal* effect separately from the geometry diagnostic, including the no-seal counterfactual.
      const aperture=p.cementSealsOutlet?Math.max(0,1-.3*36.9*product/3):1;
      const loss=Math.min(le,aperture*p.leakKgPerWetDay*dd*le/(le+.2),Math.max(0,eb)/specific);
      if(loss){const q=loss*specific;b-=loss;eb-=q;lossWater+=loss;evaporated+=loss;escapedEnthalpy+=q;net-=q;}
      // Optional cold-season escape from ice through the same lid: ideal saturation scaling vs 250 K.
      // Closed receiver (reference) has zero leakage, not a claim that exposed ice is stable.
      if(p.iceLeakAt250K>0&&aperture>0){const [ti,li]=part(b,eb,cb),ice=b-li;
        if(ice>0){const tf=Math.min(ti,TM),refH=LF+LV+1850*(tf-TM),floor=150;
          const amount=Math.max(0,Math.min(ice,aperture*dd*p.iceLeakAt250K*Math.exp((LF+LV)/461.5*(1/250-1/tf))*ice/(ice+.2),
            (eb-(cb+b*CI)*(floor-TM))/(refH-CI*(floor-TM))));
          if(amount){const q=amount*refH;b-=amount;eb-=q;lossWater+=amount;sublimed+=amount;escapedEnthalpy+=q;net-=q;}
        }}
      // Independent, compensated cumulative heat rather than subtracting two centuries of large gross flux counters.
      const y=net-energyComp,tt=energyCheck+y;energyComp=(tt-energyCheck)-y;energyCheck=tt;
      const endL=part(b,eb,cb)[1],thermalDelta=lb-oldL;
      if(wet&&!everWet){firstWet=t+dd;everWet=true;} if(everWet&&firstRefreeze===null&&endL<=1e-6&&!wet)firstRefreeze=t+dd;
      const sol=Math.floor(mid/SOL),newWetSol=wet&&sol!==lastWetSol;if(wet)lastWetSol=sol;
      all.meltKg+=Math.max(0,thermalDelta);all.freezeKg+=Math.max(0,-thermalDelta);all.wetDays+=wet?dd:0;
      all.wetSols+=newWetSol?1:0;all.flowKg+=f;all.carbonateMol+=r;
      all.sunJ=sun;all.heaterJ=heater;
      peaks(all,extrema(oldB,oldEb,b,eb));t=boundary;
      if(hasRead){
        const right=snap();let from=left;
        while(nextRecord<schedule.length&&schedule[nextRecord]<=boundary){
          const frame=at(left,right,schedule[nextRecord++]);
          peaks(windowPeak,extent(left,right,from.days,frame.days));
          observe(frame);from=frame;
        }
        peaks(windowPeak,extent(left,right,from.days,right.days));
      }else peaks(windowPeak,extrema(oldB,oldEb,b,eb));
  }
  // The integrator may finish the one step bracketing the last readout. Never report
  // an event observed only at a canonical node beyond the requested time horizon.
  const within=d=>d!==null&&d<=schedule.at(-1)?d:null;
  return {parameters:p,fixedAtmosphericBoundaryPa:17000,marsYearDays:MY,pulseEndsDays:pulse,initialEnergyJ:initE,firstFlow:within(firstFlow),firstWet:within(firstWet),firstRefreeze:within(firstRefreeze),firstMineral:within(firstMineral),
    firstHalfRock:within(firstHalfRock),firstSealed:within(firstSealed),frames};}

// Compare two ordered frames from the *same* run. No scripted event text, forecasts, milestones or
// global gas claims. Positive gross melt/freezing can coexist with zero net liquid at the two visits.
export function coupledChange(before,after){
  if(!before||!after||!(after.days>before.days))throw new RangeError('ordered snapshots');
  if(typeof before.experimentKey!=='string'||before.experimentKey!==after.experimentKey)throw new RangeError('same experiment and integration grid required');
  const diff=(k)=>after[k]-before[k],tot=(k)=>after.all[k]-before.all[k],heat=k=>after.balances[k]-before.balances[k];
  const melt=tot('meltKg'),freeze=tot('freezeKg'),transferred=tot('flowKg'),carbonated=diff('carbonateMol'),exported=diff('waterColdTrapKg');
  const released=-diff('gasSourceMol'),liquid=diff('liquidB');
  return {scope:'one simulated local pocket, independent experiment',modelEarthDays:[before.days,after.days],readouts:[before.readout,after.readout],
    previous:{liquidKg:before.liquidB,gasMol:before.gasReceiverMol,carbonateMol:before.carbonateMol},
    current:{liquidKg:after.liquidB,gasMol:after.gasReceiverMol,carbonateMol:after.carbonateMol},
    deltas:{receiverWaterKg:diff('waterReceiverKg'),receiverLiquidKg:liquid,receiverCO2Mol:diff('gasReceiverMol'),carbonateMol:carbonated},
    causes:{sourceWaterDeliveredKg:transferred,waterExportedToTrapKg:exported,evaporatedLiquidKg:diff('evaporatedKg'),sublimedIceKg:diff('sublimedKg'),thermalMeltKg:melt,thermalFreezeKg:freeze,
      // advective mixing, chemistry heating, and cooling by vapor export contribute to liquid inventory too.
      otherLiquidChangeKg:liquid-melt+freeze,sourceCO2ToPoreMol:released,fixedCO2Mol:carbonated,
      heaterJ:heat('heatJ'),absorbedSolarJ:heat('solarJ'),incomingIRJ:heat('skyIRJ'),outgoingIRJ:heat('outIRJ'),
      groundExchangeJ:heat('groundJ'),reactionJ:heat('chemistryJ'),vaporExportEnthalpyJ:heat('escapedEnthalpyJ')},
    thermalWetDays:tot('wetDays'),sidePoreFilledFraction:after.sidePoreFilled,
    interpretation:carbonated>1e-10?'changing-mineral-inventory':transferred>1e-7||exported>1e-7?'redistributing-inventory':
      melt>1e-6&&freeze>1e-6?'phase-turnover-without-resolved-new-mineral':Math.abs(released)>1e-10?'local-gas-redistribution':'no-resolved-material-change'};}
