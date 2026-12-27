// Frozen-column transport experiment. No planet clock, injection or network.
// All masses kg on exactly one m². H in MJ, T in °C, D in m²/s.
export const LS=2.834, LF=.334, RHO_ICE=917, RHO_WATER=1000, G=3.71, RV=461.5, MW=.01801528, T0=273.15, MY=687;
const nn=x=>Number.isFinite(x)&&x>=0, cap=(v,l,h)=>Math.max(l,Math.min(h,v));
function pSat(t){return 611.657*Math.exp(LS*1e6/RV*(1/273.16-1/(T0+t)));}
const rhoSat=t=>pSat(t)/(RV*(T0+t));
const dRhoSat=t=>rhoSat(t)*(LS*1e6/(RV*(T0+t)**2)-1/(T0+t));
export const mass=s=>s.iceSurfaceKg+s.iceBuriedKg+s.vaporKg+s.trapKg;
export const energy=(s,m)=>m.cs*s.surfaceC+m.cb*s.buriedC+LS*(s.vaporKg+s.trapKg);
export function configure(profile,{lidDepthM=.2,porosity=.4,connectedIceLayerM=.08,diffusivity600=3e-4,
   thermalConductivity=.039,conductiveDensityMJ=.657,ventDays=1,surfaceGasPathM=.01,sealingExponent=0,
   residualD=.01,sealResistanceFraction=1,iceConductivity=2.2,iceThermalFeedback=false}={}){
 const o={lidDepthM,porosity,connectedIceLayerM,diffusivity600,thermalConductivity,conductiveDensityMJ,ventDays,surfaceGasPathM,sealingExponent,residualD,sealResistanceFraction,iceConductivity,iceThermalFeedback};
 const cs=conductiveDensityMJ*lidDepthM,cb=profile.heatCapacityMJ-cs;
 if(![lidDepthM,connectedIceLayerM,thermalConductivity,conductiveDensityMJ,surfaceGasPathM,porosity,iceConductivity].every(x=>Number.isFinite(x)&&x>0)||porosity>=1||!nn(diffusivity600)||!nn(sealingExponent)||!nn(residualD)||residualD>1||!nn(sealResistanceFraction)||sealResistanceFraction>1||!(ventDays>0)||!(cb>0)||!(profile.dryGasMolM2>0)||!(profile.conductanceWPerK>0))throw Error('Invalid geometry or thermal capacity exceeds original column');
 const poreCapacityKg=porosity*connectedIceLayerM*RHO_ICE;
 return {...o,cs,cb,poreCapacityKg,airConductance:profile.conductanceWPerK,dryMoles:profile.dryGasMolM2};
}
export function startFrozen(snapshot,model,buriedShare=0){
 // The unresolved depth is explicitly a counterfactual allocation. Vapor remains original amount.
 if(!nn(snapshot.ice)||!nn(snapshot.vapor)||snapshot.liquid!==0||!(snapshot.groundTempC>-T0&&snapshot.groundTempC<-21.1)||!nn(buriedShare)||buriedShare>1)throw Error('Frozen start only: no inferred liquid infiltration');
 const iceBuriedKg=snapshot.ice*buriedShare;
 if(iceBuriedKg>model.poreCapacityKg)throw Error('Ice does not fit the assumed connected pore volume');
 return {iceBuriedKg,iceSurfaceKg:snapshot.ice-iceBuriedKg,vaporKg:snapshot.vapor,trapKg:0,surfaceC:snapshot.groundTempC,buriedC:snapshot.groundTempC};
}
export const emptyBudget=()=>({surfaceSublimationKg:0,surfaceDepositionKg:0,buriedSublimationKg:0,buriedDepositionKg:0,
   exportedVaporKg:0,exportedLatentMJ:0,boundaryInMJ:0,boundaryOutMJ:0,downHeatMJ:0,upHeatMJ:0,maxLinearizationK:0,phaseMassResidualKg:0,energyResidualMJ:0});
// Simple pore blockage hypothesis, finite leakage and reversible; no timer or invented cement source.
export const filled=(s,m)=>cap(s.iceBuriedKg/m.poreCapacityKg,0,1);
export function poreMultiplier(s,m){
 const b=m.sealingExponent===0?1:Math.max(m.residualD,(1-filled(s,m))**m.sealingExponent);
 if(m.sealResistanceFraction===0)return 1;
 if(b===0)return 0;
 return 1/(1-m.sealResistanceFraction+m.sealResistanceFraction/b);
}
export function vaporDiffusivity(tAirC,pPa,m){
 // Lab reference is at low pressure. Molecular 1/P scaling is capped for rarefied conditions.
 const ratio=(tAirC+T0)/200;
 return m.diffusivity600*Math.min(600/pPa*ratio**1.5,3*Math.sqrt(ratio));
}
const conc=(v,p,t,n)=>p*v/(v+n*MW)/(RV*(t+T0));
export function advanceFrozen(old,forcing,m,dtSeconds){
 if(![old.iceSurfaceKg,old.iceBuriedKg,old.vaporKg,old.trapKg].every(nn)||old.iceBuriedKg>m.poreCapacityKg+1e-10||!(dtSeconds>0&&dtSeconds<=86400)||!(forcing.pMbar>0&&Number.isFinite(forcing.pMbar))||!(forcing.tC>-T0&&forcing.tC<-21.1)||!(old.surfaceC>-T0&&old.surfaceC<-21.1&&old.buriedC>-T0&&old.buriedC<-21.1))throw Error('Outside frozen-domain forcing');
 const s={...old},b=emptyBudget(),H0=energy(old,m),M0=mass(old);
 // Symmetric outside-boundary / internal conduction / vapor exchange splitting.
 const warm=dt=>{
   const q=m.cs*(forcing.tC-s.surfaceC)*(-Math.expm1(-m.airConductance*dt*1e-6/m.cs));
   s.surfaceC+=q/m.cs;if(q>=0)b.boundaryInMJ+=q;else b.boundaryOutMJ-=q;
 };
 const conduct=dt=>{
   // Optional effective increase on ice-rich material; assumes connected bridges.
   const k=m.thermalConductivity+(m.iceThermalFeedback?filled(s,m)**.5*m.porosity*(m.iceConductivity-m.thermalConductivity):0);
   const q=(s.surfaceC-s.buriedC)*(-Math.expm1(-k/m.lidDepthM*dt*1e-6*(1/m.cs+1/m.cb)))/(1/m.cs+1/m.cb);
   s.surfaceC-=q/m.cs;s.buriedC+=q/m.cb;if(q>=0)b.downHeatMJ+=q;else b.upHeatMJ-=q;
 };
 warm(dtSeconds*.5);conduct(dtSeconds*.5);
 const p=forcing.pMbar*100,D=vaporDiffusivity(forcing.tC,p,m),
   fs=dtSeconds*D/m.surfaceGasPathM,fb=dtSeconds*D/m.lidDepthM*poreMultiplier(s,m),
   v0=s.vaporKg,vent=Number.isFinite(m.ventDays)?dtSeconds/(m.ventDays*86400):0;
 // Coupled implicit fluxes for surface and pore-ice, linearized in local T change.
 // Exact new air partial pressure; concentration gradient makes flow direction reversible.
 const solve=(v)=>{
   const r=conc(v,p,forcing.tC,m.dryMoles);
   return [cap(fs*(rhoSat(s.surfaceC)-r)/(1+fs*dRhoSat(s.surfaceC)*LS/m.cs),-(v0+s.iceBuriedKg),s.iceSurfaceKg),
           cap(fb*(rhoSat(s.buriedC)-r)/(1+fb*dRhoSat(s.buriedC)*LS/m.cb),-(m.poreCapacityKg-s.iceBuriedKg),s.iceBuriedKg)];
 };
 let lo=0,hi=v0+s.iceSurfaceKg+s.iceBuriedKg;
 for(let k=0;k<57;k++){
   const v=(lo+hi)*.5,[qs,qb]=solve(v);
   if(v*(1+vent)>v0+qs+qb)hi=v;else lo=v;
 }
 const v=(lo+hi)*.5,[qs,qb]=solve(v);
 // derive vapor remainder from the conserved mass; maintain precision when stocks are tiny.
 const mobile=v0+qs+qb;
 if(mobile<-1e-10)throw Error('Nonphysical negative vapor');
 s.vaporKg=Math.max(0,mobile)/(1+vent);
 const exported=s.vaporKg*vent;
 s.trapKg+=exported;s.iceSurfaceKg-=qs;s.iceBuriedKg-=qb;
 s.surfaceC-=LS*qs/m.cs;s.buriedC-=LS*qb/m.cb;
 b.maxLinearizationK=Math.max(Math.abs(LS*qs/m.cs),Math.abs(LS*qb/m.cb));
 for(const [name,q] of [['surface',qs],['buried',qb]]){
   if(q>=0)b[name+'SublimationKg']=q;else b[name+'DepositionKg']=-q;
 }
 b.exportedVaporKg=exported;b.exportedLatentMJ=LS*exported;
 conduct(dtSeconds*.5);warm(dtSeconds*.5);
 if(!(s.surfaceC>-T0&&s.surfaceC<-21.1&&s.buriedC>-T0&&s.buriedC<-21.1))throw Error('Frozen solver crossed brine threshold; not a liquid solver');
 b.phaseMassResidualKg=mass(s)-M0;b.energyResidualMJ=energy(s,m)-H0-b.boundaryInMJ+b.boundaryOutMJ;
 return {state:s,budget:b,diagnostics:{D_m2_s:D*poreMultiplier(s,m),poreFilledFraction:filled(s,m),vaporPartialMbar:p*s.vaporKg/(s.vaporKg+m.dryMoles*MW)/100}};
}
// Geometry-only necessary conditions; cannot assert a liquid path or modify phases.
export function poreBounds(snapshot,{porosity=.4,radiusMicron=10,grainMicron=100,contactCos=1,
   surfaceTension=.075,viscosity=.002,thermalConductivity=.039,cvJ=657000,lidM=.2}={}){
 if(![radiusMicron,grainMicron,surfaceTension,viscosity,thermalConductivity,cvJ,lidM].every(x=>nn(x)&&x>0)||!(porosity>0&&porosity<1)||!nn(contactCos)||contactCos>1||![snapshot.ice,snapshot.liquid,snapshot.vapor].every(nn))throw Error('Invalid bound inputs');
 const Pc=2*surfaceTension*contactCos/(radiusMicron*1e-6),perm=(grainMicron*1e-6)**2*porosity**3/(180*(1-porosity)**2),alpha=thermalConductivity/cvJ;
 const skin=period=>Math.sqrt(alpha*period/Math.PI);
 return {iceKg:snapshot.ice,liquidKg:snapshot.liquid,vaporKg:snapshot.vapor,minimumSaturatedThicknessM:(snapshot.ice/RHO_ICE+snapshot.liquid/RHO_WATER)/porosity,
   liquidOnlyThicknessM:snapshot.liquid/RHO_WATER/porosity,poreSuctionPa:Pc,capillaryHeadEquivalentM:Pc/(RHO_WATER*G),
   permeabilityReferenceM2:perm,saturatedGravityFluxUpperKgPerS:perm/viscosity*RHO_WATER**2*G,
   thermalDiffusivityM2s:alpha,diurnalSkinDepthM:skin(88775),annualSkinDepthM:skin(MY*86400),thermalRelaxationDays:lidM**2/alpha/86400,
   dailyAmplitudeFraction:Math.exp(-lidM/skin(88775)),annualAmplitudeFraction:Math.exp(-lidM/skin(MY*86400))};
}
