/** Isolated two-square-metre diagnostic; no production imports, no V6 write or external requests.
 * Both patches have area 1 m². All stored energies below are totals over these two patches (J);
 * q/Q names in optics and single-surface fluxes are W m⁻². Uniform, well-mixed seasonal air.
 * Not a radiative-transfer GCM. The whole apparatus receives zero geological heat. */
export const K=Object.freeze({s0:586.2,e:.0934,tilt:25.19,lsPeri:251,sol:88775.244,
  my:686.9726*86400,g:3.71,sigma:5.670374419e-8,Rv:461.5,
  lf:333500,ls:2834000,tm:273.15,cp:740,md:44.01,mv:18.01528,area:2});
const rad=Math.PI/180, tau=2*Math.PI;
const mod=x=>((x+Math.PI)%tau+tau)%tau-Math.PI;
const noNeg=(x,k)=>{if(!Number.isFinite(x)||x<0)throw RangeError(k);return x;};
const frac=(x,k)=>{if(noNeg(x,k)>1)throw RangeError(k);return x;};
const bounded=(x,lo,hi,k)=>{if(!Number.isFinite(x)||x<lo||x>hi)throw RangeError(k);return x;};
/** Fixed model epoch Ls=0, local mean noon at t=0. This is not a real-date ephemeris. */
export function orbit(t,seasons=true){
 const e=seasons?K.e:0, inc=seasons?K.tilt*rad:0, peri=K.lsPeri*rad;
 if(!Number.isFinite(t))throw RangeError('time');
 const f0=-peri,E0=2*Math.atan2(Math.sqrt(1-e)*Math.sin(f0/2),Math.sqrt(1+e)*Math.cos(f0/2));
 const m=mod(E0-e*Math.sin(E0)+tau*t/K.my); let E=m;
 for(let i=0;i<5;i++)E-=(E-e*Math.sin(E)-m)/(1-e*Math.cos(E));
 const r=1-e*Math.cos(E);
 const f=Math.atan2(Math.sqrt(1-e*e)*Math.sin(E),Math.cos(E)-e);
 const ls=mod(f+peri),dec=Math.asin(Math.sin(inc)*Math.sin(ls));
 return {ls,dec,r,normal:K.s0/(r*r)}; // at the actual orbital distance
}
/** Mean-solar approximation to local hour angle; no daily ephemeris, equation of time or terrain raytracing. */
export function sun(t,lat,seasons=true,sw=1){
 const o=orbit(t,seasons),h=tau*(t%K.sol)/K.sol,phi=lat*rad;
 const mu=Math.sin(phi)*Math.sin(o.dec)+Math.cos(phi)*Math.cos(o.dec)*Math.cos(h);
 return {...o,mu,toa:noNeg(sw,'sun')*o.normal*Math.max(0,mu)};
}
/** Broadband reciprocal one-layer toy; first beam intercepted by a ridge is exported from one patch and passed to the other.
 * Multiple SW surface/air reflections are summed, not swallowed or returned as a second photon source. */
export function shortwave(S,t,r,a,blocked=0,transferredIn=0){
 noNeg(S,'sw');frac(t,'t');frac(r,'r');frac(a,'a');frac(blocked,'shade'); noNeg(transferredIn,'transferred SW');
 const b=1-t-r;if(b < -1e-12||a*r>=1)throw RangeError('invalid optical properties');
 const exportSide=S*t*blocked,down0=S*t-exportSide+transferredIn,d=down0/(1-r*a);
 return {skin:(1-a)*d,air:Math.max(0,b)*(S+a*d),space:r*S+t*a*d,side:exportSide};
}
// Murphy & Koop (2005) eqs 7 and 10; Pa; reject outside the water fits, not extrapolated to vacuum.
export function vaporPressure(T,overLiquid=false){
 if(!Number.isFinite(T)||T<110||T>332)throw RangeError('surface temperature outside vapor-pressure domain');
 if(!overLiquid) {
   if(T>K.tm+.02) throw RangeError('ice vapor pressure above melting');
   return Math.exp(9.550426-5723.265/T+3.53068*Math.log(T)-.00728332*T);
 }
 return Math.exp(54.842763-6763.22/T-4.210*Math.log(T)+.000367*T+
   Math.tanh(.0415*(T-218.8))*(53.878-1331.22/T-9.44523*Math.log(T)+.014025*T));
}
export function localPhase(E,m,cap){
 const below=cap*K.tm,above=below+K.lf*m;
 if(E<below)return {T:E/cap,ice:m,liquid:0};
 if(E>above)return {T:(E-K.lf*m)/cap,ice:0,liquid:m};
 const liquid=Math.min(m,Math.max(0,(E-below)/K.lf)); return {T:K.tm,liquid,ice:m-liquid};
}
// All dry carrier gas is CO₂ as a thermal-mass approximation, not the V6 mixture or escape history.
export function atmosphere(mv,pdry) {
 noNeg(mv,'water vapor'); if(!(Number.isFinite(pdry)&&pdry>0))throw RangeError('dry pressure');
 const dry=K.area*pdry/K.g,nv=mv/K.mv,nd=dry/K.md;
 const totalPa=(dry+mv)*K.g/K.area;
 return {totalPa,vaporPa:totalPa*nv/(nd+nv),co2Pa:totalPa*nd/(nd+nv),ca:dry*K.cp};
}
// Screening-only CO2 frost point; low-p ln(Pa) Kieffer 2013, high-p NIST/Giauque & Egan.
export function co2FrostK(pPa){
 if(!(pPa>0&&Number.isFinite(pPa)))throw RangeError('CO2 pressure');
 const lo=3182.48/(27.9546-Math.log(pPa));
 const hi=3.494+1301.679/(6.81228-Math.log10(pPa/1e5));
 if(lo>=135&&lo<155)return lo;
 if(hi>=154.26&&hi<=195.89)return hi;
 throw RangeError('outside CO2 frost-screen domain');
}
export const DEFAULT=Object.freeze({latitude:8,pDryPa:636,T0:210,waterKg:.04,initialWater:'ice',accessible:1,exchangeMps:.004,
  // share of downwelling SW treated as direct and occultable by an external horizon
  directFraction:.7,horizonDeg:18,lowA:.20,highA:.48,t:.82,r:.08,ir:.23,
  Cs:36000,Cg:540000,kG:.67,h:.65,albedoFeedback:0,frostScale:.012,
  peerView:.06,seasons:true,sunScale:1});
function params(o){
 const c={...DEFAULT,...o}; bounded(c.latitude,-90,90,'latitude'); bounded(c.pDryPa,612,25000,'dry Pa');
 bounded(c.T0,140,270,'T0');bounded(c.waterKg,0,.1,'trace inventory: max 0.1kg over 2m²');
 for(const k of ['directFraction','lowA','highA','t','r','ir','albedoFeedback','peerView','accessible'])frac(c[k],k);
 if(!['ice','vapor'].includes(c.initialWater)||(c.initialWater==='vapor'&&c.accessible!==1))throw RangeError('initial water/allocation');
 bounded(c.horizonDeg,0,85,'horizon');
 if(c.albedoFeedback+Math.max(c.highA,c.lowA)>1||c.t+c.r>1+1e-12)throw RangeError('optics');
 for(const k of ['Cs','Cg','frostScale'])if(!(Number.isFinite(c[k])&&c[k]>0))throw RangeError(k);
 for(const k of ['exchangeMps','kG','h','sunScale'])noNeg(c[k],k);
 return c;
}
export function init(o={}){
 const c=params(o),v=c.initialWater==='vapor'?c.waterKg:0,ca=atmosphere(v,c.pDryPa).ca;
 const iceAccessible=(c.waterKg-v)*c.accessible,protectedIce=c.waterKg-v-iceAccessible;
 return {c,t:0,airK:c.T0,v,protectedIce,patch:[0,1].map(i=>({e:c.Cs*c.T0,
  deepK:c.T0,water:i===1?iceAccessible:0})),ca,stock0:(K.area*(c.Cs+c.Cg)+ca)*c.T0+K.ls*v};
}
export function totalEnergy(s){return s.patch.reduce((z,p)=>z+p.e+s.c.Cg*p.deepK,0)+s.ca*s.airK+K.ls*s.v;}
export function totalWater(s){return s.v+s.patch[0].water+s.patch[1].water+s.protectedIce;}
export function step(s,dt){
 if(!(dt>0&&dt<=1200))throw RangeError('use positive substeps <=1200s');
 const c=s.c,sol=sun(s.t+.5*dt,c.latitude,c.seasons,c.sunScale),a=atmosphere(s.v,c.pDryPa);
 const old=s.patch.map(p=>localPhase(p.e,p.water,c.Cs));
 const airRad=c.ir*K.sigma*s.airK**4;
 const co2K=co2FrostK(a.co2Pa);
 const co2Margin=Math.min(s.airK,...old.map(z=>z.T))-co2K;
 if(co2Margin<0)throw RangeError('CO2 frost possible: cannot continue a fixed-dry-pressure H2O-only column');
 const occult=sol.mu>0&&sol.mu<Math.sin(c.horizonDeg*rad)?c.directFraction:0;
 const swTransferred=sol.toa*c.t*occult; // sunlight intercepted from patch 1 reaches patch 0, not both
 let qAir=0,swAbs=0,swSpace=0,irSpace=0,maxFluxResidual=0,surfSW=[0,0],lwDown=0;
 const qS=[],qG=[],dm=[],sat=[];
 for(let i=0;i<K.area;i++){
   const p=s.patch[i],z=old[i],T=z.T; const base=i===0?c.lowA:c.highA;
   const albedo=base+c.albedoFeedback*(1-Math.exp(-z.ice/c.frostScale));
   const blocked=i===1?occult:0,incoming=i===0?swTransferred:0;
   const sw=shortwave(sol.toa,c.t,c.r,albedo,blocked,incoming);
   maxFluxResidual=Math.max(maxFluxResidual,Math.abs(sol.toa+incoming-sw.skin-sw.air-sw.space-sw.side));
   const sr=K.sigma*T**4, k=c.kG*(T-p.deepK),sens=c.h*(T-s.airK);
   // The two area-equal facets see each other reciprocally. Their sensible/IR exchange is internal.
   const sky=1-c.peerView,peer=c.peerView*(K.sigma*old[1-i].T**4-sr);
   qS[i]=sw.skin+sky*(airRad-sr)+peer-sens-k;
   const absorptionSkinAtm=sky*c.ir*sr;
   // Outgoing air emission to sky is over the aperture; emission to a facet uses its sky view.
   // This is a conservative two-band cavity experiment, not a reconstruction of actual view factors.
   qAir+=sw.air+absorptionSkinAtm-(1+sky)*airRad+sens;
   qG[i]=k;
   swAbs+=sw.skin+sw.air;swSpace+=sw.space;lwDown+=sky*airRad;
   irSpace+=sky*(1-c.ir)*sr+airRad;surfSW[i]=sw.skin;
   const liquidSkin=(T>K.tm||z.liquid>0),pSat=vaporPressure(T,liquidSkin);
   if(z.liquid>1e-12&&pSat>a.totalPa)throw RangeError('boiling regime outside this experiment');
   sat[i]=pSat;
   // Signed transfers (positive surface to air). A common film temperature times a pressure difference;
   // prescribed exchange conductance, no forced circulation, no hydration from outside.
   dm[i]=c.exchangeMps*(pSat-a.vaporPa)/(K.Rv*.5*(T+s.airK))*dt;
   dm[i]=Math.min(p.water,dm[i]);
 }
 // Two cold surfaces request vapor from a SINGLE donor. Limit synchronously; do not reuse this step's export.
 const requested=dm.reduce((v,m)=>v+Math.max(0,-m),0),scale=requested>0?Math.min(1,s.v/requested):1;
 for(let i=0;i<K.area;i++)if(dm[i]<0)dm[i]*=scale;
 s.airK+=qAir*dt/s.ca;
 for(let i=0;i<K.area;i++){
   const p=s.patch[i];p.e+=qS[i]*dt-K.ls*dm[i];p.deepK+=qG[i]*dt/c.Cg;p.water-=dm[i];
   // Liquid phase holds L_f*m; changing the vapor mass costs L_s from total surface enthalpy,
   // so evaporation of a unit liquid mass costs L_s-L_f in sensible heat, not L_s+L_f.
 }
 s.v+=dm[0]+dm[1];s.t+=dt;
 if(s.v< -1e-13||s.patch.some(p=>p.water< -1e-13))throw Error('negative stock');
 const zz=s.patch.map(p=>localPhase(p.e,p.water,c.Cs));
 const netAbs=swAbs-irSpace,external=K.area*sol.toa-swSpace-irSpace;
 return {T:zz.map(z=>z.T),liquid:zz.reduce((v,z)=>v+z.liquid,0),ice:zz.map(z=>z.ice), 
  airK:s.airK,dv:dm,toa:K.area*sol.toa,swAbs,swSpace,swTransferred,irSpace,lwDown,netAbs,external,co2Margin,
  sensible:qS[0]+qS[1]+qAir+qG[0]+qG[1],sat,pv:a.vaporPa,mu:sol.mu,
  warmSolids:zz.map(z=>z.T>K.tm),surfSW,maxFluxResidual};
}
/** A demand/budget counterexample, not a phase equilibrium or an order-of-species model.
 * Requests are already physically eligible, from a separate kinetic/equilibrium solve.
 * Every positive transfer removes m*L from the same joule packet, never m_1*L_1 AND m_2*L_2 independently.
 * Uniform scaling is a demonstration of conservation, NOT the physical partition. */
export function competingSublimation(J,waterIce,co2Ice,waterDemand,co2Demand){
 [J,waterIce,co2Ice,waterDemand,co2Demand].forEach((x,i)=>noNeg(x,['energy','H2O stock','CO2 stock','H2O demand','CO2 demand'][i]));
 const w=Math.min(waterIce,waterDemand),c=Math.min(co2Ice,co2Demand),Lco=590000,cost=w*K.ls+c*Lco;
 const f=cost>0?Math.min(1,J/cost):0;
 return {water:w*f,co2:c*f,waterJ:w*f*K.ls,co2J:c*f*Lco,leftJ:J-f*cost};
}
export function run(options={},cfg={}){
 const s=init(options), years=cfg.years??3,warmup=cfg.warmup??Math.max(0,years-1),h=cfg.step??600,
  wantedEnd=years*K.my,wantedFrom=warmup*K.my;
 if(!(years>0&&warmup>=0&&warmup<years&&h>0&&h<=1200))throw RangeError('invalid sampling interval');
 // Selection cannot change the path: integrate ONE fixed mesh from epoch, reporting only full
 // intervals whose boundaries belong to the requested observing window (time loss < h per edge).
 const first=Math.ceil(wantedFrom/h),last=Math.floor(wantedEnd/h),from=first*h,end=last*h;
 if(last<=first)throw RangeError('window contains no canonical interval');
 const sum={toa:0,swAbs:0,swSpace:0,swTransferred:0,irSpace:0,lwDown:0,external:0},mon={
  min:[Infinity,Infinity],max:[-Infinity,-Infinity],grossSub:[0,0],grossDep:[0,0],
  peakIce:[0,0],liqMax:0,peakPa:0,minPa:Infinity,iceAtStart:null,
  minNightK:[Infinity,Infinity],maxDayK:[-Infinity,-Infinity],surfaceSW:[0,0],n:0};
 let allExternal=0,maxDrift=0,maxWater=0,maxSw=0,minCo2Margin=Infinity,storageFrom=null;
 for(let n=0;n<last;n++){
   if(n===first&&storageFrom===null){storageFrom=totalEnergy(s);mon.iceAtStart=s.patch.map(p=>localPhase(p.e,p.water,s.c.Cs).ice);}
   const measuring=n>=first,dt=h;
   const v=step(s,dt); minCo2Margin=Math.min(minCo2Margin,v.co2Margin);
   allExternal+=v.external*dt;maxDrift=Math.max(maxDrift,Math.abs(totalEnergy(s)-s.stock0-allExternal));
   maxWater=Math.max(maxWater,Math.abs(totalWater(s)-s.c.waterKg));maxSw=Math.max(maxSw,v.maxFluxResidual);
   if(!measuring)continue; for(const key of Object.keys(sum))sum[key]+=v[key]*dt;
   for(let i=0;i<2;i++){
     mon.min[i]=Math.min(mon.min[i],v.T[i]);mon.max[i]=Math.max(mon.max[i],v.T[i]);
     mon.grossSub[i]+=Math.max(0,v.dv[i]);mon.grossDep[i]+=Math.max(0,-v.dv[i]);
     mon.peakIce[i]=Math.max(mon.peakIce[i],v.ice[i]);mon.surfaceSW[i]+=v.surfSW[i]*dt;
     if(v.mu<=0)mon.minNightK[i]=Math.min(mon.minNightK[i],v.T[i]);else mon.maxDayK[i]=Math.max(mon.maxDayK[i],v.T[i]);
   }
   mon.liqMax=Math.max(mon.liqMax,v.liquid);mon.peakPa=Math.max(mon.peakPa,v.pv);mon.minPa=Math.min(mon.minPa,v.pv);
   mon.n++;
 }
 const span=end-from,iceEnd=s.patch.map(p=>localPhase(p.e,p.water,s.c.Cs).ice);
 return {config:s.c,seconds:span,fromSeconds:from,endSeconds:end,requestedFromSeconds:wantedFrom,requestedEndSeconds:wantedEnd,stepSeconds:h,summary:mon,iceEnd,vaporEnd:s.v,protectedIceKg:s.protectedIce,
   timeMeanWm2:Object.fromEntries(Object.entries(sum).map(([k,j])=>[k,j/span/K.area])),
   energyDeltaJ:totalEnergy(s)-storageFrom,externalJ:sum.external,energyResidualJ:totalEnergy(s)-storageFrom-sum.external,
   minCo2MarginK:minCo2Margin,maxEnergyErrorJ:maxDrift,maxWaterErrorKg:maxWater,maxShortwaveErrorWm2:maxSw};
}
