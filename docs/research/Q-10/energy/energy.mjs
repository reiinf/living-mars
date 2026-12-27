// Q-10 global energy: pure functions. No clock, local columns or canonical edits.
// SI except labelled pressure (mbar) and elapsed model time (Earth days).
export const DAY=86400,YEAR=686.98,G=3.71,AREA=4*Math.PI*3389500**2, SIGMA=5.670374419e-8, S0=586.2;
export const P0=6.36*.955, T0=210.15, E=.0934, A0=.25;
const RAD=Math.PI/180,TWOPI=2*Math.PI;
const checked=(x,a,b,k)=>{if(!Number.isFinite(x)||x<a||x>b)throw RangeError(k);return x};
export function dryFit(p){
 checked(p,6,100,'6–100 mbar pure CO2 fit only');
 return (S0*(1-A0)/4*(1+.75*.004*(100*p)**.4551)/SIGMA)**.25;
}
export function legacyTarget(p){return .017*(checked(p,0,1e5,'pCO2')-P0)}
// Only the V7 equilibrium TARGET changes. Outside the documented range
// preserve the V7 slope, starting at the physical boundary value (continuous).
export function narrowTarget(p){
 checked(p,0,1e5,'pCO2');const q=Math.min(100,Math.max(6,p));
 return (dryFit(q)-dryFit(P0))+.017*(p-q);
}
// Ramirez et al., Nature Geosci 2014 fig.1 95% CO2 + 5% N2, 100% humidity.
// Pair the TOTAL pressure coordinate with pCO2/0.95 when comparing absorber;
// this is not a prediction of humidity or a pure-CO2 law for our world.
// Columns: total mbar, T(S/S0=1), T(.9), T(.8). Reading precision ~0.3 K.
const curves=[[6.1,218.0,212.1,205.4],[6.36,218.1,212.1,205.4],[10,219.4,213.2,206.4],[20,221.7,215.4,208.3],[30,223.2,216.5,209.2],[50,224.3,217.5,210.2],[70,225.5,218.4,210.9],[100,227.5,220.1,212.1],[125,229.3,221.7,213],[150,231,223.2,213.9],[180,232.9,224.6,214.9],[200,234,225.5,215.6],[225,235.5,226.7,216.5],[250,236.9,227.9,217],[300,239.2,230,218.4]];
export function rc(p){
 const total=checked(p/.95,curves[0][0],curves.at(-1)[0],'outside digitized wet RC curve');
 const j=Math.max(1,curves.findIndex(r=>r[0]>=total)),a=curves[j-1],b=curves[j];
 const w=Math.log(total/a[0])/Math.log(b[0]/a[0]);return a.slice(1).map((v,i)=>v+w*(b[i+1]-v));
}
export function wetTarget(p){return rc(p)[0]-rc(P0)[0]}
export const refFlux=S0/(4*Math.sqrt(1-E*E))*(1-A0),e0=2*Math.atan2(Math.sqrt(1-E)*Math.sin((Math.asin(12/25.2)-251*RAD)/2),Math.sqrt(1+E)*Math.cos((Math.asin(12/25.2)-251*RAD)/2));
// Thermodynamic sensitivity comparison; at fixed pressure use the slope through the .9 and 1 RC equilibria.
// A constant effective albedo is assumed; this is a net gray closure, NOT spectrally measured OLR.
export function olrProxy(T,p,mode='wet'){
 checked(T,130,410,'global K');const [te,t90]=rc(p);
 const n=Math.log(1/.9)/Math.log(te/t90),base=rc(P0)[0];
 // Use pressure-independent exponent for baseline control. pressure gain, response slope and no gas distinguished.
 if(mode==='reference')return refFlux*((T+base-T0)/base)**(Math.log(1/.9)/Math.log(base/rc(P0)[1]));
 if(mode==='blackbody')return SIGMA*T**4;
 if(mode==='wet')return refFlux*((T+base-T0)/te)**n;
 if(mode==='narrow')return refFlux*((T+base-T0)/(base+narrowTarget(p)))**4;
 throw RangeError('closure');
}
export function orbit(day,{eccentric=true,sameAnnual=true}={}){
 checked(day,0,1e9,'Earth days');
 const M=(e0-E*Math.sin(e0)+TWOPI*(day%YEAR)/YEAR) % TWOPI;
 let a=M;for(let i=0;i<8;i++)a-= (a-E*Math.sin(a)-M)/(1-E*Math.cos(a));
 const nu=2*Math.atan2(Math.sqrt(1+E)*Math.sin(a/2),Math.sqrt(1-E)*Math.cos(a/2));
 const ls=((nu/RAD+251)%360+360)%360,rd=1-E*Math.cos(a);
 return {ls,swNormal:eccentric?S0/(rd*rd):S0/(sameAnnual?Math.sqrt(1-E*E):1)};
}
export function capacity(p,gamma=250){
 checked(p,0,10000,'total pressure, mbar');checked(gamma,20,2000,'Gamma');
 // Sensitivity equivalent of one annual skin depth, not a local column copied to the planet.
 return gamma*Math.sqrt(YEAR*DAY/Math.PI)+730*(100*p/G);
}
export function radiativeStep(T,pStart,pEnd,pc,day,opts={}){
 const {gamma=250,albedo=.25,eccentric=true,mode='wet',geothermalJm2=0,steps=4}=opts;
 checked(albedo,0,.9,'Bond albedo');checked(geothermalJm2,0,1e12,'separate finite heat');if(!Number.isInteger(steps)||steps<1||steps>96)throw RangeError('thermal steps');
 const Cstart=capacity(pStart,gamma),Cend=capacity(pEnd,gamma),dt=DAY/steps,tStart=T;
 let sw=0,lw=0,adv=0;
 for(let i=0;i<steps;i++){
  const prev=T,C0=Cstart+(Cend-Cstart)*i/steps,C1=Cstart+(Cend-Cstart)*(i+1)/steps;
  // Incoming mass has the existing column temperature. Count its sensible enthalpy explicitly, relative to T0.
  adv+=(C1-C0)*(prev-T0);
  const absorbed=orbit(day+(i+.5)/steps,{eccentric}).swNormal*(1-albedo)/4;
  const source=geothermalJm2/steps;
  let lo=130,hi=410;for(let j=0;j<52;j++){const m=(lo+hi)/2;
    if(C1*(m-prev)+dt*(olrProxy(m,pc,mode)-absorbed)-source>0)hi=m;else lo=m;}
  T=(lo+hi)/2;sw+=absorbed*dt;lw+=olrProxy(T,pc,mode)*dt;
 }
 const stored=Cend*(T-T0)-Cstart*(tStart-T0);
 return {T,sw,lw,adv,stored,heat:geothermalJm2,residual:stored-sw+lw-adv-geothermalJm2};
}
export function inverseStep(row,next,{gamma=250,albedo=.25,mode='wet'}={}){
 const p=(row.pc+next.pc)/2,T=(row.T+next.T)/2,absorbed=orbit(row.d+.5).swNormal*(1-albedo)/4,ir=olrProxy(T,p,mode);
 // Integrating C dT is consistent with mass at local T; advective sensible enthalpy is separate.
 const c=(capacity(row.p,gamma)+capacity(next.p,gamma))/2;
 return (next.T-row.T)*c/DAY+ir-absorbed;
}
