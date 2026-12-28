/* Q12 cloud sensitivity: SI; no live-state dependencies.
 * Local closed-volume phase/energy experiment + one-slab optical bracket.
 * Neither is a global climate or hydrostatic transport solver.
 */
export const R=8.314462618,G=3.71,SIG=5.670374419e-8,SOL=88775;
const ref=180,clamp=(x,l,h)=>Math.max(l,Math.min(h,x));
export const species=Object.freeze({
 h2o:Object.freeze({M:.01801528,L:2.834e6,cv:1410,cIce:1500,rho:917}),
 co2:Object.freeze({M:.0440095,L:590000,cv:560,cIce:850,rho:1560})});
export function psatIce(id,T){
 if(!species[id]||!(T>=110&&T<=273.16))throw RangeError('outside ice-only parcel domain');
 if(id==='h2o')return Math.exp(9.550426-5723.265/T+3.53068*Math.log(T)-.00728332*T);
 // Span & Wagner eq. sublimation, critical beyond triple point excluded.
 // Above CO2 triple point in our low pressure cases solid is not stable:
 if(T>=216.592)return 5.1795e5;
 const z=1-T/216.592;
 return 517950*Math.exp(216.592/T*(-14.740846*z+2.4327015*z**1.9-5.3061778*z**2.9));
}
const pair=(x)=>({h2o:x?.h2o??0,co2:x?.co2??0}),keys=['h2o','co2'];
const get=(id,T,phase)=>{const a=species[id];
 return phase==='ice'?a.cIce*T:a.cv*T+a.L-R/a.M*ref+(a.cIce-a.cv)*ref;};
function validate(s){
 if(!(s.H>0&&Number.isFinite(s.H)&&s.T>=110&&s.T<273.16&&s.otherKg>=0&&Number.isFinite(s.otherKg)&&s.otherCv>0&&Number.isFinite(s.otherCv)))throw RangeError('invalid phase state');
 for(const k of keys)for(const p of [s.vapor,s.cloud])if(!(p[k]>=0&&Number.isFinite(p[k])))throw RangeError('invalid reservoir');
 if((s.vapor.co2+s.cloud.co2)*R/species.co2.M*273.16/s.H>=5.1795e5)throw RangeError('high-pressure CO2 liquid/dense regime not modelled');
}
export function internalEnergy(s){
 validate(s);let e=s.otherKg*s.otherCv*s.T;
 for(const k of keys)e+=get(k,s.T,'gas')*s.vapor[k]+get(k,s.T,'ice')*s.cloud[k];
 return e;
}
export function parcel({H=5000,T=180,otherKg=0,otherCv=740,vapor,cloud}={}){
 const s={H,T,otherKg,otherCv,vapor:pair(vapor),cloud:pair(cloud)};validate(s);return s;
}
export function pPartial(s,k){if(!species[k])throw RangeError('species');return s.vapor[k]*R*s.T/(species[k].M*s.H);}
export function phaseEnergy(s,Q_J_m2=0,{nuclei={h2o:true,co2:true},active=true}={}){
 validate(s);if(!Number.isFinite(Q_J_m2))throw RangeError('energy');
 const E0=internalEnergy(s),target=E0+Q_J_m2,total=Object.fromEntries(keys.map(k=>[k,s.vapor[k]+s.cloud[k]]));
 if(!(s.otherKg+total.h2o+total.co2>0)){
  if(Q_J_m2!==0)throw RangeError('heat into vacuum');
  return {state:parcel(s),energyResidual:0,condensed:pair(),latentInternalJ:0};
 }
 // Fixed height/volume parcel: use internal energy, not enthalpy; no PdV work.
 // Nucleation enabled is an equilibrium upper test, not a cloud onset predictor.
 function candidate(T){
  const u={...s,T,vapor:{},cloud:{}};
  for(const k of keys){
   const sat=psatIce(k,T)*s.H*species[k].M/(R*T);
   const v=active?clamp(sat,0,total[k]):s.vapor[k];
   u.vapor[k]=(active&&!nuclei[k]&&s.cloud[k]===0)?s.vapor[k]:v;
   u.cloud[k]=total[k]-u.vapor[k];
  }
  return u;
 }
 let lo=110,hi=273.159999;
 if(internalEnergy(candidate(lo))>target||internalEnergy(candidate(hi))<target)throw RangeError('outside ice-only energy range; no liquid extrapolation');
 for(let i=0;i<60;i++){const m=(lo+hi)/2;if(internalEnergy(candidate(m))<target)lo=m;else hi=m;}
 const u=candidate((lo+hi)/2),condensed=pair();let latentInternalJ=0;
 for(const k of keys){condensed[k]=u.cloud[k]-s.cloud[k];latentInternalJ+=condensed[k]*(get(k,u.T,'gas')-get(k,u.T,'ice'));}
 return {state:u,condensed,energyResidual:internalEnergy(u)-target,latentInternalJ};
}
export function cloudMassForTau(id,radiusM,tau,Qext){
 if(!species[id]||!(radiusM>0&&Number.isFinite(radiusM)&&tau>=0&&Number.isFinite(tau)&&Qext>0&&Number.isFinite(Qext)))throw RangeError('optical inputs');
 return 4*species[id].rho*radiusM*tau/(3*Qext);
}
export function tauForMass(id,radiusM,m,Qext){if(!(m>=0&&Number.isFinite(m)))throw RangeError('negative/nonfinite condensate');return m/cloudMassForTau(id,radiusM,1,Qext);}
export function settleTime(id,radiusM,H,T,pPa){
 if(!species[id]||!(radiusM>0&&H>0&&T>=110&&T<273.16&&pPa>0))throw RangeError('settling inputs');
 // Approximate viscosity; mean free path viscosity relation. Stokes-Cunningham
 // with simple 1+λ/r slip as used by Stevens et al. (2025) Eq24. No wind.
 const eta=1e-5*(T/180)**.7,lambda=eta/pPa*Math.sqrt(Math.PI*(R/species.co2.M)*T/2),
  velocity=2*species[id].rho*G*radiusM**2/(9*eta)*(1+lambda/radiusM);
 return {eta,lambda,velocity,timeSec:H/velocity};
}
export function sediment(s,dtSec,times){
 validate(s);if(!(dtSec>=0&&Number.isFinite(dtSec)))throw RangeError('time');
 const out=parcel(s),fall=pair();let thermalJ=0;
 for(const k of keys){const tau=times[k]??Infinity;if(!(tau>0))throw RangeError('settling time');
  fall[k]=s.cloud[k]*(-Math.expm1(-dtSec/tau));out.cloud[k]-=fall[k];thermalJ+=fall[k]*get(k,s.T,'ice');
 }
 return {state:out,fall,thermalJ,energyResidual:internalEnergy(s)-internalEnergy(out)-thermalJ}; 
 // The cloud crosses the LOWER INTERFACE of the layer, not automatically the
 // ground. Caller must transport sensible energy and gravitational energy separately.
}
const H2O_BANDS=[
 {lo:5,hi:11.6,Qext:1.313,ssa:.484,g:.809},{lo:11.6,hi:20,Qext:1.691,ssa:.516,g:.619},{lo:20,hi:100,Qext:.372,ssa:.437,g:.337}];
function planckWeight(T,lo,hi){
 let w=0;for(let u=lo+.005;u<hi;u+=.01)w+=.01/(u**5*Math.expm1(14387.76877/(u*T)));return w;
}
export function waterOptics(mIceKgM2,{refK=180}={}){
 if(!(mIceKgM2>=0&&Number.isFinite(mIceKgM2)&&refK>=110&&refK<400))throw RangeError('optics state');
 const r=4e-6,sw={tau:tauForMass('h2o',r,mIceKgM2,2.5),ssa:.98,g:.80};
 const w=H2O_BANDS.map(b=>planckWeight(refK,b.lo,b.hi)),tot=w.reduce((a,b)=>a+b),avg=k=>H2O_BANDS.reduce((s,b,j)=>s+w[j]*k(b),0)/tot;
 const ext=avg(b=>b.Qext),scat=avg(b=>b.Qext*b.ssa),abs=ext-scat,asym=avg(b=>b.Qext*b.ssa*b.g)/scat;
 return {sw,lw:{tau:tauForMass('h2o',r,mIceKgM2,ext),ssa:scat/ext,g:asym},
  irAbsTau:tauForMass('h2o',r,mIceKgM2,abs),irAbsOverVis:abs/2.5,
  source:'Hinson & Wilson Table1 4µm, broadband Planck-weighted approximation'};
}
/* An exact energy ledger for a simple one homogeneous slab, not exact optical
 * transfer. Single-event r/a/t with g correction; surface-cloud multiple
 * reflections summed geometrically. Cloud source uses Kirchhoff emissivity a.
 * For CO2 use only extreme/scattering brackets, not as measured broadband q.
 */
export function slab({tau,ssa,g=0}){
 if(!(tau>=0&&Number.isFinite(tau)&&ssa>=0&&ssa<=1&&g>=0&&g<=1))throw RangeError('slab optics');
 const f=-Math.expm1(-tau),r=f*ssa*(1-g)/2,a=f*(1-ssa),t=1-r-a;
 return {r,a,t};
}
export function budget({Ts,Tc,SW,downLW=0,albedo=.23,eps=.96,sw,lw}){
 if(!(Ts>0&&Tc>0&&SW>=0&&downLW>=0&&albedo>=0&&albedo<=1&&eps>0&&eps<=1)||[Ts,Tc,SW,downLW].some(x=>!Number.isFinite(x)))throw RangeError('radiative boundary');
 const s=slab(sw),l=slab(lw),sfcSW=s.t*SW/(1-s.r*albedo),refSW=s.r*SW+s.t*albedo*sfcSW,groundSW=(1-albedo)*sfcSW,clSW=s.a*(SW+albedo*sfcSW);
 const B=SIG*Tc**4,upGround=(eps*SIG*Ts**4+(1-eps)*(l.t*downLW+l.a*B))/(1-(1-eps)*l.r),
  downGround=l.r*upGround+l.t*downLW+l.a*B,upTop=l.t*upGround+l.r*downLW+l.a*B,
  groundLW=downGround-upGround,clLW=l.a*(upGround+downLW-2*B);
 const netTop=SW-refSW+downLW-upTop,ground=groundSW+groundLW,cloud=clSW+clLW;
 return {groundSW,cloudSW:clSW,refSW,sfcSW,groundLW,cloudLW:clLW,downGround,upGround,upTop,
  ground,cloud,netTop,closure:netTop-ground-cloud};
}
export function compare(x){
 const blank={tau:0,ssa:0,g:0},clear=budget({...x,sw:blank,lw:blank}),active=budget(x);
 return {clear,active,deltaGround:active.ground-clear.ground,
  deltaCloud:active.cloud-clear.cloud,deltaTOA:active.netTop-clear.netTop,
  deltaDownIR:active.downGround-clear.downGround};
}
