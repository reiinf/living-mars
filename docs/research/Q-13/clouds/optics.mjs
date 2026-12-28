/* Q13 finite-condensate spectral sensitivity, no canonical state or phase source.
 * Hinson & Wilson 2004 Table1 (4µm water ice, computed optical efficiencies).
 * Stevens et al. 2025 Table A2 (MCS band averages, 46µm CO2 ice).
 * The latter are narrow sensor bands, NOT a broadband spectrum.
 */
export const SIG=5.670374419e-8,RHO={h2o:917,co2:1560};
export const H2O=Object.freeze({
 SW:{lo:.1,hi:5,Q:2.5,w:.98,g:.80},
 LW:Object.freeze([{lo:5,hi:11.6,Q:1.313,w:.484,g:.809},{lo:11.6,hi:20,Q:1.691,w:.516,g:.619},{lo:20,hi:100,Q:.372,w:.437,g:.337}])});
export const MCS=Object.freeze({
 A1:{nu:606.916,Q:2.378,w:.8906,g:.7833},A2:{nu:631.017,Q:2.249,w:.7913,g:.7971},A3:{nu:648.703,Q:2.271,w:.6172,g:.8523},
 A4:{nu:842.724,Q:2.254,w:.9882,g:.8061},A5:{nu:463.436,Q:2.569,w:.9993,g:.7682},B1:{nu:315.924,Q:1.980,w:.9986,g:.5804},
 B2:{nu:253.553,Q:2.741,w:.9958,g:.6641},B3:{nu:242.144,Q:2.774,w:.9960,g:.6743}});
const finite=x=>Number.isFinite(x);
export function tauMass(id,r,m,Q){if(!RHO[id]||!(finite(r)&&r>0&&finite(m)&&m>=0&&finite(Q)&&Q>=0))throw RangeError('optical inputs');return 3*Q*m/(4*RHO[id]*r);}
export function massTau(id,r,tau,Q){if(!(finite(Q)&&Q>0&&finite(tau)&&tau>=0))throw RangeError('optical inputs');return tau/tauMass(id,r,1,Q);}
export function optical(id,r,m,b){return {tau:tauMass(id,r,m,b.Q),w:b.w,g:b.g};}
export function h2oAbsTauFromVisible(tauVis,wavelengthUm){
 if(!(tauVis>=0&&finite(tauVis)&&wavelengthUm>0&&finite(wavelengthUm)))throw RangeError('tau or wavelength');
 const b=H2O.LW.find(b=>wavelengthUm>=b.lo&&wavelengthUm<b.hi);
 return b?tauVis*b.Q*(1-b.w)/H2O.SW.Q:0;
}
const planckC2=14387.76877,pi4=Math.PI**4/15;
function integrand(x){return x===0?0:x**3/Math.expm1(x);}
function intX(a,b){if(b<=a)return 0;const n=2*Math.ceil((b-a)/.025),h=(b-a)/n;let s=integrand(a)+integrand(b);for(let i=1;i<n;i++)s+=(i%2?4:2)*integrand(a+i*h);return s*h/3;}
// Integrate dimensionless Planck spectrum, including both unmodelled spectral tails.
export function planckFrac(T,lo,hi){
 if(!(finite(T)&&T>0&&lo>=0&&hi>lo))throw RangeError('Planck inputs');
 const a=hi===Infinity?0:Math.min(60,planckC2/(hi*T)),b=lo===0?60:Math.min(60,planckC2/(lo*T));
 return intX(a,b)/pi4;
}
export function planckFlux(T,lo,hi){return SIG*T**4*planckFrac(T,lo,hi);}
// Exact homogeneous solution of the reduced two-direction equations with
// absorption (1-w), in-stream scattering w*(1+g)/2 and backward w*(1-g)/2.
// Exact only within this angular closure, not Mie angle-resolved transfer.
export function layerRT({tau,w,g,mu=1/Math.sqrt(3)}){
 if(!(finite(tau)&&tau>=0&&w>=0&&w<=1&&g>=0&&g<=1&&mu>0&&mu<=1))throw RangeError('layer optics');
 const alpha=1-w*(1+g)/2,beta=w*(1-g)/2,k=Math.sqrt(Math.max(0,(alpha-beta)*(alpha+beta))),d=tau/mu;
 let r,t;
 if(k<1e-14){const den=1+alpha*d;r=beta*d/den;t=1/den;}
 else{const x=k*d,e=Math.exp(-2*x),den=(1+e)+(alpha/k)*(-Math.expm1(-2*x));
   r=(beta/k)*(-Math.expm1(-2*x))/den;t=2*Math.exp(-x)/den;}
 if(tau===0){r=0;t=1;}
 const a=1-r-t;
 if(a< -1e-12||r<0||t<0)throw Error('negative optical coefficient');
 return {r,t,a:Math.max(a,0)};
}
// Layers bottom-to-top. b is Planck flux in this same spectral interval.
// Incoming Dtop and surface emission use the same units; SW b=0 in all layers.
export function fluxColumn({layers,Dtop,surfaceReflect,surfaceEmit}){
 if(!(Dtop>=0&&finite(Dtop)&&surfaceReflect>=0&&surfaceReflect<=1&&surfaceEmit>=0&&finite(surfaceEmit)))throw RangeError('flux boundary');
 let R=surfaceReflect,E=surfaceEmit;const stack=[];
 for(const z of layers){const {r,t,a}=layerRT(z);
  if(!(z.b>=0&&finite(z.b)))throw RangeError('layer emit');
  const den=1-r*R;if(!(den>0))throw RangeError('perfectly reflecting closed cavity');
  const s=a*z.b;stack.push({r,t,a,s,R,E,den});
  E=t*(R*(r*E+s)/den+E)+s;R=r+t*t*R/den;
 }
 const Utop=R*Dtop+E,net=Dtop-Utop,heat=Array(stack.length);let D=Dtop,U=Utop;
 for(let j=stack.length-1;j>=0;j--){
  const z=stack[j],db=(z.t*D+z.r*z.E+z.s)/z.den,ub=z.R*db+z.E;
  heat[j]=D+ub-db-U;D=db;U=ub;
 }
 const ground=D-U;return {net,ground,heat,Utop,downGround:D,upGround:U,closure:net-ground-heat.reduce((a,b)=>a+b,0)};
}
const bands=[{lo:0,hi:5},...H2O.LW,{lo:100,hi:Infinity}];
function averages(refK=180){
 const f=H2O.LW.map(b=>planckFrac(refK,b.lo,b.hi)),tot=f.reduce((a,b)=>a+b),avg=k=>H2O.LW.reduce((s,b,j)=>s+f[j]*k(b),0)/tot;
 const q=avg(b=>b.Q),sc=avg(b=>b.Q*b.w),g=avg(b=>b.Q*b.w*b.g)/sc;
 return {Q:q,w:sc/q,g};
}
const blank={Q:0,w:0,g:0};
// The supplied optional gas optical depths are NOT fitted here; clear and cloudy
// compare on identical gas and temperature boundaries. Gas/cloud mixed opacities
// in each layer add extinction, scattering weighted by scattering depth.
function mix(a,b){
 const tau=a.tau+b.tau,sca=a.tau*a.w+b.tau*b.w;
 return {tau,w:tau?sca/tau:0,g:sca?(a.tau*a.w*a.g+b.tau*b.w*b.g)/sca:0};
}
export function h2oColumn({Ts,Tlayers,cloudKgByLayer,SW=0,downLW=0,Tbackground=180,albedo=.23,eps=.96,
 mode='spectral',muIR=1/Math.sqrt(3),muSW=.5,gasAbsByBand=null,inventoryKg=null,clouds=true}){
 if(!(Tlayers.length&&cloudKgByLayer.length===Tlayers.length&&cloudKgByLayer.every(m=>finite(m)&&m>=0)))throw RangeError('cloud column inputs');
 const allCloudKg=cloudKgByLayer.reduce((a,b)=>a+b,0);
 if(inventoryKg!==null&&(!(finite(inventoryKg)&&inventoryKg>=0)||allCloudKg>inventoryKg))throw RangeError('condensate exceeds supplied finite H2O inventory');
 const sw=fluxColumn({Dtop:SW,surfaceReflect:albedo,surfaceEmit:0,layers:Tlayers.map((T,i)=>({...optical('h2o',4e-6,clouds?cloudKgByLayer[i]:0,H2O.SW),b:0,mu:muSW}))});
 const gray=averages(180);
 let sum={net:sw.net,ground:sw.ground,heat:sw.heat.slice(),deltaDownIR:0,downIR:0,OLR:0};
 const details=bands.map((b,j)=>{
  // Outside known HW 5–100µm coefficients, cloud transparent (explicit missing tail).
  const op=j===0||j===4?blank:mode.startsWith('spectral')?b:gray;
  const g=gasAbsByBand?.[j]??Tlayers.map(()=>0);
  if(g.length!==Tlayers.length||g.some(t=>!(finite(t)&&t>=0)))throw RangeError('gas bands');
  const f=fluxColumn({Dtop:downLW*planckFrac(Tbackground,b.lo,b.hi),surfaceReflect:1-eps,surfaceEmit:eps*planckFlux(Ts,b.lo,b.hi),layers:Tlayers.map((T,i)=>{
   let cloud=optical('h2o',4e-6,clouds?cloudKgByLayer[i]:0,op);
   if(mode.endsWith('AbsOnly'))cloud={tau:cloud.tau*(1-cloud.w),w:0,g:0};
   return {...mix(cloud,{tau:g[i],w:0,g:0}),b:planckFlux(T,b.lo,b.hi),mu:muIR};
  })});
  sum.net+=f.net;sum.ground+=f.ground;sum.downIR+=f.downGround;sum.OLR+=f.Utop;f.heat.forEach((v,i)=>sum.heat[i]+=v);
  return {...f,lo:b.lo,hi:finite(b.hi)?b.hi:null};
 });
 return {...sum,SW:sw,IR:details,closure:sum.net-sum.ground-sum.heat.reduce((a,b)=>a+b,0),allCloudKg,uncondensedKg:inventoryKg===null?null:inventoryKg-allCloudKg};
}
export function h2oCompare(x){
 const clear=h2oColumn({...x,clouds:false}),cloud=h2oColumn(x);
 return {clear,cloud,delta:{ground:cloud.ground-clear.ground,net:cloud.net-clear.net,
   downIR:cloud.downIR-clear.downIR,heat:cloud.heat.map((v,i)=>v-clear.heat[i])}};
}
// Planck radiance omits common multiplicative frequency constants, which cancel
// in brightness-temperature inversion at each channel center.
export const photonB=(nu,T)=>1/Math.expm1(1.438776877*nu/T);
export const brightness=(nu,b)=>1.438776877*nu/Math.log1p(1/b);
// First-order NADIR diagnostic, not instrument response: black/constant-emissivity
// Lambert surface, zero incoming space, homogeneous isothermal thin cloud.
// HG forward contribution integrated over ground hemisphere with path attenuation.
// No cloud-to-cloud repeated scattering; report unscattered lower bound separately.
export function mcsNadir({channel,massKgM2,Ts,Tc,eps=1,steps=96}){
 const c=MCS[channel];if(!c||!(massKgM2>=0&&finite(massKgM2)&&Ts>0&&Tc>0&&eps>=0&&eps<=1&&Number.isInteger(steps)&&steps>0))throw RangeError('channel inputs');
 const {tau,w,g}=optical('co2',46e-6,massKgM2,c);
 const surf=eps*photonB(c.nu,Ts),B=photonB(c.nu,Tc),direct=surf*Math.exp(-tau);
 let sca=0;for(let i=0;i<steps;i++){
  const z=tau*(i+.5)/steps;let integ=0;
  for(let j=0;j<steps;j++){const u=(j+.5)/steps,HG=(1-g*g)/(1+g*g-2*g*u)**1.5;integ+=HG*Math.exp(-z/u)/steps;}
  sca+=w*surf*.5*integ*Math.exp(-(tau-z))*tau/steps;
 }
 const emitted=(1-w)*B*(-Math.expm1(-tau)),first=direct+sca+emitted;
 return {channel,nu:c.nu,tau,Qabs:c.Q*(1-w),direct,sca,emitted,first,TbClear:brightness(c.nu,surf),TbDirect:brightness(c.nu,direct),TbFirst:brightness(c.nu,first),
  // Radiative transfer maximum principle with no incident source hotter than max.
  TbMax:Math.max(Ts,Tc)};
}
