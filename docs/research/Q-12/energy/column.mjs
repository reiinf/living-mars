// Q12 research only. Pressure grid, conservative two-stream TOA/surface/layer fluxes and dry convection.
// Units pressure mbar, tau dimensionless, temperature K, flux W/m² (positive heating).
export const SIGMA=5.670374419e-8,G=3.71,CP=730,RCO2=188.92;
const check=(x,lo,hi,label)=>{if(!Number.isFinite(x)||x<lo||x>hi)throw RangeError(label);return x;};
const sum=a=>a.reduce((z,x)=>z+x,0), zeros=n=>Array(n).fill(0);
function weightsOf(n,weights){const w=weights??Array(n).fill(1/n);if(w.length!==n||w.some(x=>!Number.isFinite(x)||x<0)||Math.abs(sum(w)-1)>1e-10)throw Error('layer weights sum1');return w.slice();}
export function columnGeometry(p,n=4,{cp=CP,weights}={}){
 check(p,0,5000,'p mbar');check(cp,100,2000,'cp');if(!Number.isInteger(n)||n<1||n>64)throw RangeError('n');
 const w=weightsOf(n,weights);if(w.some(v=>v<=0))throw Error('positive layer mass');
 let lower=p;
 return w.map((fraction,i)=>{const upper=i===n-1?0:lower-p*fraction,mid=(lower+upper)/2,C=cp*100*p/G*fraction;
 const item={fraction,lowerMbar:lower,upperMbar:upper,midMbar:mid,massKgM2:C/cp,capacityJm2K:C};lower=upper;return item;});
}
// Same weak dry absorber as VIII/Q11; no blackbody-fit extrapolation beyond 6–100 mbar by default.
export function dryGain(p,{outside='flat'}={}){
 check(p,0,5000,'pCO2');if(p===0)return 1;
 const q=outside==='thin'?Math.min(p,100):Math.max(6,Math.min(100,p)),f=1+.75*.004*(100*q)**.4551;
 if(outside==='tail'){const z=586.2*.75/4/SIGMA,T=(z*f)**.25;return (T+.017*(p-q))**4/z;}
 if(outside==='flat'||outside==='thin')return f;
 throw RangeError('outside');
}
function aerosol(a,n,fallback){const {vis=0,ir=0,ssa=0,g=0,weights}=a??{};check(vis,0,100,'SW optical depth');check(ir,0,100,'LW optical depth');check(ssa,0,1,'single scattering albedo');check(g,-1,1,'scattering asymmetry');
 return {vis,ir,ssa,g,w:weightsOf(n,weights??fallback)};}
export function simpleSWSlab({tauVis,omega,g=0,mu=1}){check(mu,.01,1,'effective mu');const interact=-Math.expm1(-tauVis/mu);const r=interact*omega*(1-g)/2,a=interact*(1-omega);return {r,a,t:1-r-a};}
export function radiativeColumn(Ts,Tlayers,SW,pCO2,options={}){
 const n=Tlayers.length;if(n<1||n>64)throw Error('layers');
 check(Ts,0,600,'surface K');Tlayers.forEach(x=>check(x,0,600,'layer K'));check(SW,0,4000,'incident SW W/m²');
 const {albedo=.25,epsSurface=.98,gasGain=dryGain(pCO2,options),gasVis=0,mu=1,weights,slabSW=simpleSWSlab}=options,w=weightsOf(n,weights),dust=aerosol(options.dust,n,w),cloud=aerosol(options.cloud,n,w);
 check(albedo,0,1,'surface albedo');check(epsSurface,.01,1,'emissivity');check(gasVis,0,50,'gas SW tau');check(gasGain,1,1e2,'equivalent gas gain');
 // Gas optical-depth calibration by effective radiative equilibrium resistance.
 // With black surface/no SW absorption and layers in radiative equilibrium, D0/OLR = sum((1−t)/(1+t)).
 const lwT=w.map((f,i)=>{const res=(gasGain-1)*f;if(res>=1)throw Error('grey gas fit outside support; do not use');return (1-res)/(1+res)*Math.exp(-dust.ir*dust.w[i]-cloud.ir*cloud.w[i]);});
 const coeff=w.map((q,i)=>{const vd=dust.vis*dust.w[i],vc=cloud.vis*cloud.w[i],vg=gasVis*q,tau=vd+vc+vg,sc=vd*dust.ssa+vc*cloud.ssa;
  const rta=slabSW({tauVis:tau,omega:tau?sc/tau:0,g:sc?(vd*dust.ssa*dust.g+vc*cloud.ssa*cloud.g)/sc:0,mu});
  if(![rta.r,rta.t,rta.a].every(v=>Number.isFinite(v)&&v>=-1e-12)||Math.abs(rta.r+rta.t+rta.a-1)>1e-10)throw Error('SW slab violates energy conservation');
  return rta;});
 // Shortwave adding method: lower stack effective reflectance, then backward pass.
 const reflect=Array(n+1);reflect[0]=albedo;
 for(let i=0;i<n;i++){const {r,t}=coeff[i],den=1-r*reflect[i];if(den<1e-14)throw Error('perfectly reflecting closed cavity');reflect[i+1]=r+t*t*reflect[i]/den;}
 const ds=Array(n+1),us=Array(n+1);ds[n]=SW;
 for(let i=n-1;i>=0;i--){const {r,t}=coeff[i];ds[i]=t*ds[i+1]/(1-r*reflect[i]);}
 for(let i=0;i<=n;i++)us[i]=reflect[i]*ds[i];
 const absorbedSWsurface=ds[0]-us[0],absorbedSWlayers=coeff.map(({a},i)=>a*(ds[i+1]+us[i]));
 // Longwave two streams. Downward boundary is space (0). Reflection obeys Kirchhoff at ground.
 const dl=Array(n+1).fill(0),ul=Array(n+1).fill(0),B=Tlayers.map(t=>SIGMA*t**4);
 for(let i=n-1;i>=0;i--)dl[i]=lwT[i]*dl[i+1]+(1-lwT[i])*B[i];
 ul[0]=epsSurface*SIGMA*Ts**4+(1-epsSurface)*dl[0];
 for(let i=0;i<n;i++)ul[i+1]=lwT[i]*ul[i]+(1-lwT[i])*B[i];
 const netLWsurface=dl[0]-ul[0],netLWlayers=lwT.map((t,i)=>(1-t)*(ul[i]+dl[i+1]-2*B[i])),
 layerNet=absorbedSWlayers.map((v,i)=>v+netLWlayers[i]),surfaceNet=absorbedSWsurface+netLWsurface,asr=SW-us[n],olr=ul[n],residual=surfaceNet+sum(layerNet)-(asr-olr);
 return {surfaceNet,layerNet,asr,olr,reflectedSW:us[n],outgoingSW:us[n],absorbedSWsurface,absorbedSWlayers,netLWsurface,netLWlayers,residual,upSW:us,downSW:ds,upLW:ul,downLW:dl,swCoefficients:coeff,tauLW:lwT.map(t=>-Math.log(t)),gasGain};
}
export function sensible(Ts,Ta,p,{H=.09*p/6.36}={}){check(H,0,1e4,'W m−2 K−1');const upward=H*(Ts-Ta);return {upward,surface:-upward,atmosphere:upward};}
// Pool adjacent unstable dry parcels into equal potential T. Exactly conserves mass-weighted cp*T.
// No heat exchanged with surface, no pressure or gas changes.
export function convectiveAdjustment(T,geometry,{cp=CP,Rgas=RCO2}={}){
 if(T.length!==geometry.length)throw Error('geometry');const k=Rgas/cp;
 const a=geometry.map((b,i)=>{check(T[i],0,600,'temperature');check(b.massKgM2,1e-30,1e9,'layer mass');const x=b.midMbar/geometry[0].lowerMbar;
 return {i,j:i,h:b.capacityJm2K*T[i],c:b.capacityJm2K*x**k};});
 let stack=[];for(const q of a){stack.push(q);while(stack.length>=2){const z=stack.at(-1),v=stack.at(-2);if(v.h/v.c<=z.h/z.c+1e-11)break;
 stack.pop();stack.pop();stack.push({i:v.i,j:z.j,h:v.h+z.h,c:v.c+z.c});}}
 const out=T.slice();for(const q of stack)for(let i=q.i;i<=q.j;i++)out[i]=q.h/q.c*(geometry[i].midMbar/geometry[0].lowerMbar)**k;
 const before=sum(T.map((t,i)=>t*geometry[i].capacityJm2K)),after=sum(out.map((t,i)=>t*geometry[i].capacityJm2K));
 return {T:out,deltaJm2:after-before,adjustedLayers:out.filter((t,i)=>Math.abs(t-T[i])>1e-10).length};
}
