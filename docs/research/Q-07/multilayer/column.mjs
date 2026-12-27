// Q-07 finite volume soil. SI; H referenced to solid water at 273.15 K.
// Unit footprint = one square metre, T is kelvin. No IO in this module.
export const K=Object.freeze({T0:273.15,LF:334000,LS:2834000,LV:2500000,Rv:461.5,R:8.314462618,sigma:5.670374419e-8,day:86400,sol:88775,MW:.01801528});
const A=21.1/.233, arr=n=>new Float64Array(n), nn=x=>Number.isFinite(x)&&x>=0, pos=x=>x>0&&Number.isFinite(x), f01=x=>nn(x)&&x<=1;
const clamp=(x,a,b)=>Math.max(a,Math.min(b,x));
export const DEFAULT=Object.freeze({gamma:270,alpha:3.93e-8,topDz:.008,growth:1.26,maxDz:.075,refine:1,
 porosity:.4,maxFill:.95,D600:1.5e-4,surfacePath:.01,phasePath:.002,permeability:1,burialM:0,
 albedo:.25,emissivity:.95,cpAir:740,drag:.002,wind:3,skyEmissivity:.30,transmission:.65,airSwingK:0,airPeakHour:14.5});
export function grid(site,options={}){
 const p={...DEFAULT,...options};
 for(const k of Object.keys(options))if(!(k in DEFAULT))throw Error('unknown grid parameter '+k);
 if(![site.C,site.dryMoles,p.gamma,p.alpha,p.topDz,p.maxDz,p.phasePath,p.surfacePath].every(pos)||
 ![site.water,site.salt,p.D600,p.permeability,p.cpAir,p.drag,p.wind,p.airSwingK,p.burialM].every(nn)||
 ![p.porosity,p.maxFill,p.albedo,p.emissivity,p.transmission,p.skyEmissivity].every(f01)||p.porosity<=0||p.maxFill<=0||p.maxFill>=1||!Number.isInteger(p.refine)||p.refine<1||p.refine>12||p.growth<1||!Number.isFinite(p.growth))throw RangeError('grid parameters');
 const cv=p.gamma/Math.sqrt(p.alpha),k=p.gamma*Math.sqrt(p.alpha),D=site.C/cv;
 if(!(p.burialM<D))throw RangeError('initial reservoir depth exceeds column');
 const edges=[];let z=0,dz=p.topDz;
 while(z<D-1e-12){
  const b=Math.min(D-z,dz),d=(D-z-b<.35*b)?D-z:b;
  for(let j=0;j<p.refine;j++)edges.push(d/p.refine);
  z+=d;dz=Math.min(dz*p.growth,p.maxDz);if(edges.length>800)throw RangeError('unbounded grid');
 }
 const n=edges.length,dx=Float64Array.from(edges),C=arr(n),salt=arr(n),ice=arr(n),mid=arr(n),phiV=arr(n),maxCond=arr(n),face=arr(n-1);
 let left=0;for(let i=0;i<n;i++){mid[i]=left+dx[i]/2;left+=dx[i];C[i]=cv*dx[i];const wetDx=Math.max(0,Math.min(dx[i],left-p.burialM));salt[i]=site.salt*wetDx/(D-p.burialM);ice[i]=site.water*wetDx/(D-p.burialM);
  phiV[i]=dx[i]*p.porosity;maxCond[i]=phiV[i]*p.maxFill*917;
  if(ice[i]>maxCond[i])throw RangeError('ice exceeds pore volume');if(i)face[i-1]=k/(mid[i]-mid[i-1]);}
 const skinG=2*k/dx[0],fourierLimit=Math.min(...C.map((c,i)=>c/((i?face[i-1]:skinG)+(i+1<n?face[i]:0))));
 return Object.freeze({site:{...site},p:Object.freeze(p),n,dx,C,salt,ice,mid,phiV,maxCond,face,k,D,cv,skinG,fourierLimit});
}
export function initial(g,T){if(!pos(T))throw RangeError('opening T');return {E:g.C.map(c=>c*(T-K.T0)),m:g.ice.slice(),v:arr(g.n+1),T:g.C.map(()=>T),l:arr(g.n)};}
export function clone(s){return Object.fromEntries(Object.entries(s).map(([k,a])=>[k,a.slice()]));}
const sum=a=>a.reduce((x,y)=>x+y,0);
export const mass=s=>sum(s.m)+sum(s.v);
export const energy=s=>sum(s.E)+K.LS*sum(s.v);
function capPerSalt(P){if(P>611.657)return Infinity;if(!(P>0))return 0;
 const inv=(K.LV/273.16+K.LF/K.T0-K.Rv*Math.log(P/611.657))/K.LS;
 const dep=K.T0-1/inv;return dep>=21.1?0:dep<=0?Infinity:A/dep-1;}
const frac=(s,l)=>s>0?Math.min(.233,s/(s+l)):0;
// Analytic enthalpy-constrained brine partition. Pressure restricts NEW melting.
function liquid(e,c,m,s,prev,u){
 if(m<=0)return 0;const hi=Math.min(m,Math.max(prev,u===Infinity?Infinity:u*s));
 if(hi<=0||e<=-(s?21.1:0)*c)return 0;if(e>=-A*frac(s,hi)*c+K.LF*hi)return hi;
 if(!s)return clamp(e/K.LF,0,hi);const pl=(e+21.1*c)/K.LF;
 if(pl<=s*(1-.233)/.233)return clamp(pl,0,hi);
 const b=K.LF*s-e, cc=-s*(e+c*A), disc=Math.sqrt(Math.max(0,b*b-4*K.LF*cc));
 return clamp(b>=0?-2*cc/(b+disc):(disc-b)/(2*K.LF),0,hi);
}
function eq(g,s,i,pc){const l=liquid(s.E[i],g.C[i],s.m[i],g.salt[i],s.l[i],pc);s.l[i]=l;s.T[i]=K.T0+(s.E[i]-K.LF*l)/g.C[i];}
const sat=(T,L)=>611.657*Math.exp(L/K.Rv*(1/273.16-1/T));
function eqRho(T,l,s,cap,hasIce){const liq=l>1e-15||(!hasIce&&cap>0&&T>=K.T0-A*frac(s,0));
 const L=liq?K.LV:K.LS,aw=liq?Math.exp(-K.LF/K.Rv*(1/(K.T0-A*frac(s,l))-1/K.T0)):1;
 return aw*sat(T,L)/(K.Rv*T);}
export function snapshot(g,s){return {waterKgM2:mass(s),saltKgM2:sum(g.salt),storedJm2:energy(s),headVaporKgM2:s.v[g.n],
 iceKgM2:sum(s.m)-sum(s.l),liquidKgM2:sum(s.l),vaporKgM2:sum(s.v),openLiquidKgM2:null,
 layers:Array.from({length:g.n},(_,i)=>({fromM:g.mid[i]-g.dx[i]/2,toM:g.mid[i]+g.dx[i]/2,
  capacityJm2K:g.C[i],temperatureK:s.T[i],iceKgM2:s.m[i]-s.l[i],brineWaterKgM2:s.l[i],poreVaporKgM2:s.v[i],
  saltKgM2:g.salt[i],dissolvedSaltKgM2:Math.min(g.salt[i],s.l[i]*.233/.767),
  condensedStoredJm2:s.E[i],storedJm2:s.E[i]+K.LS*s.v[i]}))};}
export function ledger(g,trace=false){return {dt:0,swAbsJ:0,lwAbsDownJ:0,lwUpJ:0,sensibleJ:0,bottomJ:0,imposedTestJ:0,surfaceNetJ:0,
 meltKg:0,freezeKg:0,sublimateKg:0,depositIceKg:0,evaporateKg:0,condenseKg:0,
 headFromPoresKg:0,headToPoresKg:0,maxEndPressureExcess:0,maxPoreVaporDryRatio:0,
 ...(trace?{heatFaceJ:arr(g.n-1),vaporFaceKg:arr(g.n),condToVaporKg:arr(g.n)}:{})};}
export function workspace(g){const b={};for(const f of ['old','qa','qb','fa','fb','G','cap','rhoEq','ge','hi','lo','rhs','diag','solution','clampFlag','localT'])b[f]=arr(g.n+1);return b;}
// Massless, finite-temperature top skin; default insulated bottom. Optional bottomW is an independently supplied signed boundary flux. Net signed test flux is
// an alternative boundary exclusively for manufactured dry conduction tests.
function skin(g,y,f){if(f.testNet!==undefined)return y+f.testNet/g.skinG;
 const e=g.p.emissivity,b=(1-g.p.albedo)*f.sw +e*f.lw+f.h*f.airK+g.skinG*y;let t=y;
 for(let j=0;j<7;j++){const t3=t*t*t, dx=(b-(f.h+g.skinG+e*K.sigma*t3)*t)/(f.h+g.skinG+4*e*K.sigma*t3);t+=dx;if(Math.abs(dx)<1e-10)break;}return t;}
export const surfaceK=(g,s,f)=>skin(g,s.T[0],f);
function flux(g,s,f,q,face){const ts=skin(g,s.T[0],f);let qin=g.skinG*(ts-s.T[0]);
 for(let i=0;i<g.n;i++){const out=i+1<g.n?g.face[i]*(s.T[i]-s.T[i+1]):-(f.bottomW??0);q[i]=qin-out;face[i]=out;qin=out;}return ts;}
const addPhase=(b,d)=>{if(d>0)b.meltKg+=d;else b.freezeKg-=d;};
function heat(g,s,f,dt,b,w,u){
 const n=g.n,N=Math.ceil(dt/(.88*g.fourierLimit)),h=dt/N;
 for(let sub=0;sub<N;sub++){
  const t0=flux(g,s,f,w.qa,w.fa);
  for(let i=0;i<n;i++){w.old[i]=s.E[i];w.localT[i]=s.l[i];s.E[i]+=w.qa[i]*h;eq(g,s,i,u);}
  const t1=flux(g,s,f,w.qb,w.fb);
  for(let i=0;i<n;i++){s.E[i]=w.old[i]+.5*h*(w.qa[i]+w.qb[i]);s.l[i]=w.localT[i];eq(g,s,i,u);addPhase(b,s.l[i]-w.localT[i]);
   if(i<n-1&&b.heatFaceJ)b.heatFaceJ[i]+=.5*h*(w.fa[i]+w.fb[i]);}
  b.bottomJ+=h*(f.bottomW??0);
  if(f.testNet!==undefined){b.imposedTestJ+=h*f.testNet;b.surfaceNetJ+=h*f.testNet;}
  else{const sw=h*(1-g.p.albedo)*f.sw,down=h*g.p.emissivity*f.lw,up=h*g.p.emissivity*K.sigma*(t0**4+t1**4)*.5,sensible=h*f.h*(f.airK-(t0+t1)*.5);
   b.swAbsJ+=sw;b.lwAbsDownJ+=down;b.lwUpJ+=up;b.sensibleJ+=sensible;b.surfaceNetJ+=sw+down-up+sensible;}
 }}
const diffusivity=(g,T,P)=>g.p.D600*g.p.permeability*Math.min(600/P*(T/200)**1.5,3*Math.sqrt(T/200));
// Implicit finite-volume pore-gas solve. Reactions bounded by available donor
// and actual pore filling; opposing transfer cannot consume the head twice.
function vapor(g,s,f,dt,b,w,cap){
 const n=g.n,p=g.p,P=f.pressurePa,vd=w.cap;
 if(!p.permeability||!p.D600)return;
 let prevD=0,poreMoles=0;
 for(let i=0;i<n;i++){
  const T=s.T[i],m=s.m[i],l=s.l[i],ice=m-l,pore=g.phiV[i]-(ice/917+l/1000);
  if(!(pore>0))throw Error('no connected pore volume');vd[i]=pore;poreMoles+=P*pore/(K.R*T);
  const open=pore/g.phiV[i],D=diffusivity(g,T,P)*open**1.5;
  if(i)w.G[i-1]=dt/(.5*g.dx[i-1]/prevD+.5*g.dx[i]/D);prevD=D;
  const isL=l>1e-15||(m===0&&cap>0&&T>=K.T0-A*frac(g.salt[i],0));
  const ce=eqRho(T,l,g.salt[i],cap,ice>0),L=isL?K.LV:K.LS,dcdt=Math.max(0,ce*(L/(K.Rv*T*T)-1/T));
  // volumetric area parameter fixed independently of grid count
  const raw=dt*D*(g.dx[i]/p.phasePath)/p.phasePath;
  w.ge[i]=raw/(1+raw*dcdt*L/g.C[i]); w.rhoEq[i]=ce;
  w.hi[i]=m;w.lo[i]=Math.min(0,m-g.maxCond[i]);w.clampFlag[i]=0;
 }
 const D0=diffusivity(g,s.T[0],P)*(vd[0]/g.phiV[0])**1.5;
 w.G[n-1]=dt/(.5*g.dx[0]/D0+p.surfacePath/diffusivity(g,f.airK,P));
 const headMoles=g.site.dryMoles-poreMoles;if(!(headMoles>0))throw Error('finite dry parcel cannot fill pores at prescribed pressure');
 vd[n]=headMoles*K.R*f.airK/P; // split original dry moles once; head is outside the soil
 // Reversed tridiagonal order: bottom, ..., soil surface, mixed head.
 const nr=j=>j===n?n:n-1-j, jjLink=j=>j===n-1?w.G[n-1]:w.G[n-2-j];
 let solved=false;
 for(let it=0;it<2*n+8;it++){
  for(let j=0;j<=n;j++){
   const i=nr(j),gl=j?jjLink(j-1):0,gr=j<n?jjLink(j):0;
   const ge=i===n||w.clampFlag[i]!==0?0:w.ge[i];
   w.diag[j]=vd[i]+gl+gr+ge;w.rhs[j]=s.v[i]+(i===n?0:w.clampFlag[i]>0?w.hi[i]:w.clampFlag[i]<0?w.lo[i]:ge*w.rhoEq[i]);
   if(j){const mult=gl/w.diag[j-1];w.diag[j]-=mult*gl;w.rhs[j]+=mult*w.rhs[j-1];}
  }
  for(let j=n;j>=0;j--){const i=nr(j);w.solution[i]=(w.rhs[j]+(j<n?jjLink(j)*w.solution[nr(j+1)]:0))/w.diag[j];}
  let changed=false;
  for(let i=0;i<n;i++){const req=w.ge[i]*(w.rhoEq[i]-w.solution[i]),t=req>w.hi[i]+1e-16?1:req<w.lo[i]-1e-16?-1:0;
   if(t!==w.clampFlag[i]){changed=true;w.clampFlag[i]=t;}}
  if(!changed){solved=true;break;}
 }
 if(!solved)throw Error('vapor active set did not converge');
 for(let i=0;i<n;i++){
  const x=clamp(w.ge[i]*(w.rhoEq[i]-w.solution[i]),w.lo[i],w.hi[i]); // + vaporization
  const l=s.l[i],m=s.m[i],ice=m-l,isL=l>0||(ice<=0&&cap>0&&s.T[i]>=K.T0-A*frac(g.salt[i],0));
  const dl=x>=0?Math.min(x,l):isL?x:0; // + liquid evaporated, - condensed
  if(dl>=0)b.evaporateKg+=dl;else b.condenseKg-=dl;
  if(x-dl>=0)b.sublimateKg+=x-dl;else b.depositIceKg-=x-dl;
  s.m[i]-=x;s.E[i]-=K.LS*x;s.l[i]=l-dl;eq(g,s,i,cap);addPhase(b,s.l[i]-(l-dl));
  s.v[i]=vd[i]*w.solution[i];b.maxPoreVaporDryRatio=Math.max(b.maxPoreVaporDryRatio,w.solution[i]*K.Rv*s.T[i]/P);
  if(b.condToVaporKg)b.condToVaporKg[i]+=x;
  if(i<n-1&&b.vaporFaceKg)b.vaporFaceKg[i]+=w.G[i]*(w.solution[i]-w.solution[i+1]);
 }
 const toHead=w.G[n-1]*(w.solution[0]-w.solution[n]);
 if(b.vaporFaceKg)b.vaporFaceKg[n-1]+=toHead;
 if(toHead>=0)b.headFromPoresKg+=toHead;else b.headToPoresKg-=toHead;
 s.v[n]=vd[n]*w.solution[n];b.maxEndPressureExcess=Math.max(b.maxEndPressureExcess,w.solution[n]*K.Rv*f.airK/P);
}
export function check(s,g){
 for(let i=0;i<g.n;i++)if(!(Number.isFinite(s.m[i])&&s.m[i]>=-1e-12&&s.m[i]<=g.maxCond[i]+1e-9&&s.l[i]>=-1e-13&&s.l[i]<=s.m[i]+1e-10&&s.T[i]>=90&&s.T[i]<420&&s.v[i]>=-1e-12&&Number.isFinite(s.v[i])))throw Error('layer domain '+JSON.stringify([i,s.T[i],s.m[i],s.l[i],s.v[i]]));if(!(s.v[g.n]>=-1e-12&&Number.isFinite(s.v[g.n])))throw Error('head domain');
}
// Mutates exactly this scenario's state for speed. Forcing held at midpoint.
export function step(g,s,f,dt,b=ledger(g),w=workspace(g)){
 if(!(pos(dt)&&dt<=86400&&pos(f.pressurePa)&&pos(f.airK)&&nn(f.h)&&nn(f.sw)&&nn(f.lw))||('testNet' in f&&!Number.isFinite(f.testNet))||('bottomW' in f&&!Number.isFinite(f.bottomW)))throw RangeError('invalid forcing or step');
 const pc=capPerSalt(f.pressurePa);
 heat(g,s,f,dt*.5,b,w,pc);if(g.site.water>0)vapor(g,s,f,dt,b,w,pc);heat(g,s,f,dt*.5,b,w,pc);b.dt+=dt;return b;
}
export function directionForcing(g,{toa,airK,pressurePa,molarMassG=43.5,swDown,lwDown,h}){
 const sw=swDown??g.p.transmission*toa,lw=lwDown??g.p.skyEmissivity*K.sigma*airK**4;
 return {sw,lw,airK,pressurePa,h:h??pressurePa*molarMassG/(1000*K.R*airK)*g.p.cpAir*g.p.drag*g.p.wind};
}
