
import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';
const here=path.dirname(fileURLToPath(import.meta.url));
export const project=[process.env.MARS_Q12_ROOT,path.resolve(here,'../../../..'),path.resolve(here,'../mars-live-q11')].filter(Boolean).find(p=>fs.existsSync(path.join(p,'docs/research/Q-11/carbon/twolayer.mjs')));
if(!project)throw Error('missing Q11 frozen research checkout');
const q11base=path.join(project,'docs/research/Q-11/carbon'),q11file=path.join(q11base,'twolayer.mjs');
if(createHash('sha256').update(fs.readFileSync(q11file)).digest('hex')!=='b41b90cb21e3193764618fa56865d371ecaa020c8bbce9bcfeb005d1ea458024')throw Error('Q11 thermal source differs');
export const Q11=await import(pathToFileURL(q11file).href);
const radpath=[path.resolve(here,'../energy/column.mjs'),path.resolve(here,'../mars-q12-energy/column.mjs')].find(p=>fs.existsSync(p));if(!radpath)throw Error('missing Q12-energy column');
export const {radiativeColumn}=await import(pathToFileURL(radpath).href);
const dustPath=[path.resolve(here,'../dust/dust.mjs'),path.resolve(here,'../mars-q12-dust/dust.mjs')].find(p=>fs.existsSync(p));if(!dustPath)throw Error('missing Q12-dust slab');
const {slabSW}=await import(pathToFileURL(dustPath).href);
const {G,L,CP,TR,DAY,YEAR,init2,step2,pp,parts,tf,caps,sumQ,sun}=Q11;
const NLEV=2,M=3,W=[.5,.5],TH=[.75**(-189/CP),.25**(-189/CP)],mc=p=>100*p/G*CP,{min,max,abs}=Math;
const ary=()=>new Float64Array(M),mat=()=>new Float64Array(M*M),pAt=(x,b,n)=>(x+b)*x/(x+n);
const add3=(a,b)=>{for(let j=0;j<M;j++)a[j]+=b[j];};
function invertApply(A,B){
 // Solve augmented small local block; B is 4 right hand sides (matrix upper block + rhs).
 const n=3,w=7,z=new Float64Array(n*w);
 for(let i=0;i<n;i++){for(let j=0;j<n;j++)z[i*w+j]=A[i*n+j];for(let j=0;j<4;j++)z[i*w+n+j]=B[i*4+j];}
 for(let i=0;i<n;i++){
  let p=i;for(let j=i+1;j<n;j++)if(abs(z[j*w+i])>abs(z[p*w+i]))p=j;
  if(abs(z[p*w+i])<1e-14)throw Error('singular energy block');
  if(p!==i)for(let k=i;k<w;k++){let a=z[i*w+k];z[i*w+k]=z[p*w+k];z[p*w+k]=a;}
  const d=z[i*w+i];for(let k=i;k<w;k++)z[i*w+k]/=d;
  for(let j=0;j<n;j++)if(j!==i){const f=z[j*w+i];for(let k=i;k<w;k++)z[j*w+k]-=f*z[i*w+k];}
 }
 const C=new Float64Array(12);for(let i=0;i<n;i++)for(let j=0;j<4;j++)C[i*4+j]=z[i*w+n+j];return C;
}
export function init3(mola,q,cfg={}){
 const c0={depthScale:2,iceInertia:800,D0:.015,Dpower:1,heatExchangeAt6:.09,convTimeHours:6,stableMixWm2K:0,legacySW:.08,dust:{vis:0,ir:0,ssa:.93,weights:W},cloud:{vis:0,ir:0,ssa:.99,weights:W},...cfg};
 const s=init2(mola,q,c0);s.c={...s.c,...c0};
 s.layer=Array.from({length:s.N},()=>Float64Array.from([195,185]));s.capP=sumQ(q);
 s.terms=Array.from({length:s.N},()=>({base:ary(),M:mat(),sw:ary(),T:ary(),g:ary(),A:mat(),rhs:ary(),G:mat(),y:ary(),L:ary(),U:ary()}));
 s.lastFlux=null;s.maxClosure=0;s.maxLocal=0;s.maxME=0;s.maxPressureMatch=0;s.maxDNet=0;s.maxSensFlux=0;s.airSourceEnergy=0;s.maxUnstableK=0;s.maxFrostMismatch=0;s.stepEnergy=0;
 return s;
}
export function replaceAir3(s,q){const p=sumQ(q),E=mc(p-s.capP)*s.bands.reduce((a,g,i)=>a+g.w*g.pFactor*(W[0]*(s.layer[i][0]-TR)+W[1]*(s.layer[i][1]-TR)),0);s.airSourceEnergy+=E;s.capP=p;s.q={...q};return E;}
function gain(p,c){
 // Keep Q11 exact pressure optical relation, not the energy stand's different cutoff in low/thick.
 const tau0=.004*600**.4551,tau100=.004*10000**.4551;
 const tau=p<=6?tau0*(p/6):p<=100?.004*(100*p)**.4551:tau100+(c.tauHi-tau100)*min(1,(p-100)/100);
 return 1+.75*tau;
}
function prepare(s,inc,p,P,dt,heat,wv,ls){
 const {c,N,bands,cols}=s,D=c.D0*(P/6.36)**c.Dpower;
 for(let i=0;i<N;i++){
  const g=bands[i],col=cols[i],b=s.terms[i],{K,C,T}=col;
  const f=col.m/(col.m+1),albedo=col.ab*(1-f)+col.ai*f,eps=.96*(1-f)+col.ei*f;
  const localOpts=typeof c.optics==='function'?c.optics({ls,lat:g.lat,pMbar:P*g.pFactor,midDay:s.day+.5*c.dt}):{};
  const dust=localOpts.dust??c.dust,cloud=localOpts.cloud??c.cloud;
  // Pressure partial at local altitude as opposed to a shared atmosphere cap mass.
  const localP=p*g.pFactor,top=inc.S[i],actualSW=c.legacySW==null?top:0;
  b.opts={dust,cloud,albedo,epsSurface:eps,gasGain:gain(p,c),weights:W,slabSW,mu:.5};
  b.actualSW=actualSW;b.localP=localP;b.top=top;b.legacySW=c.legacySW;
  const rad=(a,t1,t2)=>radiativeColumn(a,[t1,t2],actualSW,localP,b.opts);
  const F=rad(0,0,0),raw=[F.surfaceNet,...F.layerNet];b.base.set(raw);
  if(c.legacySW!=null){const sw=top*(1-albedo),ww=c.legacySW;b.base[0]+=(1-ww)*sw;b.base[1]+=W[0]*ww*sw;b.base[2]+=W[1]*ww*sw;b.legacyASR=sw;}
  for(let j=0;j<M;j++){
   const v=[0,0,0];v[j]=200;const r=rad(...v),a=[r.surfaceNet,...r.layerNet];for(let k=0;k<M;k++)b.M[k*M+j]=(a[k]-raw[k])/200**4;
  }
  for(let j=C.length-1;j>=1;j--)col.h[j]=(C[j]/dt*T[j]+(K[j]??0)*(col.h[j+1]??0))/col.den[j];
  b.Cs=C[0]+(c.phase?CP*col.m:0);b.J=K[0]*col.h[1]+b.Cs/dt*T[0]+heat+wv(i)-(c.phase?L/dt*col.m:0);b.H=c.heatExchangeAt6*(P*g.pFactor/6.36);
  b.Ca0=mc(P)*g.pFactor;const kf=u=>D*(1-u*u)/2;
  for(let j=1;j<M;j++){b.L[j]=i?kf(g.u)/((g.u+g.v-bands[i-1].u-bands[i-1].v)/2)/g.w*W[j-1]:0;b.U[j]=i+1<N?kf(g.v)/((bands[i+1].u+bands[i+1].v-g.u-g.v)/2)/g.w*W[j-1]:0;}
  b.T.set([T[0],...s.layer[i]]);
 }
}
function calcFlux(s,i,b,T,dt){
 const H=b.H,net=ary();for(let j=0;j<M;j++){net[j]=b.base[j];for(let k=0;k<M;k++)net[j]+=b.M[j*M+k]*T[k]**4;}
 const sens=H*(T[0]-T[1]);net[0]-=sens;net[1]+=sens;
 // Upward convective flux only when dry potential temperature lower>upper. Relaxation time fixed before tests;
 // a finite stable sensible mixing (optional) is separate. Exact shared flux with opposite signs.
 const unstable=TH[0]*T[1]-TH[1]*T[2],K=b.CaNew*.5/(s.c.convTimeHours*3600),conv=K*max(unstable,0),stable=s.c.stableMixWm2K*(T[1]-T[2]);
 net[1]-=conv+stable;net[2]+=conv+stable;
 const d=[0,0,0];for(let j=1;j<M;j++)d[j]=b.L[j]*((s.terms[i-1]?.T[j]??T[j])-T[j])+b.U[j]*((s.terms[i+1]?.T[j]??T[j])-T[j]);
 return {net,conv,stable,sens,d,unstable};
}
export function step3(s,{heatW=0,latentH2OW_m2=null}={}){
 const {q,c,N,bands,cols}=s,dt=c.dt*DAY,{b:qb,n}=parts(q),P0=sumQ(q),p=pp(q),Qmax=q.co2+caps(s).reduce((a,b)=>a+b,0),inc=sun(bands,s.ix,c.orbit,c.dt);
 if(!Number.isFinite(heatW)||abs(P0-s.capP)>1e-8||latentH2OW_m2&&latentH2OW_m2.length!==N)throw Error('bad boundary');
 const wv=i=>latentH2OW_m2?.[i]??0;prepare(s,inc,p,P0,dt,heatW,wv,inc.ls);
 let trans=0;
 function demand(x){
  const px=pAt(x,qb,n);
  for(let i=0;i<N;i++){const b=s.terms[i],f=bands[i].pFactor;b.floor=c.phase?tf(px*f):0;b.CaNew=mc(x+qb)*f;}
  for(let outer=0;outer<12;outer++){
   let conv=false;
   for(let it=0;it<55;it++){
    for(let i=0;i<N;i++){
     const b=s.terms[i],T=b.T,col=cols[i],g=bands[i],F=calcFlux(s,i,b,T,dt),A=b.A,r=b.rhs;
     const tF=Float64Array.from(T);tF[0]=b.floor;const Ff=calcFlux(s,i,b,tF,dt),gF=(b.Cs/dt+col.kg)*b.floor-Ff.net[0]-b.J;
     b.on=c.phase&&gF>0;
     for(let j=0;j<M;j++)for(let k=0;k<M;k++)A[j*M+k]=-4*b.M[j*M+k]*T[k]**3;
     A[0]+=b.Cs/dt+col.kg+b.H;A[1]-=b.H;A[3]-=b.H;A[4]+=b.H;
     const Cmix=F.unstable>0?b.CaNew*.5/(c.convTimeHours*3600):0,V1=Cmix*TH[0]+c.stableMixWm2K,V2=Cmix*TH[1]+c.stableMixWm2K;
     A[4]+=V1;A[5]-=V2;A[7]-=V1;A[8]+=V2;
     b.g[0]=(b.Cs/dt+col.kg)*T[0]-F.net[0]-b.J;
     for(let j=1;j<M;j++){A[j*M+j]+=b.CaNew*W[j-1]/dt+b.L[j]+b.U[j];b.g[j]=(b.CaNew*(T[j]-TR)-b.Ca0*(s.layer[i][j-1]-TR))*W[j-1]/dt-F.net[j]-F.d[j]-trans*g.pFactor*W[j-1];}
     // Linearized full residual uses the two neighboring old values; cancel neighbors to build block RHS.
     for(let j=0;j<M;j++){let v=-b.g[j];for(let k=0;k<M;k++)v+=A[j*M+k]*T[k];v-=b.L[j]*(s.terms[i-1]?.T[j]??0)+b.U[j]*(s.terms[i+1]?.T[j]??0);r[j]=v;}
     if(b.on){A[0]=1;A[1]=0;A[2]=0;r[0]=b.floor;}
     if(i>0){const prev=s.terms[i-1];for(let j=0;j<M;j++){const l=b.L[j];for(let k=0;k<M;k++)A[j*M+k]+=l*prev.G[j*M+k];r[j]+=l*prev.y[j];}}
     const aug=new Float64Array(12);for(let j=0;j<M;j++){aug[j*4+j]=-b.U[j];aug[j*4+3]=r[j];}
     const z=invertApply(A,aug);for(let j=0;j<M;j++){for(let k=0;k<M;k++)b.G[j*M+k]=z[j*4+k];b.y[j]=z[j*4+3];}
    }
    let err=0;
    for(let i=N-1;i>=0;i--){const b=s.terms[i],right=s.terms[i+1]?.T;for(let j=0;j<M;j++){let t=b.y[j];if(right)for(let k=0;k<M;k++)t-=b.G[j*M+k]*right[k];err=max(err,abs(t-b.T[j]));b.T[j]=t;}}
    if(err<3e-9){conv=true;break;}
   }
   if(!conv)throw Error('vertical active-set solve failed');
   let dq=0,newTrans=0;
   for(let i=0;i<N;i++){const b=s.terms[i],T=b.T,col=cols[i],g=bands[i],F=calcFlux(s,i,b,T,dt),v=(b.Cs/dt+col.kg)*T[0]-F.net[0]-b.J,mNew=c.phase?(b.on?max(0,v*dt/L):0):col.m,dm=mNew-col.m;
    s.Dm[i]=dm;dq+=G/100*g.w*dm;newTrans-=g.w*CP*dm*(T[0]-TR)/dt;}
   if(abs(newTrans-trans)<2e-10)return dq;trans=newTrans;
  }
  throw Error('vertical sensible iteration failed');
 }
 let x=q.co2,dem=demand(x);
 if(c.phase&&abs(dem)>1e-12){let lo=1e-10,hi=Qmax;for(let j=0;j<52;j++){const f=x+dem-q.co2;if(abs(f)<2e-12)break;if(f>0)hi=x;else lo=x;const t=x-f;x=j<12&&t>lo&&t<hi?t:(lo+hi)/2;dem=demand(x);}if(abs(x+dem-q.co2)>1e-9)throw Error('phase bracket');}
 const F={absorbed:0,olr:0,dEground:0,dEair:0,dEice:0,latentCO2:0,latentH2O:0,sensiblePhase:0,sensibleSurface:0,diff:0,conv:0,heat:heatW};let dQ=0;
 s.lastBand??=new Float64Array(N);
 for(let i=0;i<N;i++){
  const b=s.terms[i],T=b.T,g=bands[i],col=cols[i],fl=calcFlux(s,i,b,T,dt),dm=s.Dm[i],m0=col.m,oT=col.T[0];
  const rad=radiativeColumn(T[0],Array.from(T.slice(1)),b.actualSW,b.localP,b.opts),asr=b.legacySW!=null?b.legacyASR:rad.asr,olr=rad.olr;
  let Eg=0,Ea=0;for(let j=0;j<col.C.length;j++){let next=j?col.h[j]+col.r[j]*col.T[j-1]:T[0];Eg+=col.C[j]*(next-col.T[j]);col.T[j]=next;}
  const Ei=CP*((m0+dm)*(T[0]-TR)-m0*(oT-TR)),sPhase=CP*dm*(T[0]-TR)/dt;
  const rg=Eg+Ei-L*dm-(fl.net[0]+heatW+wv(i)+sPhase)*dt;s.maxLocal=max(s.maxLocal,abs(rg));
  for(let j=1;j<M;j++){const d=(b.CaNew*(T[j]-TR)-b.Ca0*(s.layer[i][j-1]-TR))*W[j-1];Ea+=d;
   const r=d-(fl.net[j]+fl.d[j]+trans*g.pFactor*W[j-1])*dt;s.maxLocal=max(s.maxLocal,abs(r));s.layer[i][j-1]=T[j];}
  if(!Array.from(T).every(t=>t>40&&t<500)||col.m+dm<0)throw Error('range');
  col.m+=dm;dQ+=G/100*g.w*dm;s.air[i]=W[0]*T[1]+W[1]*T[2];s.lastBand[i]=olr;
  for(const [k,v] of Object.entries({absorbed:asr,olr,dEground:Eg,dEair:Ea,dEice:Ei,latentCO2:L*dm,latentH2O:wv(i),sensiblePhase:sPhase,sensibleSurface:fl.sens,diff:fl.d[1]+fl.d[2],conv:fl.conv}))F[k]+=g.w*v;
  s.maxUnstableK=max(s.maxUnstableK,max(0,fl.unstable));if(col.m>1e-6)s.maxFrostMismatch=max(s.maxFrostMismatch,abs(T[0]-tf(pAt(x,qb,n)*g.pFactor)));
 }
 q.co2-=dQ;s.capP=sumQ(q);s.maxPressureMatch=max(s.maxPressureMatch,abs(q.co2-x));s.maxME=max(s.maxME,abs(q.co2+caps(s).reduce((a,b)=>a+b,0)-Qmax));s.maxDNet=max(s.maxDNet,abs(F.diff));s.maxSensFlux=max(s.maxSensFlux,abs(trans+F.sensiblePhase));
 const residual=F.dEground+F.dEair+F.dEice-F.latentCO2-(F.absorbed+heatW+F.latentH2O-F.olr)*dt;s.maxClosure=max(s.maxClosure,abs(residual));s.stepEnergy+=residual;s.lastFlux={...F,residual,latentCO2Wm2:F.latentCO2/dt};s.ix++;s.day+=c.dt;
 return inc.ls;
}
export function state3(s){return {day:s.day,PdryMbar:sumQ(s.q),pCO2Mbar:pp(s.q),weights:W,pressureCenters:[.75,.25],band:s.bands.map((g,i)=>({lat:g.lat,PdryMbar:sumQ(s.q)*g.pFactor,T_ground_K:s.cols[i].T[0],T_air_layers_K:Array.from(s.layer[i]),CO2ice_kg_m2:s.cols[i].m})),flux:s.lastFlux};}

