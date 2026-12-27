// Conservative axisymmetric exchange. Weight reservoirs q in GLOBAL mbar; ice in LOCAL kg/m².
export const G=3.71,RAD=Math.PI/180,A=4*Math.PI*3389500**2,KG=100*A/G,L=590000,SIG=5.670374419e-8,DAY=86400,YEAR=687;
const {sin,cos,sqrt,exp,log,abs,min,max}=Math;
export const mol={co2:44.0095,n2:28.0134,ar:39.948,o2:31.9988,co:28.0101,other:40};
export const sumQ=o=>Object.values(o).reduce((a,b)=>a+b,0);
export function parts(q){let b=0,n=0;for(let k in mol)if(k!=='co2'){if(!(q[k]>=0))throw Error('missing species '+k);b+=q[k];n+=q[k]*mol.co2/mol[k];}return {b,n};}
const partialAt=(x,b,n)=>x<=0?0:(x+b)*x/(x+n);
export function pp(q){let {b,n}=parts(q);return partialAt(q.co2,b,n);}
export function psat(t){const u=1-t/216.592;return 5179.5*exp((216.592/t)*(-14.740846*u+2.4327015*u**1.9-5.3061778*u**2.9));}
// Span-Wagner sublimation curve; only 85–216.58 K, use 0.02 K grid in temperature.
const satLogs=Array.from({length:6580},(_,i)=>log(psat(85+.02*i)));
export function tf(p){if(p<=0)return 0;let v=log(p);if(v<satLogs[0]||v>satLogs.at(-1))throw RangeError('CO2 outside sublimation table');let i=max(0,min(satLogs.length-2,Math.floor((3182.48/(27.9546-log(100*p))-85)*50)));while(satLogs[i]>v)i--;while(satLogs[i+1]<v)i++;return 85+.02*(i+(v-satLogs[i])/(satLogs[i+1]-satLogs[i]));}
export function geometry(day,orbit){const phase=2*Math.PI*day/YEAR,ang=25.2*RAD;
 if(orbit==='world')return {decl:ang*sin(phase+Math.asin(12/25.2)),S:586.2,ls:null};
 if(orbit!=='modern')throw Error('orbit');
 const e=.0934,lp=251*RAD,ls0=Math.asin(sin(12*RAD)/sin(ang)),nu0=ls0-lp,E0=2*Math.atan2(sqrt(1-e)*sin(nu0/2),sqrt(1+e)*cos(nu0/2)),M=E0-e*sin(E0)+phase;let E=M;
 for(let j=0;j<7;j++)E-=(E-e*sin(E)-M)/(1-e*cos(E));const nu=2*Math.atan2(sqrt(1+e)*sin(E/2),sqrt(1-e)*cos(E/2)),ls=nu+lp;return {decl:Math.asin(sin(ang)*sin(ls)),S:586.2/(1-e*cos(E))**2,ls:((ls/RAD)%360+360)%360};}
const meshCache=new Map(), solarCache=new Map();
export function mesh(mola,N=36){if(360%N||N%2||!mola||mola.length!==720*360)throw RangeError('even bands, MOLA 720×360');let m=meshCache.get(mola);if(!m){m=new Map();meshCache.set(mola,m);}if(m.has(N))return m.get(N);
 const a=[];for(let i=0;i<N;i++){const lo=-90+i*180/N,hi=lo+180/N,u=sin(lo*RAD),v=sin(hi*RAD);let sz=0,ws=0;for(let j=(90-hi)*2;j<(90-lo)*2;j++){let zm=0;for(let x=0;x<720;x++)zm+=125*mola[j*720+x]-10000;let y=cos((90-(j+.5)/2)*RAD);ws+=y;sz+=y*zm/720;}a.push({u,v,lat:(lo+hi)/2,w:(v-u)/2,z:sz/ws,lo,hi});}
 let f=0;for(const x of a){x.pFactor=exp(-x.z/10300);f+=x.w*x.pFactor;}for(const x of a)x.pFactor/=f;m.set(N,a);return a;}
function sun(bands,step,orbit,dt){const k=[bands.length,orbit,dt].join('.');let tab=solarCache.get(k);if(!tab){tab=[];solarCache.set(k,tab);}
 const s=((step%Math.round(YEAR/dt))+Math.round(YEAR/dt))%Math.round(YEAR/dt);if(tab[s])return tab[s];const g=geometry((s+.5)*dt,orbit),sd=sin(g.decl),cd=cos(g.decl),ss=[];let avg=0;
 for(const b of bands){let q=0;for(let j=0;j<5;j++){let u=b.u+(j+.5)/5*(b.v-b.u),x=u*sd,y=sqrt(1-u*u)*cd,h=Math.acos(max(-1,min(1,-x/y)));q+=g.S/Math.PI*(h*x+y*sin(h))/5;}avg+=b.w*q;ss.push(q);}
 for(let i=0;i<ss.length;i++)ss[i]*=g.S/(4*avg);return tab[s]={S:ss,ls:g.ls};}
export const defaults={n:36,dt:1,orbit:'modern',depthScale:1,iceInertia:1600,D0:.015,Dpower:1,tauHi:.45,phase:true,albedoNorth:.39,albedoSouth:.51,epsNorth:.84,epsSouth:.87};
const Tdeep=195;
// 10 finite-volume layers; harmonic interfacial conduction, adiabatic bottom. Eliminate vertical equations before coupling to radiation and latent heat.
function buildCol(b,c){const polar=abs(b.lat)>=50,north=b.lat>0;let d=polar?(north?.12:.06)*c.depthScale:.1;const ds=[d/2,d/2,d,2*d,4*d,8*d,16*d,24*d,32*d,48*d],cv=ds.map((_,j)=>!polar||j<2?1e6:1.55e6);
 let I=ds.map((_,j)=>polar?(j<2?(north?200:100):c.iceInertia):220);let k=I.map((v,j)=>v*v/cv[j]);
 const C=ds.map((d,j)=>d*cv[j]),K=ds.slice(1).map((_,j)=>1/(.5*ds[j]/k[j]+.5*ds[j+1]/k[j+1]));
 const dt=c.dt*DAY,ns=C.length,den=Array(ns),r=Array(ns).fill(0);
 for(let j=ns-1;j>=1;j--){den[j]=C[j]/dt+K[j-1]+(K[j]??0)-(K[j]??0)*(r[j+1]??0);r[j]=K[j-1]/den[j];}
 return {C,K,r,den,T:ds.map(()=>Tdeep),h:new Float64Array(ns),kg:K[0]*(1-r[1]),m:0,ab:polar?(north?.2:.3):.23,ai:north?c.albedoNorth:c.albedoSouth,ei:north?c.epsNorth:c.epsSouth};}
export function init(mola,q,partialConfig={}){const c={...defaults,...partialConfig};if(![.25,.5,1].includes(c.dt)||!(q.co2>0)||!(c.depthScale>0)||!(c.iceInertia>0)||c.D0<0||c.tauHi<0||!(c.albedoNorth>=0&&c.albedoNorth<1&&c.albedoSouth>=0&&c.albedoSouth<1))throw Error('invalid setup');
 const bands=mesh(mola,c.n),cols=bands.map(b=>buildCol(b,c)),N=c.n;
 const s={c,bands,cols,q:{...q},day:0,ix:0,budget0:sumQ(q),maxLE:0,maxGE:0,maxDiff:0,maxEE:0,maxME:0,maxTf:0,N};for(let k of ['S','J','k','t','Dm','D','dd','ddd','Lcoef','Ucoef'])s[k]=new Float64Array(N);return s;}
export function caps(s){const o=[0,0];for(let i=0;i<s.N;i++)o[s.bands[i].lat>0?0:1]+=G/100*s.bands[i].w*s.cols[i].m;return o;}
export function step(s,{heatW=0}={}){const {c,q,bands:a,cols,N}=s,dt=c.dt*DAY,{b,n}=parts(q),P=q.co2+b,p=partialAt(q.co2,b,n),ice=caps(s),Qmax=q.co2+ice[0]+ice[1],inc=sun(a,s.ix,c.orbit,c.dt),D=c.D0*(P/6.36)**c.Dpower;if(!Number.isFinite(heatW))throw Error('invalid flux');
 const tau0=.004*600**.4551,tau100=.004*10000**.4551,tau=p<=6?tau0*(p/6):p<=100?.004*(100*p)**.4551:tau100+(c.tauHi-tau100)*min(1,(p-100)/100);
 // Single fully implicit solve: all surface bands, finite CO₂ and intra-column ground heat
 // use the SAME final temperatures. Sequential "diffuse then freeze" is conservative
 // but strongly time-step dependent at ~200 mbar, and is intentionally not used.
 for(let i=0;i<N;i++){const x=a[i],col=cols[i],K=col.K,C=col.C,T=col.T,kf=u=>D*(1-u*u)/2;
  s.Lcoef[i]=i?kf(x.u)/((x.u+x.v-a[i-1].u-a[i-1].v)/2)/x.w:0;
  s.Ucoef[i]=i+1<N?kf(x.v)/((a[i+1].u+a[i+1].v-x.u-x.v)/2)/x.w:0;
  for(let j=C.length-1;j>=1;j--)col.h[j]=(C[j]/dt*T[j]+(K[j]??0)*(col.h[j+1]??0))/col.den[j];
  const f=col.m/(col.m+1);s.S[i]=inc.S[i]*(1-col.ab*(1-f)-col.ai*f);s.k[i]=SIG*(.96*(1-f)+col.ei*f)/(1+.75*tau);
  s.J[i]=s.S[i]+heatW+K[0]*col.h[1]+C[0]/dt*T[0]-(c.phase?L/dt*col.m:0);
  s.t[i]=T[0];}
 const floors=s.floors??=new Float64Array(N),act=s.act??=new Uint8Array(N);
 function demand(x){
  const part=partialAt(x,b,n);for(let i=0;i<N;i++)floors[i]=c.phase?tf(part*a[i].pFactor):0;
  let conv=false;
  for(let iter=0;iter<70;iter++){
   for(let i=0;i<N;i++){
    const l=s.Lcoef[i],r=s.Ucoef[i],B=cols[i].C[0]/dt+cols[i].kg+l+r,k=s.k[i],t=s.t[i],f=floors[i];
    const g=B*f+k*f**4-l*(s.t[i-1]??t)-r*(s.t[i+1]??t)-s.J[i];
    act[i]=c.phase&&g>0?1:0;
    if(act[i]){s.dd[i]=0;s.ddd[i]=f;}else{const diag=B+4*k*t**3+l*(s.dd[i-1]??0);s.dd[i]=-r/diag;s.ddd[i]=(s.J[i]+3*k*t**4+l*(s.ddd[i-1]??0))/diag;}
   }
   let delta=0;for(let i=N-1;i>=0;i--){let t=s.ddd[i]-s.dd[i]*(s.t[i+1]??0);delta=max(delta,abs(t-s.t[i]));s.t[i]=t;}
   if(delta<2e-10){conv=true;break;}
  }
  if(!conv)throw Error('coupled complementarity failed');
  let dq=0;for(let i=0;i<N;i++){const col=cols[i],t=s.t[i],l=s.Lcoef[i],r=s.Ucoef[i];
   const diff=l*((s.t[i-1]??t)-t)+r*((s.t[i+1]??t)-t);s.D[i]=diff;
   const g=(col.C[0]/dt+col.kg)*t+s.k[i]*t**4-diff-s.J[i];
   s.Dm[i]=c.phase?(act[i]?max(0,g*dt/L):0)-col.m:0;dq+=G/100*a[i].w*s.Dm[i];
  }return dq;}
 let x=q.co2,dem=demand(x);
 if(c.phase&&abs(dem)>1e-12){let lo=1e-10,hi=Qmax;for(let j=0;j<52;j++){
   const h=x+dem-q.co2;if(abs(h)<2e-12)break;if(h>0)hi=x;else lo=x;
   const trial=x-h;x=j<12&&trial>lo&&trial<hi?trial:(lo+hi)/2;dem=demand(x);
  }if(abs(x+dem-q.co2)>1e-9)throw Error('mass bracket failed');}
 let residual=0,net=0,actual=0;for(let i=0;i<N;i++){let col=cols[i],T=col.T,C=col.C,dm=s.Dm[i],t0=s.t[i],dU=0;
  if(!(t0>=40&&t0<500))throw Error('outside heat model '+t0);
  actual+=a[i].w*dm*G/100;col.m+=dm;if(col.m<0)throw Error('negative frost');
  for(let j=0;j<C.length;j++){let nxt=j?col.h[j]+col.r[j]*T[j-1]:t0;dU+=C[j]*(nxt-T[j]);T[j]=nxt;}
  const r=dU-L*dm-(s.S[i]+s.D[i]+heatW-s.k[i]*t0**4)*dt;s.maxLE=max(s.maxLE,abs(r));residual+=a[i].w*r;net+=a[i].w*s.D[i];
  if(col.m>1e-6)s.maxTf=max(s.maxTf,abs(t0-tf(partialAt(x,b,n)*a[i].pFactor)));}
 q.co2-=actual;s.maxDiff=max(s.maxDiff,abs(net));s.maxME=max(s.maxME,abs(q.co2+caps(s).reduce((a,b)=>a+b)-Qmax));s.maxGE=max(s.maxGE,abs(residual));s.maxEE=max(s.maxEE,abs(q.co2-x));s.ix++;s.day+=c.dt;return inc.ls;}
