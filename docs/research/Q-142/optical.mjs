// Actual Q130/Q136 optical-source port; no state projection/dynamics.
const SQ3=Math.sqrt(3), nG=232,nF=239;
const finite=(x)=>Number.isFinite(x);
const guard=(ok,msg)=>{if(!ok) throw Error(msg)};
function lower(a,x){let l=0,h=a.length;while(l<h){const i=(l+h)>>1;if(a[i]<x)l=i+1;else h=i}return Math.max(0,Math.min(a.length-2,l-1))}
function delta(t,w,g){guard(finite(t+w+g)&&t>=0&&w>=0&&w<=1&&g>=0&&g<1,'finite nonnegative optical properties');const f=g*g,d=1-w*f;return [t*d,w*(1-f)/d,g/(1+g)]}
function rt(t,w,g,mu){const a=(1-w*(1+g)/2)/mu,b=w*(1-g)/(2*mu),k=Math.sqrt(Math.max(0,(a-b)*(a+b))),x=k*t,v=Math.exp(-x),th=-Math.expm1(-2*x),den=k*(1+v*v)+a*th,R=k>0?b*th/den:b*t/(1+a*t),T=k>0?2*k*v/den:1/(1+a*t),E=1-R-T;guard(Math.min(R,T,E)>=-2e-13,'passivity of slab');return [R,T,Math.max(0,E)]}
function slab(tau,mu){guard(finite(mu)&&mu>0&&mu<=1,'solar angle');const [t,w,g]=delta(tau,.98,.8);const a=SQ3/2*(2-w*(1+g)),b=SQ3/2*w*(1-g),u=(1-SQ3*g*mu)/2,dn=1-u;guard(Math.min(u,dn)>=0,'quadrature direct scattering outside positive support');if(t===0)return [0,1,0,0,1];
 const depth=Math.max(t*a,t/mu);guard(finite(depth)&&depth<=1e12,'finite optical slant numerical support');const n=Math.max(0,Math.ceil(Math.log2(Math.max(1,depth/.125)))),h=t*2**(-n),M=[-a*h,b*h,w*dn/mu*h,-b*h,a*h,-w*u/mu*h,0,0,-h/mu];
 // Matrix exponential at same bounded thin base as SciPy expm. 18 Taylor
 // terms, max infinity norm <=.375; mathematical remainder <1e-25.
 let E=[1,0,0,0,1,0,0,0,1],term=E.slice();
 for(let j=1;j<=18;j++){const v=new Array(9);for(let r=0;r<3;r++)for(let c=0;c<3;c++)v[3*r+c]=(term[3*r]*M[c]+term[3*r+1]*M[3+c]+term[3*r+2]*M[6+c])/j;term=v;for(let k=0;k<9;k++)E[k]+=term[k]}
 let R=-E[3]/E[4],T=1/E[4],su=-E[5]/E[4],sd=E[2]+E[1]*su,d=Math.exp(-h/mu);
 for(let j=0;j<n;j++){const den=(1-R)*(1+R),x=(sd+R*su*d)/den;[R,T,su,sd,d]=[R+T*T*R/den,T*T/den,su+T*(R*x+su*d),T*x+sd*d,d*d]}
 const [Er,Et]=rt(t,w,g,1/SQ3);guard(Math.max(Math.abs(R-Er),Math.abs(T-Et))<=5e-10,'doubling analytic R,T check');guard(Math.min(R,T,su,sd,d,1-su-sd-d,1-R-T)>=-1e-10,'negative optical packet');return [R,T,su,sd,d]
}
function stack(R0,T0,R1,T1,up0,up1,dn0,dn1,sE,alb){
 const den0=1-alb*R0,U0s=(sE+alb*dn0)/den0,A0=alb*T0/den0,Rl=R0+T0*A0,El=up0+T0*U0s,D1=(R1*El+dn1)/(1-R1*Rl),U1=Rl*D1+El,U0=U0s+A0*D1,D0=T0*D1+R0*U0+dn0,U2=T1*U1+up1;return [U0,U1,U2,D0,D1,0]
}
function sw(S,mu,alb,tau,active){
 guard([S,mu,alb].every(finite)&&Math.min(S,mu,alb)>=0&&mu<=1+1e-12&&alb<=1&&!(S>0&&mu<=0),'SW boundary');
 if(S===0)return {f:[0,0,0,0],diag:Array(19).fill(0)};
 const a=slab(active?tau[0]:0,mu),b=slab(active?tau[1]:0,mu),J=[S*b[4]*a[4],S*b[4],S],UD=stack(a[0],a[1],b[0],b[1],a[2]*J[1],b[2]*J[2],a[3]*J[1],b[3]*J[2],alb*J[0],alb);
 const gl=(1-alb)*(UD[3]+J[0]),h0=UD[0]+UD[4]+J[1]-UD[1]-UD[3]-J[0],h1=UD[1]+UD[5]+J[2]-UD[2]-UD[4]-J[1],ref=UD[2];
 guard(Math.min(gl,h0,h1,ref,...UD)>=-1e-8&&Math.abs(gl+h0+h1+ref-S)<=1e-8,'SW budget');return {f:[gl,h0,h1,ref],diag:[...J,...UD,...a,...b]}
}
function ice(q){const a=q[1]-q[2]-q[3],b=q[5]-q[6]-q[7];guard(finite(a)&&finite(b)&&Math.min(a,b)>=-1e-12&&q[3]<=1e-12&&q[7]<=1e-12,'finite water-ice-only cloud; no liquid optics');return [Math.max(a,0),Math.max(b,0)]}
function gas(T,q,tab,C,dry=false,scratch){
 const D=[q[0]-q[1],q[4]-q[5]],W=[q[1],q[5]],V=[q[2],q[6]],s=[q[0],q[4]];
 guard(D.every(x=>x>0)&&W.every((w,j)=>w/D[j]<=.01)&&T.every(t=>t>=tab.TT[0]&&t<=tab.TT.at(-1)),'actual Q101 trace dry optical limits');
 const Pb=C.g*(s[0]+s[1]),Pi=C.g*s[1],mid=[(Pb+Pi)/2/100,Pi/2/100],pr=[],G=scratch.gt,xc=dry?C.XC_dry:C.XC,mm=dry?C.MM_dry:C.MM;
 G.fill(0);for(let j=0;j<2;j++){const xgas=dry?xc:xc*C.R*D[j]/(C.R*D[j]+C.Rv*V[j]);pr[j]=mid[j]*(xgas+(1-xgas)*.75)/(.95+.05*.75);guard(pr[j]>=tab.PP[0]&&pr[j]<=tab.PP.at(-1),'gas table no extrapolation');
  const it=lower(tab.TT,T[j]),ip=lower(tab.PP,pr[j]),ft=(T[j]-tab.TT[it])/(tab.TT[it+1]-tab.TT[it]),fp=Math.log(pr[j]/tab.PP[ip])/Math.log(tab.PP[ip+1]/tab.PP[ip]),N=xc*D[j]/mm*C.NA/1e4,base=(it*tab.PP.length+ip)*nG,step=tab.PP.length*nG;
  for(let k=0;k<nG;k++){const a=tab.K[base+k],b=tab.K[base+nG+k],c=tab.K[base+step+k],d=tab.K[base+step+nG+k],k0=a+fp*(b-a),k1=c+fp*(d-c);G[j*nF+k]=N*10**(k0+ft*(k1-k0))}
 }return [G,pr]
}
function planck(T,tab,C,full,buf){
 guard(finite(T)&&T>=1&&T<=500,'spectral T domain');const i=Math.min(499,Math.floor(T)),f=T-i,sig=C.SIG*T**4,nb=tab.FT.length/501,B=buf.subarray(0,full?nF:nG);let sum=0;
 for(let k=0;k<nG;k++){const j=tab.idx[k],a=tab.FT[i*nb+j],b=tab.FT[(i+1)*nb+j];B[k]=sig*(a+f*(b-a))*tab.weight[k];sum+=B[k]}
 if(full){for(let k=0;k<tab.OUT.length;k++){const j=tab.OUT[k],a=tab.FT[i*nb+j],b=tab.FT[(i+1)*nb+j];B[nG+k]=sig*(a+f*(b-a));sum+=B[nG+k]}guard(sig-sum>-1e-10,'Planck residual');B[nF-1]=Math.max(0,sig-sum)}
 return B
}
function lw(Ts,T,q,tab,C,active,scatter,diagnostic,scratch){
 const I=ice(q),[gt,pr]=gas(T,q,tab,C,false,scratch),B=[planck(Ts,tab,C,true,scratch.B0),planck(T[0],tab,C,true,scratch.B1),planck(T[1],tab,C,true,scratch.B2)];
 const {ce,cs,R,Tr,Em,U,D}=scratch;let sf=0,lo=0,up=0,olr=0;
 for(let k=0;k<nF;k++){for(let j=0;j<2;j++){const ix=j*nF+k;ce[ix]=active?C.K0*I[j]*tab.OP[3*k]:0;cs[ix]=active?C.K0*I[j]*tab.OP[3*k+1]:0;if(!scatter){ce[ix]-=cs[ix];cs[ix]=0}const ga=tab.OP[3*k+1]>0?tab.OP[3*k+2]/tab.OP[3*k+1]:0,ext=gt[ix]+ce[ix],w=ext>0?cs[ix]/ext:0;[R[ix],Tr[ix],Em[ix]]=rt(...delta(ext,w,ga),1/1.66)}
  const src0=Em[k]*B[1][k],src1=Em[nF+k]*B[2][k],ud=stack(R[k],Tr[k],R[nF+k],Tr[nF+k],src0,src1,src0,src1,.96*B[0][k],.04);guard(Math.min(...ud)>=-1e-10,'negative thermal optical packet');for(let j=0;j<3;j++){U[j*nF+k]=ud[j];D[j*nF+k]=ud[j+3]}sf+=ud[3]-ud[0];lo+=ud[0]+ud[4]-ud[1]-ud[3];up+=ud[1]+ud[5]-ud[2]-ud[4];olr+=ud[2]
 }guard(Math.abs(sf+lo+up+olr)<=1e-9,'thermal optical budget');return {f:[sf,lo,up,olr],pr,diag:diagnostic?[gt,ce,cs,R,Tr,Em,U,D,...B]:null}
}
function clearLW(Ts,T,q,tab,C,scratch){
 const dry=q[1]===0&&q[5]===0,[gt,pr]=gas(T,q,tab,C,dry,scratch),Bs=planck(Ts,tab,C,false,scratch.B0),Bl=planck(T[0],tab,C,false,scratch.B1),Bu=planck(T[1],tab,C,false,scratch.B2);let down=0,lo=0,up=0,olr=0,bs=0;
 for(let k=0;k<nG;k++){const al=-Math.expm1(-1.66*gt[k]),au=-Math.expm1(-1.66*gt[nF+k]),Di=au*Bu[k],Ds=al*Bl[k]+(1-al)*Di,Us=.96*Bs[k]+(1-.96)*Ds,Ui=(1-al)*Us+al*Bl[k],Utop=(1-au)*Ui+au*Bu[k];down+=Ds;lo+=Us+Di-Ui-Ds;up+=Ui-Utop-Di;olr+=Utop;bs+=Bs[k]}
 const sf=down-(.96*C.SIG*Ts**4+(1-.96)*down);olr+=.96*(C.SIG*Ts**4-bs);guard(Math.abs(sf+lo+up+olr)<1e-10,'clear thermal optical budget');return {f:[sf,lo,up,olr],pr}
}
export function run(snapshot,kind,flags,tab,C,sample=[],chunk=64,memoryCallback=null){
 guard(snapshot instanceof Float64Array&&snapshot.length%16===0&&snapshot.length>0&&snapshot.length<=320*16,'finite batch shape');guard(Number.isInteger(chunk)&&chunk>0&&chunk<=64,'bounded chunk');guard((kind==='q130'||kind==='q136')&&flags.length===3&&flags.every(v=>typeof v==='boolean'),'mode');
 const n=snapshot.length/16,stride=19,out=new Float64Array(n*stride),diagnostics=new Float64Array(sample.length*(1+21*nF+19));let cursor=0;
 // One reusable row of largest optical intermediates: 21*239*8 bytes.
 const scratch=Object.fromEntries([['gt',2],['ce',2],['cs',2],['R',2],['Tr',2],['Em',2],['U',3],['D',3],['B0',1],['B1',1],['B2',1]].map(([k,n])=>[k,new Float64Array(n*nF)]));
 const index=new Map(sample.map((id,j)=>[id,j]));guard(index.size===sample.length&&sample.every(i=>Number.isInteger(i)&&i>=0&&i<n),'sample index');
 for(let start=0;start<n;start+=chunk){for(let i=start;i<Math.min(n,start+chunk);i++){
  const row=snapshot.subarray(i*16,i*16+16);guard(row.every(finite),'finite optical input');const q=row.subarray(0,8),T=[row[8],row[9]],Ts=row[10],Td=row[11],S=row[12],mu=row[13],alb=row[14],dt=row[15];
  guard(Ts>=1&&Ts<=500&&Td>=1&&Td<=500&&dt>0&&S>=0&&mu>=0&&mu<=1+1e-12&&alb>=0&&alb<=1&&!(S>0&&mu<=0),'finite optical boundary');
  const I=ice(q),tau=I.map(x=>C.K0*2.5*x),dry=[q[0]-q[1],q[4]-q[5]],frac=dry.map(x=>x/(dry[0]+dry[1])),H=C.SENS*(Ts-T[0]),cond=C.COND*(Ts-Td);guard(q[1]>=0&&q[2]>=0&&q[3]>=0&&q[5]>=0&&q[6]>=0&&q[7]>=0,'finite constituent stock');
  const need=index.has(i),on=kind==='q136'?(flags[0]&&I.some(x=>x>0)):flags[0],lwOn=kind==='q136'?on:flags[1];
  let L,base,W,deltaLW=[0,0,0],deltaSW=[0,0,0],ref=0,cs0=0,cs1=0,eff=(1-alb)*S;
  if(kind==='q130'){L=lw(Ts,T,q,tab,C,lwOn,flags[2],need,scratch);W=sw(S,mu,alb,tau,on);[eff,cs0,cs1,ref]=W.f}
  else {base=clearLW(Ts,T,q,tab,C,scratch);L=base;if(on){L=lw(Ts,T,q,tab,C,true,true,false,scratch);W=sw(S,mu,alb,tau,true);[eff,cs0,cs1,ref]=W.f;for(let j=0;j<3;j++)deltaLW[j]=L.f[j]-base.f[j];const d=eff-(1-alb)*S;deltaSW=[.92*d,.08*d*frac[0]+cs0,.08*d*frac[1]+cs1]}}
  const [sf,lo,up,olr]=L.f,ASR=kind==='q130'||on?S-ref:eff,F0=.08*eff*frac[0]+cs0+lo+H,F1=.08*eff*frac[1]+cs1+up,Fs=.92*eff+sf-H-cond;
  guard(Math.abs(F0+F1+Fs+cond-ASR+olr)<=1e-8,'coupled radiative flux book');
  const result=kind==='q130'?[ASR,olr,Fs,F0,F1,cond,ref,cs0,cs1,sf,lo,up,.92*eff,.08*eff*frac[0]+cs0,.08*eff*frac[1]+cs1,...tau,...L.pr]:[ASR*dt,olr*dt,Fs*dt,F0*dt,F1*dt,cond*dt,ref*dt,cs0*dt,cs1*dt,...deltaLW.map(x=>x*dt),...deltaSW.map(x=>x*dt),...tau,...L.pr];
  guard(result.every(finite),'nonfinite optical result');out.set(result,i*stride);
  if(need){guard(kind==='q130','diagnostic only Q130');cursor=index.get(i)*(1+21*nF+19);diagnostics[cursor++]=i;for(const a of L.diag){diagnostics.set(a,cursor);cursor+=a.length}diagnostics.set(W.diag,cursor)}
 }if(memoryCallback)memoryCallback()}
 return {out,diagnostics};
}
