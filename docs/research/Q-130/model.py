"""Q130 batch execution of actual Q125 cloud SW/LW and finite thermal step.
No opacity, phase or material changes. Numeric parity checked against scalar model.
"""
from pathlib import Path
import hashlib,sys,importlib.util,math
import numpy as np
from scipy.linalg import expm
P=Path(__file__).resolve().parent;D=P.parent
EXPECTED={'Q-125/model.py':'56af8dacf51c4673cee95597e5a6ca3274d28e6f5e597e1aa061810e57ab9b8f','Q-119/model.py':'8f4d2c249aeb83af8ed439ead9feb301f5d16a12081a43ca936a7d6da30de4f3','Q-114/model.py':'172b022cb84cfe18e483901132cea8d962010c85f55e5159af8fa3eb5f3af9e8','Q-108/model.py':'4a853497d0909bdc0c8a1d8318bde668cab00f2ee3da6e714045e0a2562f05c4','Q-101/model.py':'49673e247fbbb0cdac1a9d7459e8febc2450d04d910b0a4ad477fefeae83099e','Q-89/model.py':'d9e99d7c425c7310bd2e61d2e3db78326eb568076e1f2a191b0e1f3bae462518'}
for f,h in EXPECTED.items():
 if hashlib.sha256((D/f).read_bytes()).hexdigest()!=h:raise RuntimeError('source changed '+f)
s=importlib.util.spec_from_file_location('q130_q125',D/'Q-125/model.py');base=importlib.util.module_from_spec(s);sys.modules[s.name]=base;s.loader.exec_module(base)
Q=base.Q;P0=base.P0;g=base.g;q89=base.q119.q89;SQ3=base.SQ3;K0=base.K0;OP=base.OP

def ice(q):
 I=q[:,:,5]-q[:,:,6]-q[:,:,7]
 if not np.all(np.isfinite(I)) or np.min(I)<-1e-12 or np.any(q[:,:,7]>1e-12):raise ValueError('finite water-ice-only cloud; no liquid optics')
 return np.maximum(I,0)

def gas_tau(T,q):
 # Exact Q119 per-layer interpolation, flattened batch; unchanged guards.
 s=q[:,:,0];W=q[:,:,5];D0=s-W;V=q[:,:,6];T=np.asarray(T,float)
 if np.any(D0<=0) or np.any(W/D0>.01) or np.any((T<q89.TT[0])|(T>q89.TT[-1])):raise ValueError('actual Q101 trace dry optical limits')
 Pb=g*s.sum(1);Pi=g*s[:,1];mid=np.column_stack(((Pb+Pi)/2,Pi/2))/100;xgas=Q.XC*P0.R*D0/(P0.R*D0+P0.Rv*V);pr=mid*(xgas+(1-xgas)*.75)/(.95+.05*.75)
 if np.any((pr<q89.PP[0])|(pr>q89.PP[-1])):raise ValueError('gas table no extrapolation')
 T1=T.ravel();pr1=pr.ravel();it=np.clip(np.searchsorted(q89.TT,T1)-1,0,len(q89.TT)-2);ip=np.clip(np.searchsorted(q89.PP,pr1)-1,0,len(q89.PP)-2);ft=(T1-q89.TT[it])/(q89.TT[it+1]-q89.TT[it]);fp=np.log(pr1/q89.PP[ip])/np.log(q89.PP[ip+1]/q89.PP[ip]);f=ft[:,None];a=fp[:,None];K=q89.K;k0=K[it,ip]+a*(K[it,ip+1]-K[it,ip]);k1=K[it+1,ip]+a*(K[it+1,ip+1]-K[it+1,ip]);k=10**(k0+f*(k1-k0));N=Q.XC*D0.ravel()[:,None]/Q.MM*q89.NA/1e4
 return np.column_stack((N*k,np.zeros((2*len(q),len(base.q119.OUT)+1)))).reshape(len(q),2,-1),pr

def stack(R,T,up,dn,surfaceE,albedo,sky=0.):
 # Original Q125 adding order; new batch index 0, interface index 1.
 alb=albedo;den0=1-alb*R[:,0];U_0src=(surfaceE+alb*dn[:,0])/den0;A0=alb*T[:,0]/den0
 Rl=R[:,0]+T[:,0]*A0;El=up[:,0]+T[:,0]*U_0src
 D1=(T[:,1]*sky+R[:,1]*El+dn[:,1])/(1-R[:,1]*Rl);U1=Rl*D1+El
 U0=U_0src+A0*D1;D0=T[:,0]*D1+R[:,0]*U0+dn[:,0]
 U2=R[:,1]*sky+T[:,1]*U1+up[:,1]
 return np.stack((U0,U1,U2),axis=1),np.stack((D0,D1,np.zeros_like(D1)+sky),axis=1)

def lw(Ts,T,q,active,scattering=True):
 I=ice(q);gt,pr=gas_tau(T,q);ce=K0*I[:,:,None]*OP[:,0] if active else np.zeros_like(gt)
 cs=K0*I[:,:,None]*OP[:,1] if active else np.zeros_like(gt)
 if not scattering:ce=ce-cs;cs=np.zeros_like(cs)
 G=np.divide(OP[:,2],OP[:,1],out=np.zeros(len(OP)),where=OP[:,1]>0)[None,None,:]
 ext=gt+ce;w=np.divide(cs,ext,out=np.zeros_like(ext),where=ext>0);ga=np.broadcast_to(G,ext.shape);t,ww,gg=base.delta(ext,w,ga)
 R,Tr,Em=base.rt(t,ww,gg,base.MU_LW);B=base.q119.planck_full(np.column_stack((Ts,T)).ravel()).reshape(len(q),3,-1);src=Em*B[:,1:]
 U,D=stack(R,Tr,src,src,.96*B[:,0],.04);ground=(D[:,0]-U[:,0]).sum(-1);air=np.sum(U[:,:2]+D[:,1:]-U[:,1:]-D[:,:2],axis=2);olr=U[:,2].sum(-1)
 if np.any(abs(ground+air.sum(1)+olr)>1e-9) or min(U.min(),D.min())<-1e-10:raise ArithmeticError('thermal optical budget')
 return ground,air,olr,dict(gt=gt,ce=ce,cs=cs,R=R,Tr=Tr,Em=Em,U=U,D=D,pr=pr,B=B)

def sw_slab(tau,omega,asym,mu,scaled=True):
 # Batch scalar Q125 slab. Preserve math.ldexp/log2/exp for base slant
 # and d; expm accepts batch shape but evaluates each matrix independently.
 tau,omega,asym,mu=np.broadcast_arrays(np.asarray(tau,float),np.asarray(omega,float),np.asarray(asym,float),np.asarray(mu,float));shape=tau.shape;tau,omega,asym,mu=(v.ravel() for v in (tau,omega,asym,mu))
 if np.any(~np.isfinite(mu)) or np.any((mu<=0)|(mu>1)):raise ValueError('solar angle')
 if scaled:t,w,g1=base.delta(tau,omega,asym)
 else:base.delta(tau,omega,asym);t,w,g1=tau,omega,asym
 a=SQ3/2*(2-w*(1+g1));b=SQ3/2*w*(1-g1);up=(1-SQ3*g1*mu)/2;dn=1-up
 if min(up.min(),dn.min())<0:raise ValueError('quadrature direct scattering outside positive support')
 coeff=np.zeros((len(t),5));coeff[:,1]=coeff[:,4]=1.
 ix=np.flatnonzero(t!=0)
 if len(ix):
  t,w,g1,mu,a,b,up,dn=(x[ix] for x in (t,w,g1,mu,a,b,up,dn));depth=np.maximum(t*a,t/mu)
  if np.any(~np.isfinite(depth)) or np.any(depth>1e12):raise ValueError('finite optical slant numerical support')
  n=np.array([max(0,math.ceil(math.log2(max(1,float(d)/.125)))) for d in depth],int);h=np.array([math.ldexp(float(x),-int(y))for x,y in zip(t,n)])
  M=np.zeros((len(t),3,3));M[:,0,0]=-a;M[:,0,1]=b;M[:,0,2]=w*dn/mu;M[:,1,0]=-b;M[:,1,1]=a;M[:,1,2]=-w*up/mu;M[:,2,2]=-1/mu
  M=expm(h[:,None,None]*M);R=-M[:,1,0]/M[:,1,1];T=1/M[:,1,1];su=-M[:,1,2]/M[:,1,1];sd=M[:,0,2]+M[:,0,1]*su;d=np.array([math.exp(-float(x)/float(y))for x,y in zip(h,mu)])
  for j in range(int(n.max())):
   mask=n>j;r,tr,u,v,dd=R[mask],T[mask],su[mask],sd[mask],d[mask];den=(1-r)*(1+r);x=(v+r*u*dd)/den
   R[mask],T[mask],su[mask],sd[mask],d[mask]=r+tr*tr*r/den,tr*tr/den,u+tr*(r*x+u*dd),tr*x+v*dd,dd*dd
  Er,Et,Ea=base.rt(t,w,g1,1/SQ3)
  if max(np.max(abs(R-Er)),np.max(abs(T-Et)))>5e-10:raise ArithmeticError('doubling analytic R,T check')
  if min(R.min(),T.min(),su.min(),sd.min(),d.min(),(1-su-sd-d).min(),(1-R-T).min())<-1e-10:raise ArithmeticError('negative optical packet')
  coeff[ix]=np.column_stack((R,T,su,sd,d))
 return coeff.reshape(shape+(5,))

def sw(S,mu,alb,tau,active,omega=.98,asym=.8):
 S,mu,alb=np.asarray(S,float),np.asarray(mu,float),np.asarray(alb,float);tau=np.asarray(tau,float) if active else np.zeros((len(S),2))
 if not all(np.all(np.isfinite(x)) for x in (S,mu,alb)) or min(S.min(),mu.min(),alb.min())<0 or mu.max()>1+1e-12 or alb.max()>1 or np.any((S>0)&(mu<=0)):raise ValueError('SW boundary')
 n=len(S);ground=np.zeros(n);heat=np.zeros((n,2));ref=np.zeros(n);direct=np.zeros((n,3));U=direct.copy();D=direct.copy();coeff=np.zeros((n,2,5));day=np.flatnonzero(S>0)
 if len(day):
  Sd= S[day];al=alb[day];a=sw_slab(tau[day],omega,asym,mu[day,None]);R,T,su,sd,d=np.moveaxis(a,-1,0)
  J=np.column_stack((Sd*d[:,1]*d[:,0],Sd*d[:,1],Sd));up=su*J[:,1:];dn=sd*J[:,1:];u,dd=stack(R,T,up,dn,al*J[:,0],al);gg=(1-al)*(dd[:,0]+J[:,0]);hh=u[:,:2]+dd[:,1:]+J[:,1:]-u[:,1:]-dd[:,:2]-J[:,:2];rr=u[:,2]
  if min(gg.min(),hh.min(),rr.min(),u.min(),dd.min())<-1e-8 or np.any(abs(gg+hh.sum(1)+rr-Sd)>1e-8):raise ArithmeticError('SW budget')
  ground[day]=gg;heat[day]=hh;ref[day]=rr;direct[day]=J;U[day]=u;D[day]=dd;coeff[day]=a
 return ground,heat,ref,dict(direct=direct,U=U,D=D,coeff=coeff)

def inventory(q,s,z):
 d=np.sum(q[:,:,0]-q[:,:,5],axis=1,dtype=np.longdouble);w=np.sum(q[:,:,5],axis=1,dtype=np.longdouble)+s[:,0]
 H=np.sum(q[:,:,4],axis=1,dtype=np.longdouble)+s[:,1]+s[:,2]+np.longdouble(g)*z.astype(np.longdouble)*(d+w)
 return np.column_stack((d,w,H))

def heat(q,s,z,S,mu,alb,dt,*,sw_active,lw_active,scattering=True):
 q,s,z,S,mu,alb=(np.asarray(a,float) for a in (q,s,z,S,mu,alb));n=len(q)
 if q.shape!=(n,2,8) or s.shape!=(n,4) or any(v.shape!=(n,) for v in (z,S,mu,alb)) or n==0:raise ValueError('finite batch shape')
 # Original Q108 vector phase projection and Q45 per-row surface decode;
 # no approximation to endpoint phase or layer work.
 q,geo=base.q114.q108.geometry(q,z);T=geo['T'];Ts,Td,_=Q.col.ground.surface_decode(s,P0,Q.CS,Q.CD);I=ice(q);tau=K0*2.5*I
 groundLW,airLW,olr,LW=lw(Ts,T,q,lw_active,scattering);eff,cloudSW,ref,SW=sw(S,mu,alb,tau,sw_active)
 ASR=S-ref;frac=q[:,:,0]-q[:,:,5];frac=frac/frac.sum(1)[:,None];H=Q.q95.SENS*(Ts-T[:,0]);C=Q.q95.COND*(Ts-Td);F=.08*eff[:,None]*frac+cloudSW+airLW;F[:,0]+=H;Fs=.92*eff+groundLW-H-C;Fd=C
 err=F.sum(1)+Fs+Fd-ASR+olr
 if np.any(abs(err)>1e-8):raise ArithmeticError('coupled radiative flux book')
 r=q.copy();ss=s.copy();r[:,:,4]+=dt*F;ss[:,1]+=dt*Fs;ss[:,2]+=dt*Fd;r,G1=base.q114.q108.geometry(r,z);Q.col.ground.surface_decode(ss,P0,Q.CS,Q.CD)
 led=inventory(r,ss,z)-inventory(q,s,z);led[:,2]-=dt*(ASR-olr)
 if np.max(abs(led[:,:2]))>1e-8 or np.max(abs(led[:,2]))>1e-3:raise ArithmeticError('actual endpoint energy')
 if np.any(r[:,:,0]!=q[:,:,0]) or np.any(r[:,:,1:4]!=q[:,:,1:4]) or np.any(r[:,:,5]!=q[:,:,5]):raise ArithmeticError('radiation moves no mass or momentum')
 dE=G1['E']-geo['E'];work=geo['Pi']*(G1['h']-geo['h']);phaseResidual=np.max(abs(dE-dt*F-np.column_stack((-work,work))),axis=1)
 if np.max(phaseResidual)>2e-6:raise ArithmeticError('moving work budget')
 flux=dict(ASR=ASR,OLR=olr,surfaceHeat=Fs,layerHeat=F,deepHeat=Fd,reflection=ref,cloudSW=cloudSW,groundLW=groundLW,airLW=airLW,groundSW=.92*eff,airSW=.08*eff[:,None]*frac+cloudSW,tau=tau,ice=I,T=T,endT=G1['T'],endIce=ice(r),endSurfaceT=Q.col.ground.surface_decode(ss,P0,Q.CS,Q.CD)[0],ledger=np.asarray(led,float),work=work,workResidual=phaseResidual)
 return r,ss,flux,dict(**{'lw'+k:v for k,v in LW.items()},**{'sw'+k:v for k,v in SW.items()})

def scalar_heat(q,s,z,S,mu,alb,dt,**opts):
 rows=[base.heat(qq,ss[None,:],float(zz),float(S0),float(mu0),float(al),dt,**opts)for qq,ss,zz,S0,mu0,al in zip(q,s,z,S,mu,alb)]
 return np.stack([r[0]for r in rows]),np.concatenate([r[1]for r in rows]),{k:np.stack([r[2][k]for r in rows])for k in rows[0][2]},{k:np.stack([r[3][k]for r in rows])for k in rows[0][3]}
