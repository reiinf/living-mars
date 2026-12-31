"""Finite-volume, mechanically equilibrated, finite-energy isothermal film.
Isolated B+wall escrow, no A replenishment, frozen conditional geometry.
"""
from pathlib import Path
import sys,importlib.util,math
from dataclasses import dataclass
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import solve_banded
P=Path(__file__).resolve().parent;D=P.parent
spec=importlib.util.spec_from_file_location('q261_q255',D/'Q-255/model.py');k=importlib.util.module_from_spec(spec);sys.modules[spec.name]=k;spec.loader.exec_module(k)
m=k.m;q=k.q;old=k.old;RV=k.RV;R=m.R;RU=m.RU;MW=m.MW;MD=m.MD;CP=k.CP;RI=k.RI;TM=k.TM;PR=m.PR;LO=m.LO
@dataclass(frozen=True)
class PathSpec:
 Ai:float;A:float;L:float;r:float;N:int
 @property
 def dx(self):return self.L/self.N
 @property
 def cellV(self):return self.A*self.dx
@dataclass(frozen=True)
class System:
 d:float;w:float;U:float;V0:float;C:float;capacity:float;paths:tuple;alpha:float=1.;kn:bool=True;binary:str='wallace'
 @property
 def volumes(self):return np.concatenate([np.full(p.N,p.cellV)for p in self.paths])
 @property
 def gasFilmV(self):return float(self.volumes.sum())

def thermo(sys,nv,ice):
 nv=np.asarray(nv,float);vol=sys.volumes;wf=float(nv.sum()*MW);wb=sys.w-ice-wf
 if min(nv)<-1e-22 or not 0<=ice<=sys.capacity+1e-17 or wb<-1e-14:raise ValueError('finite film inventory')
 wb=max(0.,wb)
 def point(T):
  def gas(v):
   i=wb-v;Vg=sys.V0-(ice+i)/RI;Vb=Vg-sys.gasFilmV
   if Vb<=0:raise ValueError('finite bulk void')
   P0=(sys.d*R+(wf+v)*RV)*T/Vg;pv=v*RV*T/Vb
   return P0,pv,Vg,Vb,i
  def residual(v):
   P0,pv,*_=gas(v);return pv-m.q225.p_eq(T,P0,0.)
  v=wb if wb==0 or residual(wb)<=0 else brentq(residual,0.,wb,xtol=5e-324,rtol=9e-16,maxiter=150)
  P0,pv,Vg,Vb,i=gas(v);U=sys.C*T+sys.d*(CP-R)*T+(wf+v)*(old.hv(T)-RV*T)+(ice+i)*(old.hc(T,'ice')-PR/RI)
  return U,(P0,pv,Vg,Vb,i,v)
 u0=point(LO)[0];u1=point(TM-.02)[0]
 if not u0-1e-7<=sys.U<=u1+1e-7:raise ValueError('pure ice finite common-temperature domain')
 T=brentq(lambda T:point(T)[0]-sys.U,LO,TM-.02,xtol=1e-11,rtol=9e-16);U,(P0,pvb,Vg,Vb,iB,vB)=point(T);c=P0/(RU*T);x=nv/(c*vol);nd=c*vol-nv;ndB=c*Vb-vB/MW
 if min(nd)<-1e-18 or ndB<=0 or max(x)>.25 or min(x)<-1e-14 or not 50<=P0<=50000:raise ValueError('film common-pressure composition domain')
 xb=pvb/P0;S=sys.C*math.log(T/TM)+(ice+iB)*q.s_c(T,'ice');S+=ndB*MD*q.s_d(T,P0-pvb)+(vB*q.s_v(T,pvb)if vB else 0.)
 for ni,di,xi in zip(nv,nd,x):S+=di*MD*q.s_d(T,P0*(1-xi))+(ni*MW*q.s_v(T,P0*xi)if ni else 0.)
 if abs((nd.sum()+ndB)*MD-sys.d)>2e-14:raise ArithmeticError('dry closure')
 return dict(T=T,P=P0,c=c,xb=xb,pvb=pvb,bulkV=Vb,bulkVapor=vB,bulkIce=iB,bulkDry=ndB*MD,nv=nv,nd=nd,x=x,frost=ice,U=float(U),S=float(S),totalWater=sys.w,totalDry=sys.d,filmWater=wf,filmDry=float(nd.sum()*MD))

def make(B,ice,e,grid,alpha=1.,seed=0.,perturb=0.):
 # B is Q255 endpoint phase of receiver; its gas is carved once into
 # existing film volumes, not a new gas reservoir. Seed uses existing
 # condensed B mass only; perturb relocates vapor within same U/W/d.
 orig=ice;ice+=seed
 if seed>B['i']+1e-18:raise ValueError('no borrowed seed ice')
 pp=[]
 for ix,(Ai,Ag,L,r) in enumerate(k.paths(e,ice)):
  if L<=0:raise ValueError('finite film needs positive path length')
  N=grid if ix==0 else max(4,grid//2);pp.append(PathSpec(Ai,Ag,L,r,N))
 sys=System(B['d'],B['w']+orig,B['U'],B['V']+orig/RI,B['C'],e.capacity,tuple(pp),alpha,e.kn,e.binary)
 if sys.gasFilmV>B['Vg']*.01:raise ValueError('escrow volume guard')
 c=B['P']/(RU*B['T']);nv=c*sys.volumes*B['xv']*(1+perturb);s=thermo(sys,nv,ice)
 # shared gas pressure instant equil only after acoustic transit. Film
 # gas fractions/temperature within inherited supported mixture regime.
 if abs(s['T']-B['T'])>1e-7 and not perturb:raise ArithmeticError('initial temperature escrow')
 if abs(s['P']-B['P'])>1e-6 and not perturb:raise ArithmeticError('initial pressure escrow')
 return sys,s

def film_linear(path,oldn,c,c0,xb,z,dt,De):
 N=path.N;V=path.cellV;F=z-np.arange(1,N+1)*V*(c-c0);g=De*c*path.A/path.dx*dt;diag=np.full(N,c*V);upper=np.zeros(N-1);lower=np.zeros(N-1);rhs=oldn.copy();rhs[0]+=z
 for i in range(N-1):
  l=g+max(F[i],0.);rr=-g+min(F[i],0.);diag[i]+=l;upper[i]+=rr;lower[i]-=l;diag[i+1]-=rr
 gR=2*g # last cell center to bulk boundary is dx/2
 l=gR+max(F[-1],0.);rr=-gR+min(F[-1],0.);diag[-1]+=l;rhs[-1]-=rr*xb
 ab=np.zeros((3,N));ab[1]=diag;ab[0,1:]=upper;ab[2,:-1]=lower;x=solve_banded((1,1),ab,rhs,check_finite=False)
 vv=np.empty(N);dif=np.empty(N)
 for i in range(N):
  xn=x[i+1]if i+1<N else xb;dif[i]=(g if i+1<N else gR)*(x[i]-xn);vv[i]=dif[i]+F[i]*(x[i]if F[i]>=0 else xn)
 g0=2*g
 xs=(z+g0*x[0])/(z+g0)if z>=0 else x[0]+z*(1-x[0])/g0
 return x,F,vv,dif,xs,g0

def path_step(path,oldn,prev,guess,sys,dt):
 T,P0,c,xb=guess;D12=k.d12(T,P0,sys.binary);DK=(2/3)*path.r*math.sqrt(8*RV*T/math.pi);De=D12/(1+D12/DK)if sys.kn else D12;xeq=m.q225.p_eq(T,P0,0.)/P0;K=sys.alpha*path.Ai*P0/math.sqrt(2*math.pi*RV*T)/MW
 def trial(z):return film_linear(path,oldn,c,prev['c'],xb,z,dt,De)
 def rate(z):
  xs=trial(z)[4];delta=xeq-xs;eps=2e-13*max(abs(xs),xeq);return K*math.copysign(max(0.,abs(delta)-eps),delta)
 def fun(z):return z-dt*rate(z)
 z0=fun(0.)
 if abs(z0)<=1e-21:z=0.
 elif z0<0:
  hi=min(prev['frost']/MW,dt*K*xeq)
  if hi<=0:z=0.
  elif fun(hi)<=0:z=hi
  else:z=brentq(fun,0.,hi,xtol=5e-324,rtol=9e-16,maxiter=150)
 else:
  lo=-min((sys.capacity-prev['frost'])/MW,dt*K*max(xb,float(max(oldn/(prev['c']*path.cellV))),xeq))
  if lo>=0:z=0.
  elif fun(lo)>=0:z=lo
  else:z=brentq(fun,lo,0.,xtol=5e-324,rtol=9e-16,maxiter=150)
 x,F,vv,dif,xs,g0=trial(z);res=z-dt*rate(z)
 if min(x)<-1e-14 or max(x)>.25 or not 0<=xs<.25:raise ValueError('trial film composition guard')
 # Cap is only legitimate when no ice or geometrical capacity is left.
 if abs(res)>max(1e-19,2e-8*abs(z),dt*K*2e-14) and not (z>=0 and prev['frost']-z*MW<1e-16 or z<=0 and sys.capacity-prev['frost']+z*MW<1e-16):raise ValueError(f'HK implicit root residual z={z:.4e} res={res:.4e} dt={dt} xs={xs:.16e} xeq={xeq:.16e} K={K:.3e}')
 return c*path.cellV*x,z,dict(F=F,vflux=vv,diff=dif,xs=xs,z=z,residual=res,D12=D12,DK=DK,De=De,g0=g0,xeq=xeq,guessT=T,guessP=P0,guessC=c,guessXb=xb)

def step(sys,prev,dt):
 # Acoustic equilibration conditional: sound crossing much faster than
 # smallest accepted macrostep, no pressure wave simulation.
 if dt<max(p.L for p in sys.paths)/180.*5:raise ValueError('pressure equil acoustic time guard')
 guess=(prev['T'],prev['P'],prev['c'],prev['xb']);oldn=prev['nv'];recs=[]
 for nit in range(25):
  parts=[];recs=[];off=0;z=0.
  for p in sys.paths:
   part,zz,rec=path_step(p,oldn[off:off+p.N],prev,guess,sys,dt);parts.append(part);recs.append(rec);off+=p.N;z+=zz
  ice=prev['frost']-MW*z
  if ice<-1e-17 or ice>sys.capacity+1e-17:raise ValueError('shared wall cap, refine')
  ice=min(sys.capacity,max(0.,ice));n=np.concatenate(parts);after=thermo(sys,n,ice);g2=(after['T'],after['P'],after['c'],after['xb'])
  # Pressure/dry volume correction from exact finite closure. No separate
  # gas source; integrated total flux derives from cell total moles.
  if abs(g2[0]-guess[0])<=1e-9 and abs(g2[1]-guess[1])<=1e-6 and abs(g2[2]-guess[2])<=1e-10 and abs(g2[3]-guess[3])<=1e-11:break
  guess=g2
 else:raise ValueError('finite common P/T Picard convergence')
 ds=after['S']-prev['S']
 if ds<-2e-8:raise ValueError('finite film entropy guard')
 # Explicit local finite dry/vapour flux ledger, using exact common
 # density at accepted endpoint; mismatch of frozen iterate bounded.
 off=0;maxVr=maxDr=0.
 for p,r in zip(sys.paths,recs):
  sl=slice(off,off+p.N);off+=p.N;F=r['F'];vf=r['vflux'];z=r['z'];df=F-vf;dv=np.r_[z,vf[:-1]]-vf;dd=np.r_[0.,df[:-1]]-df;maxVr=max(maxVr,float(np.max(np.abs(after['nv'][sl]-prev['nv'][sl]-dv))));maxDr=max(maxDr,float(np.max(np.abs(after['nd'][sl]-prev['nd'][sl]-dd))))
 if maxVr>1e-16 or maxDr>1e-16:raise ValueError('local film flux closure')
 # Applicability screen for common-pressure stagnant film. Conservative
 # sound-speed lower proxy and pure CO2 viscosity inherit Q231 domain.
 for pp,rr in zip(sys.paths,recs):
  Tg,Pg,cg=rr['guessT'],rr['guessP'],rr['guessC'];lam=9e-6*(Tg/200.)*(600/Pg);Kn=lam/pp.r;u=max(abs(rr['z']),float(np.max(np.abs(rr['F']))))/(dt*cg*pp.A);Mach=u/180.;Re=cg*MD*u*2*pp.r/m.mu_co2(Tg);head=8*m.mu_co2(Tg)*pp.L*u/(pp.r**2*Pg)if pp.L>=20*pp.r else 0.
  if Kn>.01 or Mach>.1 or Re>1000 or head>.01:raise ValueError('conditional film Kn/Mach/Re/pressure head guard')
 return after,recs,dict(dt=dt,dS=ds,iterations=nit+1,vaporResidual=maxVr,dryResidual=maxDr)
