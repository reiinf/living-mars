"""Continuation of actual Q175 split atmosphere with finite-only Q178
optical bound and variable-gas Q179 continuum extension. No empirical table.
"""
from pathlib import Path
import math,sys,importlib.util,types,inspect,numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
X=load('q181_q175',D/'Q-175/model.py');O=X.O;F=X.F;Q=X.Q;K=X.K;B=X.B;A=X.A;p=X.p;G=X.G;RD=X.RD
Y=load('q181_q179',D/'Q-179/model.py');BUDGET=2e-5
def terminal(T,P,r,R,cp,xd,water):
 # Exact Q157 supported branch (actual gas R/cp, density, CO2 viscosity).
 try:return dict(Q.terminal(T,P,r,R,cp,xd,water),extension=0.)
 except ValueError as ex:
  if str(ex)!='Q155 finite Re<=10, Mach<=.01 domain':raise
 # Q179 strict continuum low-M extension, with actual variable-gas
 # density and gamma instead of Q179's original pure-CO2 fixed gas.
 mu=Q.D155.vmu(T);rho=P/(R*T);diam=2*r;lam=mu/P*math.sqrt(math.pi*R*T/2);Kn=lam/diam;gamma=cp/(cp-R)
 if not Kn<Y.KNMAX:raise ValueError('Q179 extension restricted to continuum Kn_d<.01')
 cs=math.sqrt(gamma*R*T);sl=Q.D155.slip(Kn);vs=2*G*(917-rho)*r*r/(9*mu);a=rho*diam/mu;Fg=4*math.pi/3*r**3*(917-rho)*G
 limit=min(vs*sl,Y.REMAX/a,Y.MAMAX*cs)
 def f(v):return 3*math.pi*mu*diam*v*(1+.15*(a*v)**.687)/sl-Fg
 if not vs>0 or f(limit)<=0:raise ValueError('Q179 terminal root outside Re<45 or Ma<.1')
 v=brentq(f,0.,limit,xtol=5e-15);Re=a*v;Ma=v/cs
 if not(0<Re<Y.REMAX and 0<Ma<Y.MAMAX):raise ValueError('Q179 strict terminal Re/Mach domain')
 Fd=f(v)+Fg;tau=4*math.pi/3*r**3*917/(3*math.pi*mu*diam/sl*(1+.15*(1+.687)*Re**.687));err=Fd/Fg-1
 if abs(err)>2e-13:raise ArithmeticError('terminal force check')
 return dict(v=v,Kn=2*Kn,KnD=Kn,Re=Re,Mach=Ma,rho=rho,mu=mu,tau=tau,force=err,lambdaM=lam,gamma=gamma,extension=1.)
def radius(q,C,V,vl,I,N,z,Rs,cp,enabled=(True,True)):
 # Exact Q175 explicit split radius function, extended callback only.
 counts=[]
 def capture(*args):
  d=terminal(*args);counts.append(d);return d
 fn=K.clone(X.radius,Q=types.SimpleNamespace(**dict(vars(Q),terminal=capture)));z0=fn(q,C,V,vl,I,N,z,Rs,cp,enabled)
 ids=np.argwhere(I>0);flag=np.zeros_like(I);force=flag.copy();relax=flag.copy()
 for (i,j),val in zip(ids,counts):flag[i,j]=val['extension'];force[i,j]=val['force'];relax[i,j]=val['tau']
 return dict(**z0,extension=flag,force=force,tau=relax)
def wave(x):
 x=np.maximum(np.asarray(x),.001);return 4*(1+6*x**(-2/3)+11/x)*(1+6*x**(-2/3)+13/x)*1.000001
class FinitePolicy:
 def __init__(self):
  self.opt=O.getopt();o=self.opt.O;self.o=o
  den=2+float(o.A[:,1:13].min())**2-float(o.A[:,13:].max())**2
  if den<=0:raise ValueError('Q178 Rayleigh bound domain')
  self.F=1+3/den;self.upper=max(float(wave(.001)),(4*.001*self.F+8/3*.001**4*self.F*self.F)*1.000001)
  # Q178 native actual Q144 thermal quadrature, no empirical interpolation.
  self.blocks=[]
  for lo,hi in (*o.BN,(2000,1e5)):
   lo=max(lo,10000/o.W[-1]);knots=10000/o.W;edges=np.r_[lo,np.sort(knots[(knots>lo)&(knots<hi)]),hi];nu,wt=o.gauss_intervals(edges,2);self.blocks.append((10000/nu,wt,nu))
 def bound(self,T,r):
  if r>100:return np.full(37,self.upper)
  res=[float(wave(2*math.pi*r/5))]
  for j,(lam,wt,nu) in enumerate(self.blocks):
   xx=2*math.pi*r/lam;v=np.where(xx<.001,(4*xx*self.F+8/3*xx**4*self.F*self.F)*1.000001,wave(xx));ww=wt if j!=len(self.blocks)-1 else wt*self.o.planck_nu(nu,T);res.append(float(ww@v/ww.sum()))
  return np.array(res)
 def choose(self,T,r,area,remaining):
  if not(160<=T<=270 and .8<=r<=250 and area>0 and remaining>=0):raise ValueError('Q178 supported positive optical row')
  # Large r>150 always direct; no empirical table or out-of-domain shortcut.
  if r>150:return 0,0.
  coarse=area*(self.upper+1)
  if coarse<=remaining:return 1,coarse
  if r<=100:
   cost=area*float(np.max(self.bound(T,r)+1))
   if cost<=remaining:return 2,cost
  return 0,0.
POL=None
def policy():
 global POL
 if POL is None:POL=FinitePolicy()
 return POL
def heat(q,C,s,V,vl,I,N,z,m,rec,Rs,cp,mode):
 q,a=X.geom(q,C,z,Rs,cp,V,vl,I);dt=rec[0];Ts,Td,_=K.ground.surface_decode(s,p,A.CS,A.CD);S,mu,_=O.Q133.sun_angles(m,rec);lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23);gt,op=O.Q133.gas_tau(q,C,a,Ts);M=np.zeros((m.n,2,37,3));ids=np.argwhere(I>0);dec=[];used=np.zeros(m.n)
 if mode=='cloud':
  r=O.optics_domain(I,N,a['T'],'explicit preheat')
  if len(ids):
   pol=policy();todo=[]
   for ix,(i,j) in enumerate(ids):
    rr=float(r[i,j]);area=float(N[i,j,2])*np.pi*rr*rr;kind,cost=pol.choose(float(a['T'][i,j]),rr*1e6,area,max(0,BUDGET-used[i]));used[i]+=cost
    if kind:M[i,j,:,0]=area # passive nonzero representative, not physical property
    else:todo.append((int(i),int(j),rr,area))
    dec.append((i,j,rr,area,kind,cost))
   from concurrent.futures import ThreadPoolExecutor
   def one(row):
    i,j,rr,area=row;return i,j,pol.opt.allmom(float(a['T'][i,j]),rr*1e6)*area
   with ThreadPoolExecutor(max_workers=3) as pool:
    for i,j,mo in pool.map(one,todo):M[i,j]=mo
 elif mode!='clear':raise ValueError('explicit optical mode')
 if np.any(used>BUDGET+1e-18):raise ArithmeticError('finite optical depth budget')
 gl,al,olr,sw,cloud,ref=O.full_flux(Ts,a['T'],gt,M,S,mu,alb);ASR=S-ref;frac=C.sum(-1);frac/=frac.sum(1)[:,None];H=A.q95.SENS*(Ts-a['T'][:,0]);Cd=A.q95.COND*(Ts-Td);F0=dt*(.08*sw[:,None]*frac+cloud+al);F0[:,0]+=dt*H;Fs=dt*(.92*sw+gl-H-Cd);Fd=dt*Cd
 out=q.copy();ss=s.copy();out[:,:,4]+=F0;ss[:,1]+=Fs;ss[:,2]+=Fd;out,b=X.geom(out,C,z,Rs,cp,V,vl,I);A.account(q,a,out,b,z)
 if np.max(abs(F0.sum(1)+Fs+Fd-dt*(ASR-olr)))>1e-6:raise ArithmeticError('explicit heat book')
 return out,ss,dict(ASR=dt*ASR,OLR=dt*olr,rowIds=ids,rows=M[ids[:,0],ids[:,1]] if len(ids) else np.zeros((0,37,3)),gasN=op['N'],gasPr=op['pr'],T=a['T'],Ts=Ts,S=S,mu=mu,alb=alb,gl=gl,al=al,sw=sw,cloudSW=cloud,reflect=ref,decisions=np.asarray(dec).reshape(-1,6),budgetUsed=used)
def step(*args,**kwargs):
 fn=K.clone(X.step,radius=radius,heat=heat)
 return fn(*args,**kwargs)
