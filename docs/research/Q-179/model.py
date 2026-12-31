"""Loth low-M continuum extension beyond Q155 guard, not new calibration."""
from pathlib import Path
import math,sys,importlib.util,contextlib,json
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
B=load('q179_q155',D/'Q-155/model.py')
REMAX=45.;MAMAX=.1;KNMAX=.01
def drag(T,P,r,law='loth'):
 if law!='loth':return B.drag(T,P,r,law)
 # Preserve exact existing conditional regime. The newly supported branch is
 # independently restricted to continuum (Kn<.01), Re<45, Ma<.1 per Palmer.
 try:return B.drag(T,P,r,law)
 except ValueError as ex:
  if str(ex)!='Q155 finite Re<=10, Mach<=.01 domain':raise
 mu=B.vmu(T);rho=P/(B.RCO2*T);d=2*r;lam=mu/P*math.sqrt(math.pi*B.RCO2*T/2);K=lam/d
 if not K<KNMAX:raise ValueError('Q179 extension restricted to continuum Kn_d<.01')
 cs=math.sqrt(B.GAMMA*B.RCO2*T);C=B.slip(K);vs=2*B.g*(B.RHO-rho)*r*r/(9*mu);Fgrav=math.pi*d**3*(B.RHO-rho)*B.g/6
 if not vs>0:raise ValueError('positive effective buoyant weight')
 a=rho*d/mu
 # Root bracket lies entirely inside the cited low-M/low-Re branch. No clipping.
 # Reject if force has not crossed weight before either strict domain boundary.
 limit=min(vs*C,REMAX/a,MAMAX*cs)
 def f(v):return 3*math.pi*mu*d*v*(1+.15*(a*v)**.687)/C-Fgrav
 if f(limit)<=0:raise ValueError('Q179 terminal root outside Re<45 or Ma<.1')
 v=brentq(f,0.,limit,xtol=5e-15);Re=a*v;Ma=v/cs
 if not (0<Re<REMAX and 0<Ma<MAMAX):raise ValueError('Q179 strict terminal Re/Mach domain')
 Cd=24/Re*(1+.15*Re**.687)/C;Fd=math.pi/8*rho*d*d*Cd*v*v
 tau=(math.pi/6*d**3*B.RHO)/(3*math.pi*mu*d/C*(1+.15*(1+.687)*Re**.687))
 if abs(Fd/Fgrav-1)>2e-13:raise ArithmeticError('terminal force check')
 return dict(v=v,vStokes=vs,lambdaM=lam,Kn=2*K,KnD=K,slip=C,rho=rho,mu=mu,Re=Re,Mach=Ma,Cd=Cd,Fd=Fd,Fg=Fgrav,tau=tau,law='loth',forceRelative=Fd/Fgrav-1,domain='Q179 continuum extension')

def full_mach_delta(d):
 """Diagnostic Eq.15–18 at same actual velocity, never used to open domain.
 Uses high-precision cancellation-safe free-molecular expression for small Ma.
 """
 import mpmath as mp
 with mp.workdps(40):
  M=mp.mpf(d['Mach']);Re=mp.mpf(d['Re']);S=M*mp.sqrt(B.GAMMA/2)
  Cfm=(1+2*S*S)*mp.exp(-S*S)/(S**3*mp.sqrt(mp.pi))+(4*S**4+4*S*S-1)*mp.erf(S)/(2*S**4)+2*mp.sqrt(mp.pi)/(3*S)
  J=mp.mpf('2.26')-mp.mpf('.1')/M+mp.mpf('.14')/M**3
  Cf=Cfm/(1+(Cfm/J-1)*mp.sqrt(Re/45));C0=mp.mpf(d['Cd']);C=(C0+M**4*Cf)/(1+M**4)
  # Also compare the omitted continuum Clift-Gauvin term Eq.8.
  cg=mp.mpf('.42')/(1+42500/Re**mp.mpf('1.16'))
  return dict(Cdfm=float(Cfm),CdfmRe=float(Cf),machWeight=float(M**4/(1+M**4)),fullCd=float(C),fullRelative=float(C/C0-1),cliftGauvinTerm=float(cg),cliftGauvinRelative=float(cg/C0))
@contextlib.contextmanager
def scoped(q173):
 old=q173.B.Q155.drag
 try:q173.B.Q155.drag=drag;yield
 finally:q173.B.Q155.drag=old
