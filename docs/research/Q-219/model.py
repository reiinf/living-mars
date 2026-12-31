"""Research-only finite warm surface decoder and conservative local contacts.
Original thermal caloric gauge from Q182/Q45. Separate isobaric finite
chamber is not a new atmospheric dynamics or a geographical evaporation rate.
"""
from pathlib import Path
import sys,importlib.util,inspect,math
from dataclasses import dataclass
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent

def load(name,path):
 spec=importlib.util.spec_from_file_location(name,D/path);m=importlib.util.module_from_spec(spec);sys.modules[name]=m;spec.loader.exec_module(m);return m
q=load('q219_q182','Q-182/model.py');p=q.p;g=q.ground
CS=q.CS;TM=q.TM;LO,HI=q.v.LO,q.v.HI;RV,R=q.RV,q.R
G=q.G;PREF=q.sat(p.tref,'ice');LVREF=q.hv(p.tref)-q.hc(p.tref,'ice')

def check_finite(*a):
 if not all(math.isfinite(float(x)) for x in a):raise ValueError('nonfinite stock or control')

def sat(T):return q.sat(T,'ice' if T<=TM else 'liquid')
def hs(T,f):
 if T<TM and f!=0 or T>TM and f!=1 or not 0<=f<=1:raise ValueError('unstable surface phase encoding')
 return (1-f)*q.hc(T,'ice')+f*q.hc(T,'liquid') if 0<f<1 else q.hc(T,'liquid' if f else 'ice')

def encode(F,T,f=None,cs=CS):
 check_finite(F,T,cs)
 if F<0 or cs<=0 or not LO<=T<=HI:raise ValueError('surface stock/temperature')
 if f is None:f=1. if T>TM else 0.
 return cs*T+F*hs(T,f)

@dataclass(frozen=True)
class Surface:
 T:float;I:float;L:float

# Exactly the Q182 cold scalar root evaluation and tolerance on valid cold
# inputs; new branch for latent plateau & warm water. No adjustment of mass.
def surface(F,E,cs=CS,pressure=None):
 F,E,cs=map(float,(F,E,cs));check_finite(F,E,cs)
 if F<0 or cs<=0:raise ValueError('surface stock/capacity')
 em=cs*TM+F*q.hc(TM,'ice');ep=cs*TM+F*q.hc(TM,'liquid')
 if E<em:
  if E<cs*LO+F*q.hc(LO,'ice'):raise ValueError('surface outside cold bound')
  T=brentq(lambda t:cs*t+F*q.hc(t,'ice')-E,LO,TM,xtol=1e-10);L=0.
 elif E>ep:
  if E>cs*HI+F*q.hc(HI,'liquid'):raise ValueError('surface outside warm bound')
  T=brentq(lambda t:cs*t+F*q.hc(t,'liquid')-E,TM,HI,xtol=1e-10);L=F
 else:
  T=TM;L=F*((E-em)/(ep-em)) if ep>em else 0.
 if pressure is not None:
  check_finite(pressure)
  if pressure<=0 or (F>0 and sat(T)>=pressure):raise ValueError('condensed surface at/below saturation pressure; boiling/outflow unsupported')
 return Surface(T,F-L,L)

def sv(T,pv):
 if pv<=0:raise ValueError('finite positive gas partial pressure')
 return p.cpv*math.log(T/p.tref)+LVREF/p.tref-RV*math.log(pv/PREF)
def sc(T,k):return sv(T,q.sat(T,k))-(q.hv(T)-q.hc(T,k))/T

def S_surface(F,E,cs=CS):
 a=surface(F,E,cs)
 return cs*math.log(a.T/p.tref)+(a.I*sc(a.T,'ice') if a.I else 0.)+(a.L*sc(a.T,'liquid') if a.L else 0.)

@dataclass(frozen=True)
class Air:
 T:float;V:float;I:float;L:float;pv:float;pd:float

def saturation_mass(T,d,W,P0):
 es=sat(T);den=P0-es
 return min(W,R/RV*d*es/den) if den>0 else W

def point_air(T,d,W,P0,f):
 v=saturation_mass(T,d,W,P0);c=W-v
 H=p.cp*d*T+v*q.hv(T)+c*hs(T,f)
 return H,v,c

def air(d,W,H,P0):
 d,W,H,P0=map(float,(d,W,H,P0));check_finite(d,W,H,P0)
 if d<=0 or W<0 or P0<=0:raise ValueError('air stock/pressure')
 # All-vapour branch, including exact dry state. Avoid evaluating a zero
 # gas entropy logarithm and avoid reconstructing water if no inventory.
 Tv=(H-W*(q.hv(TM)-p.cpv*TM))/(p.cp*d+p.cpv*W)
 if LO<=Tv<=HI and W<=saturation_mass(Tv,d,W,P0):
  T=Tv;v=W;i=l=0.
 else:
  em,vm,cm=point_air(TM,d,W,P0,0.);ep,vp,cp=point_air(TM,d,W,P0,1.)
  if vm!=vp:raise ArithmeticError('triple vapor anchor')
  if H<em:
   if H<point_air(LO,d,W,P0,0.)[0]:raise ValueError('air cold bound')
   T=brentq(lambda t:point_air(t,d,W,P0,0.)[0]-H,LO,TM,xtol=1e-10);_,v,i=point_air(T,d,W,P0,0.);l=0.
  elif H>ep:
   if H>point_air(HI,d,W,P0,1.)[0]:raise ValueError('air warm bound')
   T=brentq(lambda t:point_air(t,d,W,P0,1.)[0]-H,TM,HI,xtol=1e-10);_,v,l=point_air(T,d,W,P0,1.);i=0.
  else:
   T=TM;v=vm;l=cm*((H-em)/(ep-em)) if ep>em else 0.;i=cm-l
 pv=P0*RV*v/(R*d+RV*v);pd=P0-pv
 return Air(T,v,i,l,pv,pd)

def S_air(d,W,H,P0):
 a=air(d,W,H,P0)
 return d*(p.cp*math.log(a.T/p.tref)-R*math.log(a.pd/PREF))+(a.V*sv(a.T,a.pv) if a.V else 0.)+(a.I*sc(a.T,'ice') if a.I else 0.)+(a.L*sc(a.T,'liquid') if a.L else 0.)

@dataclass(frozen=True)
class Contact:
 # Fixed external P, H_s + H_air is conserved (mechanical p dV accounted
 # by enthalpy, not by rigid-volume internal energy). No momentum evolution.
 F:float;E:float;W:float;H:float;d:float;P:float;Cs:float=CS
 def decode(self):return surface(self.F,self.E,self.Cs,self.P),air(self.d,self.W,self.H,self.P)
 def S(self):return S_surface(self.F,self.E,self.Cs)+S_air(self.d,self.W,self.H,self.P)

def thermal(c,dt,K):
 check_finite(dt,K)
 if dt<0 or K<0:raise ValueError('invalid heat contact')
 s,a=c.decode();drive=s.T-a.T;want=dt*K*drive
 if want==0:return c,0.
 # Implicit, backward-Euler two-reservoir contact. An equilibrium bracket
 # can be bounded by the energy required to bring one reservoir to the
 # other's opening temperature (including possible latent transitions).
 # Use bisection over a monotone end-temperature defect and only accept a
 # finite trial with both branches in range. No crossing or artificial heat.
 from dataclasses import replace
 def trial(x):return replace(c,E=c.E-x,H=c.H+x)
 def f(x):
  ss,aa=trial(x).decode();return x-dt*K*(ss.T-aa.T)
 hi=min(abs(want),abs(c.E-encode(c.F,a.T,1. if a.T>TM else 0.,c.Cs)))
 # When receiver is on plateau, sender can be at different temperature;
 # sender bound at receiver initial T may lie outside its latent interval
 # only by roundoff. Shrink if pressure guard bites; fail closed if root
 # not bracketed, rather than fabricate a thermal path.
 if hi==0:return c,0.
 sign=math.copysign(1.,want)
 try:
  end=f(sign*hi)
 except ValueError:
  # original want may try heating receiver beyond domain. Search maximal
  # supported transfer along this direction. Validity monotone locally.
  low=0.;high=hi
  for _ in range(80):
   mid=(low+high)*.5
   try:f(sign*mid);low=mid
   except ValueError:high=mid
  hi=low;end=f(sign*hi)
 if sign*end<0:raise ValueError('thermal contact root outside supported bracket')
 h=brentq(f,min(0.,sign*hi),max(0.,sign*hi),xtol=1e-10)
 out=trial(h);ss,aa=out.decode()
 if drive*(ss.T-aa.T)<-1e-8:raise ArithmeticError('thermal contact crossing')
 if out.S()-c.S() < -max(5e-8,8*np.finfo(float).eps*abs(c.S())):raise ArithmeticError('heat entropy loss')
 return out,h

def exchange(c,dt,k):
 """Finite pressure-driven transfer with exact donor limitation and
 saturation crossing guard. Flow magnitude conditional k; no calibrated rate.
 Packet carries donor-vapour enthalpy. Positive return evaporation to air.
 """
 check_finite(dt,k)
 if dt<0 or k<0:raise ValueError('invalid mass contact')
 s,a=c.decode();drive=sat(s.T)-a.pv
 if drive==0 or k*dt==0:return c,0.,0.,0.
 evap=drive>0;donor=c.F if evap else a.V
 if donor==0:return c,0.,0.,0.
 donorT=s.T if evap else a.T;h=q.hv(donorT)
 # Positive entropy force for each permitted direction: thermal accommodation
 # cp_v*(r-1-ln r) plus partial-pressure log. In exact dry chamber limit,
 # entropy slope is positive infinite; stored audit uses None for that case.
 r=donorT/(a.T if evap else s.T)
 force=(p.cpv*(r-1-math.log(r))+RV*math.log(sat(s.T)/a.pv if evap else a.pv/sat(s.T))) if a.pv>0 else None
 if force is not None and force< -1e-9:raise ArithmeticError('wrong entropy force')
 from dataclasses import replace
 sg=1. if evap else -1.;amount=min(donor,abs(drive)*k*dt)
 def trial(m):
  x=sg*m;return replace(c,F=c.F-x,E=c.E-x*h,W=c.W+x,H=c.H+x*h)
 def defect(m):
  ss,aa=trial(m).decode();return sg*(sat(ss.T)-aa.pv)
 try:end=defect(amount)
 except ValueError:
  # Refuse a step outside the supported temperature/pressure domain;
  # caller may refine. No silently clipping mass/energy.
  raise ValueError('candidate mass exchange leaves supported domain')
 if end < 0:amount=brentq(defect,0.,amount,xtol=5e-18)
 out=trial(amount);deltaS=out.S()-c.S();tol=max(5e-8,8*np.finfo(float).eps*abs(c.S()))
 if deltaS < -tol:raise ValueError('finite exchange entropy loss; reduce step')
 if min(out.F,out.W)<0:raise ArithmeticError('negative post donor')
 return out,sg*amount,sg*amount*h,force

def contact(c,dt,K,k):
 a,h=thermal(c,dt,K);b,m,e,force=exchange(a,dt,k)
 return b,dict(heat=h,waterToAir=m,vapourEnthalpy=e,massAffinity=force,dS=b.S()-c.S(),heatDS=a.S()-c.S(),massDS=b.S()-a.S())

def patched_step(phase=None):
 """Narrow exact Q182 microstep correction. No live module mutation.
 Q164 atmospheric/ground operators and guards remain untouched. Only sealed
 branch declared here; external molecular path remains dilution-limited.
 Optional compatible warm pore decoder (Q218) injected for research only.
 The original pressure and cold microstep root remain unchanged.
 """
 src=inspect.getsource(q.step);old="surface=lambda E:brentq(lambda t:CS*t+F*hc(t,'ice')-E,v.LO,TM,xtol=1e-10)"
 assert src.count(old)==1 and src.count('def step(')==1
 src=src.replace(old,"surface=lambda E:_surface_decoder(F,E,CS,Pb).T").replace('def step(','def step_warm_surface(')
 scope=dict(q.__dict__);scope['_surface_decoder']=surface
 if phase is not None:scope['phase']=phase
 exec(compile(src,'<Q219 bounded Q182 warm-surface microstep>','exec'),scope)
 raw=scope['step_warm_surface']
 def sealed(Q,S,TD,y,x,rec,law,micro=10.):
  if law!='sealed':raise ValueError('Q219 only sealed microstep; gas transport not validated here')
  return raw(Q,S,TD,y,x,rec,law,micro)
 return sealed

def sealed_micro(F,E,y,V,pressure,K,seconds,micro,*,pore_phase=q.phase,pore_entropy=None,old=False):
 """The actual Q182 sealed split contact, no atmospheric stage or pore mass
 transfer. Use original scalar root exactly for `old` archive comparison.
 Optional Q218 replaces the separate rigid-pore closure, independently tested.
 Warm trajectories are accepted only if finite and each contact keeps the
 declared temperature/pressure support and nonnegative entropy (new EOS).
 """
 check_finite(F,E,V,pressure,K,seconds,micro)
 if F<0 or V<=0 or pressure<=0 or K<0 or seconds<0 or micro<=0:raise ValueError('invalid finite sealed controls')
 yy=np.array(y,float,copy=True);En=float(E);t=0.;heat=0.;rows=[]
 for _ in range(math.ceil(seconds/micro)):
  h=min(micro,seconds-t)
  if h<=0:break
  ph=pore_phase(yy,V)
  Ts=brentq(lambda t:CS*t+F*q.hc(t,'ice')-En,LO,TM,xtol=1e-10) if old else surface(F,En,CS,pressure).T
  s0=S_surface(F,En)+pore_entropy(yy,V) if pore_entropy is not None else None
  flux=K*h*(Ts-ph[0]);yn=yy.copy();yn[2]+=flux;en=En-flux;pn=pore_phase(yn,V)
  ss=surface(F,en,CS,pressure)
  if (Ts-ph[0])*(ss.T-pn[0])< -1e-8:raise ValueError('explicit sealed contact crossed same-temperature equilibrium, refine')
  ds=(S_surface(F,en)+pore_entropy(yn,V)-s0) if s0 is not None else None
  if ds is not None and ds< -1e-7:raise ValueError('sealed contact entropy loss')
  if abs((en-En)+(yn[2]-yy[2]))>5e-8:raise ArithmeticError('sealed heat finite ledger')
  t+=h;heat+=flux;yy,En=yn,en
  rows.append(dict(t=t,dt=h,heat=float(flux),E=En,y=yy.tolist(),Ts=ss.T,Is=ss.I,Ls=ss.L,pore=pn.tolist(),dS=ds))
 if abs(t-seconds)>1e-8:raise ArithmeticError('incomplete sealed step')
 return En,yy,dict(heat=float(heat),steps=len(rows),history=rows)
