"""Warm finite salt/halite + vapor gas paths on Q44/Q40 gauge. No Henry or IX."""
from pathlib import Path
from dataclasses import dataclass,replace,asdict
import importlib.util,sys,math
from scipy.optimize import brentq
import numpy as np
P=Path(__file__).resolve().parents[2]
def load(name,path):
 s=importlib.util.spec_from_file_location(name,P/path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
old=load('q63_residue','Q-44/residue/model.py')
path=load('q63_path','Q-57/gas-path/model.py')
R,T0,RV,CV,CVW,UV0=old.R,old.T0,old.RV,old.CV,old.CVW,old.UV0
MW=R/RV;MS=old.MW
# Q57 is locally loaded: bridge its gas helper to actual Q44 Q40 caloric constants.
# inert Q57 U is absolute Cv*T, so subtract Cv*T0*n in Q44 ledger;
# vapor helper retains same 0C liquid gauge, with actual Q40 Cv and UV0.
path.v.CVV=CVW*MW;path.v.U0=UV0*MW
Gas=path.v.Mix;PathEdge=path.Path
def phi(t,m):
 if not math.isfinite(t) or not math.isfinite(m) or not .2<=t<=25 or not 0<=m<=6.16:raise ValueError('warm activity domain')
 if m==0:return 1.
 # Partanen & Partanen 2020 eqs 2,6,16,17; interpolate source alpha Table 1 at 5K nodes.
 a=float(np.interp(t,[0,5,10,15,20,25],[1.1293,1.1376,1.1462,1.1552,1.1646,1.1744]))
 b1=.0077+.0031853*t-.00002517*t*t;b2=.01328-.0003647*t+.0000027*t*t
 B=1.4;y=B*math.sqrt(m)
 # Analytic expansion for cancellation at small m, derivative y²/(1+y)².
 f=sum((-1)**k*(k+1)*y**(k+3)/(k+3) for k in range(8)) if y<.01 else 1+y-2*math.log1p(y)-1/(1+y)
 return 1-a*f/(B**3*m)+b1*m/2+2*b2*m*m/3
def aw(t,m):
 return math.exp(-2*.018015*m*phi(t,m))
def msat(t):
 if not .2<=t<=25:raise ValueError('warm solubility domain')
 return float(np.interp(t,[0,5,10,15,20,25],[6.097,6.105,6.115,6.127,6.141,6.157]))
def psat(t):return old.q42.q40.ads.supercooled(t+T0)
@dataclass(frozen=True)
class Box:
 V:float;cap:float;W:float;S:float;I:float;E:float;Hs:float=0.
 def check(self):
  if not all(math.isfinite(x) for x in vars(self).values()) or min(self.W,self.S,self.I)<0 or min(self.V,self.cap,self.I)<=0 or not -70000<=self.Hs<=70000:raise ValueError('finite warm box')
 def phase(self,t,w):
  self.check()
  if not .2<=t<=25 or not 0<=w<=self.W:raise ValueError('warm phase domain')
  sd=min(self.S,w*MS*msat(t));ss=self.S-sd;m=sd/(w*MS) if w else (msat(t) if self.S else 0.)
  if t<=10:
   # Actual Q44 phase primitive, recalibrate only retained solid split/enthalpy via new saturation.
   a=old.Box(self.V,self.cap,self.W,self.S,0.,self.I,Hs=self.Hs).phase(t,w)
   E=a['E']-self.Hs*(ss-a['ss']);vg=a['Vg'];pv=a['pv'];pi=a['pi']
  else:
   vg=self.V-w/1000-self.S/2160
   if vg<.01*self.V:raise ValueError('gas void reserve')
   pv=(self.W-w)*RV*(T0+t)/vg;pi=self.I*R*(T0+t)/vg
   # Identical Q44 reference, actual Q34 phase enthalpy and Q40 gas U. No cold gauge.
   E=old.q42.q34.phase.enthalpy(w,self.S,0.,t,self.cap)-self.Hs*ss+(CV*self.I+CVW*(self.W-w))*t+UV0*(self.W-w)
  a=aw(t,min(m,msat(t)));peq=a*psat(t)
  return dict(t=t,w=w,v=self.W-w,sd=sd,ss=ss,m=m,aw=a,Vg=vg,pv=pv,pi=pi,p=pv+pi,E=E,peq=peq,drive=pv-peq)
 def eqT(self,t):
  a=self.phase(t,0.)
  if a['drive']<=0:return a
  # Cap bracket to positive void, rather than evaluating impossible full-liquid volume.
  # Current benchmarks all fit, but this is finite geometry guard.
  limit=min(self.W,.989*self.V*1000-self.S*1000/2160)
  if limit<0:raise ValueError('salt occupies headspace')
  b=self.phase(t,limit)
  if b['drive']>0:raise ValueError('equilibrium exceeds headspace capacity')
  w=brentq(lambda w:self.phase(t,w)['drive'],0.,limit,xtol=1e-16)
  return self.phase(t,w)
 def state(self):
  self.check()
  t=brentq(lambda t:self.eqT(t)['E']-self.E,.2,25.,xtol=1e-11)
  a=self.eqT(t)
  if abs(a['E']-self.E)>1e-6:raise ValueError('equilibrium energy residual')
  return a
def make(V,cap,w,s,t,pi,pv,Hs=0.):
 vg=V-w/1000-s/2160;vv=pv*vg/(RV*(T0+t));ii=pi*vg/(R*(T0+t))
 b=Box(V,cap,w+vv,s,ii,0.,Hs);return replace(b,E=b.phase(t,w)['E'])
def gas(a,b):
 return Gas(b.I,a['v']/MW,a['t']+T0,CV)
def Ug(g):return g.U()-CV*T0*g.inert
def step(boxes,edges,dt):
 if not math.isfinite(dt) or dt<=0 or any(not isinstance(e,PathEdge) or min(e.a,e.b)<0 or max(e.a,e.b)>=len(boxes) for e in edges):raise ValueError('step')
 result=list(boxes);flows=[]
 for e in edges:
  a,b=result[e.a],result[e.b];sa,sb=a.state(),b.state();ga,gb=gas(sa,a),gas(sb,b)
  x,y,r=path.transfer(ga,gb,sa['Vg'],sb['Vg'],e,dt)
  # Q57 energy transfer is absolute inert reference; subtract CV*T0*dI
  # exactly from gas U changes when returning to Q44 common total-energy gauge.
  A=replace(a,W=a.W+(x.vapor-ga.vapor)*MW,I=x.inert,E=a.E+(Ug(x)-Ug(ga)))
  B=replace(b,W=b.W+(y.vapor-gb.vapor)*MW,I=y.inert,E=b.E+(Ug(y)-Ug(gb)))
  A.state();B.state();result[e.a]=A;result[e.b]=B
  flows.append(dict(a=e.a,b=e.b,**r,energy_q44_A_to_B=Ug(y)-Ug(gb)))
 return result,flows
def totals(bs):
 return dict(W=math.fsum(b.W for b in bs),S=math.fsum(b.S for b in bs),I=math.fsum(b.I for b in bs),E=math.fsum(b.E for b in bs))
