"""Conditional ice sleeve, finite gas and enthalpy: no field frost rate.
The cold sleeve is thermally tied to the finite Q231 receiver, not a thermostat.
"""
from pathlib import Path
import sys, importlib.util, math
from dataclasses import dataclass, replace
from scipy.optimize import brentq
P=Path(__file__).resolve().parent; D=P.parent
spec=importlib.util.spec_from_file_location('q237_q231',D/'Q-231/model.py'); m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
q=m.q; old=m.old; R,RV,CP,TM,LO,PR=m.R,m.RV,m.CP,m.TM,m.LO,m.PR; RI=q.old.RI
@dataclass(frozen=True)
class Sleeve:
 tube:m.Tube; fraction:float; trap:float; fast:bool=False
 def __post_init__(self):
  if not (0<self.fraction<=1 and 0<=self.trap<=1):raise ValueError('sleeve bounds')
 @property
 def capacity(self):return RI*self.tube.count*math.pi*self.tube.r**2*self.tube.L*self.fraction
 def geometry(self,frost):
  if not 0<=frost<=self.capacity:raise ValueError('frost volume')
  if self.capacity==0:return 0.,0.,0.,0.
  a=max(0.,1-frost/self.capacity);r=self.tube.r*math.sqrt(a)
  return r,a,0. if a==0 else 1/(1-self.fraction+self.fraction/a**2),0. if a==0 else 1/(1-self.fraction+self.fraction/a)
@dataclass(frozen=True)
class Receiver:
 # V0 includes tube as subvolume of original escrow, not new gas/heat.
 d:float;w:float;U:float;V0:float;C:float;frost:float=0.
 def bank(self):return m.Bank(self.d,self.w,self.U,self.V0-self.frost/RI,self.C)

def ui(T):return old.hc(T,'ice')-PR/RI

def ph(b):
 if b.frost==0:return m.phase(b.bank())
 V=b.V0-b.frost/RI;q.check_stock(b.d,b.w,V)
 def point(T):
  z=q.at(T,b.d,b.w,V,0.);return z['U']+b.C*T+b.frost*ui(T),z
 if not point(LO)[0]<=b.U<=point(TM-.02)[0]:raise ValueError('frost cold-anchor outside pure ice domain')
 T=brentq(lambda T:point(T)[0]-b.U,LO,TM-.02,xtol=1e-11,rtol=9e-16);_,s=point(T)
 s=m.q225.fixed(T,b.d,s['v'],s['i'],s['l'],b.C,s['P']);s['bulkU']=s['U'];s['bulkS']=s['S'];s['U']+=b.frost*ui(T);s['S']+=b.frost*q.s_c(T,'ice');s['frost']=b.frost
 return s

def total(b):return b.w+b.frost

def fast_release(b):
 # Full finite chemical contact with B removes at least the ice which
 # cannot exist in equilibrium. Remaining sleeve mass is a location tag.
 if b.frost==0:return b,0.
 s=m.phase(m.Bank(b.d,total(b),b.U,b.V0,b.C));f=min(b.frost,s['i']);lost=b.frost-f
 out=replace(b,w=total(b)-f,frost=f)
 if abs(ph(out)['T']-s['T'])>1e-8:raise ArithmeticError('equilibrium partition')
 return out,lost

def coeff(sa,sb,e,frost):
 r,area,ka,kd=e.geometry(frost);t=e.tube
 if r==0:return m.coefficients(sa,sb,replace(t,count=0)),[r,area,ka,kd]
 z=m.coefficients(sa,sb,t)
 # Serial hydraulic/diffusive resistances for a coaxial sleeve. Local max
 # speed/Re/Ma and Kn use throat area and radius, not effective radius.
 z=dict(z);z['kadv']*=ka;z['ndot']*=ka;z['kdiff']*=kd;z['kn']*=t.r/r;z['speed']*=ka/area;z['Mach']*=ka/area;z['Re']*=ka/math.sqrt(area)
 if z['kn']>.01 or z['Mach']>.1 or z['Re']>1000 or (frost>0 and .05*z['Re']*2*r>t.L*e.fraction):raise ValueError('constricted sleeve continuum/developed-flow guard')
 return z,[r,area,ka,kd]

def capture_limit(sa,sb,e,kind,dd,dw):
 # A->cold-B only: upper supply bound, not a sticking probability law.
 # B sleeve T is its actual solved finite state, no prescribed cooling.
 if dw<=0 or sb['T']>=TM-.02 or e.capacity==0:return 0.
 eq=m.q225.p_eq(sb['T'],sb['P'],0.)
 if sa['xv']*sb['P']<=eq:return 0.
 if kind=='adv':
  x=eq/sb['P'];return max(0.,min(dw,dw-max(0.,dd)/m.MD*x/(1-x)*m.MW))
 return dw # all positive diffusive crossing; no proven local rate

def transfer(a,b,sa,sb,dd,dw,e,kind):
 da=sa if dd>=0 else sb;wa=sa if dw>=0 else sb
 if abs(dd)>.05*da['d'] or abs(dw)>.05*max(wa['v'],1e-300):raise ValueError('finite debit guard')
 cap=capture_limit(sa,sb,e,kind,dd,dw);f=min(max(0.,e.capacity-b.frost),e.trap*cap)
 H=dd*CP*da['T']+dw*old.hv(wa['T']);a1=replace(a,d=a.d-dd,w=a.w-dw,U=a.U-H);b1=replace(b,d=b.d+dd,w=b.w+dw-f,U=b.U+H,frost=b.frost+f)
 lost=0.
 if e.fast:b1,lost=fast_release(b1)
 aa,bb=m.phase(a1),ph(b1);ds=aa['S']+bb['S']-sa['S']-sb['S']
 if ds<-2e-8:raise ValueError('combined entropy guard')
 return a1,b1,aa,bb,dict(dd=dd,dw=dw,H=H,cap=cap,captured=f,released=lost,dS=ds)

def step(a,b,e,dt,K):
 sa,sb=m.phase(a),ph(b);out=[]
 for kind in ('adv','diff'):
  z,g=coeff(sa,sb,e,b.frost)
  if kind=='adv':
   dn=z['ndot']*dt;src=sa if dn>=0 else sb;dd=dn*(1-src['xv'])*m.MD;dw=dn*src['xv']*m.MW;grad=sa['P']-sb['P'];key='P';tol=1e-6
  else:
   dn=z['kdiff']*(sa['xv']-sb['xv'])*dt;dd=-dn*m.MD;dw=dn*m.MW;grad=sa['xv']-sb['xv'];key='xv';tol=1e-12
  a,b,aa,bb,rec=transfer(a,b,sa,sb,dd,dw,e,kind)
  if grad*(aa[key]-bb[key])<0 and abs(aa[key]-bb[key])>tol:raise ValueError('gradient overshoot')
  sa,sb=aa,bb;rec.update(kind=kind,dt=dt,dn=dn,geom=g,kn=z['kn'],A=sa,B=sb,frost=b.frost);out.append(rec)
 H=K*dt*(sa['T']-sb['T']);a1=replace(a,U=a.U-H);b1=replace(b,U=b.U+H);lost=0.
 if e.fast:b1,lost=fast_release(b1)
 aa,bb=m.phase(a1),ph(b1);ds=aa['S']+bb['S']-sa['S']-sb['S']
 if ds<-2e-8 or (sa['T']-sb['T'])*(aa['T']-bb['T'])<-1e-8:raise ValueError('thermal guard')
 return a1,b1,out+[dict(kind='heat',H=H,dS=ds,released=lost,captured=0.,cap=0.,dd=0.,dw=0.,A=aa,B=bb,frost=b1.frost,dt=dt)]
