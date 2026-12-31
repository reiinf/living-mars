"""Continuous terminal affinity capture and finite wall-to-bulk release.
Conditional contact geometry, no lab rate transfer to Martian crack.
"""
from pathlib import Path
import sys,importlib.util,math
from dataclasses import dataclass,replace
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
spec=importlib.util.spec_from_file_location('q249_q243',D/'Q-243/model.py');h=importlib.util.module_from_spec(spec);sys.modules[spec.name]=h;spec.loader.exec_module(h)
f=h.f;m=h.m;q=h.q;old=h.old;RI=h.RI;TM=h.TM;CP=h.CP;RV=m.RV
# Numerical affinity deadband only: prior independent Q243 EOS residual
# in log(psat) <1.4e-14, pressure residual <1e-11 Pa. Continuous positive
# part with relative 2e-13 allowance, not a physical nucleation threshold.
EPS=2e-13
# Joint numerical equilibrium identity, below Q243 resolved gradients.
PEQ_TOL=5e-10;TEQ_TOL=1e-10;XEQ_TOL=2e-14
def roundoff_equilibrium(a,b):
 return abs(a['P']-b['P'])<=PEQ_TOL and abs(a['T']-b['T'])<=TEQ_TOL and abs(a['xv']-b['xv'])<=XEQ_TOL
@dataclass(frozen=True)
class Policy:
 sleeve:f.Sleeve
 alpha:float=0.
 fast:bool=False
 def __post_init__(self):
  if not 0<=self.alpha<=1 or self.fast and self.alpha!=0:raise ValueError('release model choice')
 @property
 def capacity(self):return self.sleeve.capacity

def xe(sb):return m.q225.p_eq(sb['T'],sb['P'],0.)/sb['P']
def excess(x,eq):return max(0.,x-eq-EPS*max(x,eq))

def capture_limit(sa,sb,e,kind,dd,dw):
 if dw<=0 or sb['T']>=TM-.02 or e.capacity==0:return 0.
 eq=xe(sb);gap=excess(sa['xv'],eq)
 if gap==0:return 0.
 if kind=='adv':
  # Same transported dry carrier amount; terminal pure-water equilibrium
  # excess is continuous in upstream chemical affinity.
  xeq=eq+EPS*max(sa['xv'],eq);return max(0.,min(dw,dw-max(0.,dd)/m.MD*xeq/(1-xeq)*m.MW))
 dx=sa['xv']-sb['xv']
 if dx<=0:return 0.
 # Same hypothetical terminal Fick conductance to the wall at x_eq;
 # cap by actual positive vapor crossing, not all vapor for arbitrarily
 # small supersaturation. This is a geometric sensitivity, not a universal
 # microphysical sink bound for an unresolved side wall or upstream frost.
 return min(dw,dw*gap/dx)

def raw(a,b,sa,sb,dd,dw,e,kind):
 da=sa if dd>=0 else sb;wa=sa if dw>=0 else sb
 if abs(dd)>.05*da['d']+1e-20 or abs(dw)>.05*max(wa['v'],1e-300)+1e-20:raise ValueError('finite debit guard')
 lim=capture_limit(sa,sb,e,kind,dd,dw);caught=min(max(0.,e.capacity-b.frost),e.sleeve.trap*lim)
 H=dd*CP*da['T']+dw*old.hv(wa['T']);a1=replace(a,d=a.d-dd,w=a.w-dw,U=a.U-H);b1=replace(b,d=b.d+dd,w=b.w+dw-caught,U=b.U+H,frost=b.frost+caught)
 aa,bb=m.phase(a1),f.ph(b1);ds=aa['S']+bb['S']-sa['S']-sb['S']
 return a1,b1,aa,bb,dict(dd=dd,dw=dw,H=float(H),cap=lim,captured=caught,released=0.,dS=float(ds))

def pressure(a,b,sa,sb,e,dt,z):
 grad=sa['P']-sb['P'];k=z['kadv'];src=sa if grad>=0 else sb;sign=1 if grad>=0 else -1
 def trial(n):
  dn=sign*n;return raw(a,b,sa,sb,dn*(1-src['xv'])*m.MD,dn*src['xv']*m.MW,e,'adv')
 if k==0 or grad==0:return (*trial(0.),0.,0.)
 if roundoff_equilibrium(sa,sb):return (*trial(0.),0.,-dt*k*grad)
 def fun(n):
  x=trial(n);return n-dt*k*sign*(x[2]['P']-x[3]['P'])
 hi=min(dt*k*abs(grad),.049*m.ng(src))
 if hi<=1e-22:return (*trial(0.),0.,-dt*k*grad)
 if fun(hi)<0:raise ValueError('implicit pressure finite debit; refine')
 n=brentq(fun,0.,hi,xtol=1e-20,rtol=9e-16,maxiter=70);out=trial(n);err=sign*fun(n)
 if abs(err)>max(1e-17,2e-8*abs(n)):raise ValueError('implicit pressure residual')
 if grad*(out[2]['P']-out[3]['P'])<0 and abs(out[2]['P']-out[3]['P'])>1e-6:raise ValueError('pressure overshoot')
 return (*out,sign*n,err)

def area(e,ice):
 # Ideal compact sleeve exposed lateral inner surface + one B-facing
 # annular end face. At full fill the exposed face remains accessible.
 # No claim of actual surface roughness, film access or accommodation.
 if ice<=0:return 0.
 t=e.sleeve.tube;r,af,_,_=e.sleeve.geometry(ice)
 return t.count*(2*math.pi*r*t.L*e.sleeve.fraction+math.pi*t.r*t.r*(1-af))

def deficit(sb):
 if sb['T']>=TM-.02:raise ValueError('wall pure ice temperature domain')
 peq=m.q225.p_eq(sb['T'],sb['P'],0.);pv=sb['pv']
 return max(0.,peq-pv-EPS*max(peq,pv))

def release(b,e,dt):
 s=f.ph(b);ice=b.frost;A=area(e,ice);df0=deficit(s)if ice else 0.
 # Reservoirs are closed. Only wall label relocates to bulk water; volume
 # exclusion removed and sublimation U/latent heat changes B's solved T.
 if ice==0 or df0==0 or (e.alpha==0 and not e.fast):return b,dict(released=0.,area=A,deficit0=df0,deficit1=df0,rate=0.,rootResidual=0.,dS=0.)
 if e.fast:
  b1,z=f.fast_release(b);s1=f.ph(b1);res=0.;rr=0.
 else:
  def trial(z):
   x=replace(b,w=b.w+z,frost=ice-z);sx=f.ph(x);return x,sx
  def rate(sx):return e.alpha*A*deficit(sx)/math.sqrt(2*math.pi*RV*sx['T'])
  def fun(z):return z-dt*rate(trial(z)[1])
  # Implicit kinetic no-diffusion-film upper collision sensitivity. If
  # complete sublimation still undersaturated, inventory cap is active.
  if fun(ice)<=0:z=ice
  else:z=brentq(fun,0.,ice,xtol=1e-20,rtol=9e-16,maxiter=80)
  b1,s1=trial(z);rr=rate(s1);res=z-min(ice,dt*rr)
  if abs(res)>max(1e-17,2e-8*z):raise ValueError('wall affinity root residual')
 ds=s1['S']-s['S'];df1=deficit(s1)
 if ds<-2e-8 or df1>df0+2e-8:raise ValueError('wall sublimation entropy/affinity guard')
 return b1,dict(released=z,area=A,deficit0=df0,deficit1=df1,rate=rr,rootResidual=res,dS=float(ds))

def step(a,b,e,dt,K):
 sa,sb=m.phase(a),f.ph(b);rec=[]
 z,g=f.coeff(sa,sb,e.sleeve,b.frost);a,b,aa,bb,r,dn,res=pressure(a,b,sa,sb,e,dt,z)
 if r['dS']<-2e-8:raise ValueError('implicit entropy guard')
 r.update(kind='adv',dt=dt,dn=dn,k=z['kadv'],rootResidual=res,A=aa,B=bb,frost=b.frost,geom=g,kn=z['kn']);rec.append(r);sa,sb=aa,bb
 z,g=f.coeff(sa,sb,e.sleeve,b.frost);dn=z['kdiff']*(sa['xv']-sb['xv'])*dt;a,b,aa,bb,r=raw(a,b,sa,sb,-dn*m.MD,dn*m.MW,e,'diff')
 if r['dS']<-2e-8 or (sa['xv']-sb['xv'])*(aa['xv']-bb['xv'])<0 and abs(aa['xv']-bb['xv'])>1e-12:raise ValueError('diffusion guard')
 r.update(kind='diff',dt=dt,dn=dn,k=z['kdiff'],rootResidual=0.,A=aa,B=bb,frost=b.frost,geom=g,kn=z['kn']);rec.append(r);sa,sb=aa,bb
 H=K*dt*(sa['T']-sb['T']);a1=replace(a,U=a.U-H);b1=replace(b,U=b.U+H);aa,bb=m.phase(a1),f.ph(b1);ds=aa['S']+bb['S']-sa['S']-sb['S']
 if ds<-2e-8 or (sa['T']-sb['T'])*(aa['T']-bb['T'])<-1e-8:raise ValueError('thermal guard')
 rec.append(dict(kind='heat',dt=dt,dd=0.,dw=0.,H=float(H),cap=0.,captured=0.,released=0.,dS=float(ds),dn=0.,k=0.,rootResidual=0.,A=aa,B=bb,frost=b1.frost,geom=[0.]*4,kn=0.))
 b2,r=release(b1,e,dt);bb2=f.ph(b2);r.update(kind='wall',dt=dt,dd=0.,dw=0.,H=0.,cap=0.,captured=0.,dn=0.,k=0.,A=aa,B=bb2,frost=b2.frost,geom=[0.]*4,kn=0.);rec.append(r)
 return a1,b2,rec
