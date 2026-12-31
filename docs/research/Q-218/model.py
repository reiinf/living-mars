"""Finite rigid pure-H2O phases + fixed dry pseudo-gas, conditional ideal mixture.

No CO2 dissolution, salinity, curvature, sorption, mechanical failure or flow;
only one closed local pore. New branch uses conditional incompressible condensed
phases and ideal mixing at arbitrary gas mole fraction, not a real-gas fit.
The explicit compatibility branch reproduces Q182's old dilute decoder.
"""
from pathlib import Path
import math,sys,importlib.util
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent; D=P.parent
spec=importlib.util.spec_from_file_location('q218_q182',D/'Q-182/model.py')
old=importlib.util.module_from_spec(spec);sys.modules[spec.name]=old;spec.loader.exec_module(old)
R,RV,RI,RL,PR,TM=old.R,old.RV,old.RI,old.RL,old.PR,old.TM
CV,CVV=old.CV,old.CVV
CP,CPV=old.p.cp,old.p.cpv
LO,HI=old.v.LO,old.v.HI
VI,VL=1/RI,1/RL
MAXP=50000.0
# At HI psat < 6.3 kPa; 6.5 kPa conservative pressure envelope with
# correction exp[(P-PR)*v_c/(Rv*T)] (<1.00076 for T>=155).
SAT_BOUND=6500.0
def check_stock(d,w,V):
 if not all(map(math.isfinite,(d,w,V))) or d<=0 or w<0 or V<=w/RI:raise ValueError('invalid finite rigid stock/void')
 if d*R*HI/(V-w/RI)+SAT_BOUND>MAXP:raise ValueError('outside declared pressure envelope through 310 K')
def log_sat(t,kind):return old.logi(t) if kind=='ice' else old.logl(t)+old.SHIFT
def logs_mix(t,f):return (1-f)*log_sat(t,'ice')+f*log_sat(t,'liquid')
def latent(t,kind):return old.hv(t)-old.hc(t,kind)
def s_v(t,pv):return CPV*math.log(t/TM)-RV*math.log(pv/PR)
def s_d(t,pd):return CP*math.log(t/TM)-R*math.log(pd/PR)
def s_c(t,kind):
 # d g_c^ref / dT = -s_c for g_c^ref = g_v(T,psat).
 return s_v(t,math.exp(log_sat(t,kind)))-latent(t,kind)/t
def phase_delta(t,pressure):
 # g_l(T,P) - g_i(T,P), pressure correction of incompressible phases
 return RV*t*(log_sat(t,'liquid')-log_sat(t,'ice'))+(pressure-PR)*(VL-VI)
def state_fixed(t,d,w,V,v,i,l):
 if t<=0 or v<0 or i<0 or l<0:raise ValueError('invalid partition')
 void=V-i*VI-l*VL
 if not void>0:raise ValueError('no gas void')
 pd=d*R*t/void;pv=v*RV*t/void;press=pd+pv
 u=d*CV*t+v*(old.hv(t)-RV*t)+i*(old.hc(t,'ice')-PR*VI)+l*(old.hc(t,'liquid')-PR*VL)
 s=d*s_d(t,pd)+(v*s_v(t,pv) if v else 0.)+i*s_c(t,'ice')+l*s_c(t,'liquid')
 return dict(T=t,v=v,i=i,l=l,void=void,pd=pd,pv=pv,P=press,U=u,S=s,F=u-t*s,xv=pv/press)
def at(t,d,w,V,f):
 """Constrained f=(liquid condensed mass / total condensate), finite gas."""
 if w==0:return state_fixed(t,d,w,V,0.,0.,0.)
 iv=(1-f)*VI+f*VL;v0=V-w*iv
 ls=logs_mix(t,f)
 def residual(v):
  void=v0+v*iv;pv=v*RV*t/void;pp=(d*R+v*RV)*t/void
  # strictly monotone: derivative proportional to
  # (V0)^2/(v*Vg^2) + d*R/Rv * iv^2/Vg^2, positive.
  return math.log(pv)-ls-(pp-PR)*iv/(RV*t) if v else -math.inf
 if residual(w)<=0:v=w
 else:v=brentq(residual,0.,w,xtol=5e-324,rtol=9e-16,maxiter=180)
 c=w-v
 return state_fixed(t,d,w,V,v,c*(1-f),c*f)
def melt(d,w,V,f):
 # In this bounded P range the mixed equality is within 0.004K of TM
 # for positive condensed stock. Slight extension above TM only to
 # find a formal root when the condensed phases are both absent.
 def fn(t):
  a=at(t,d,w,V,f);return phase_delta(t,a['P'])
 t=brentq(fn,TM-.02,TM+.02,xtol=1e-12,rtol=9e-16)
 a=at(t,d,w,V,f)
 return a
def at_equil(t,d,w,V):
 if not LO<=t<=HI:raise ValueError('outside 155–310 K')
 if t<TM-.02:return at(t,d,w,V,0.)
 if t>TM+.02:return at(t,d,w,V,1.)
 a=at(t,d,w,V,0.);b=at(t,d,w,V,1.)
 if a['v']==b['v']==w:return a
 if phase_delta(t,a['P'])>=0:return a
 if phase_delta(t,b['P'])<=0:return b
 f=brentq(lambda f:phase_delta(t,at(t,d,w,V,f)['P']),0.,1.,xtol=1e-12)
 return at(t,d,w,V,f)
def decode(y,V):
 d,w,E=map(float,y)
 check_stock(d,w,V)
 if not math.isfinite(E):raise ValueError('nonfinite energy')
 a=at_equil(LO,d,w,V);b=at_equil(HI,d,w,V)
 if E<a['U'] or E>b['U']:raise ValueError('energy outside 155–310 K')
 # Solve the coexistence branch by condensed fraction, not by a stiff T
 # root: changing phase fraction modifies gas volume/pressure, hence T.
 lo=melt(d,w,V,0.);hi=melt(d,w,V,1.)
 if lo['U']>hi['U']+1e-8:raise ArithmeticError('unordered melting limits')
 if E==a['U']:s=a
 elif E==b['U']:s=b
 elif hi['U']-lo['U']>1e-9 and lo['U']<=E<=hi['U']:
  f=brentq(lambda f:melt(d,w,V,f)['U']-E,0.,1.,xtol=1e-13)
  s=melt(d,w,V,f)
 elif E<lo['U']:
  t=brentq(lambda t:at(t,d,w,V,0.)['U']-E,LO,lo['T'],xtol=1e-11);s=at(t,d,w,V,0.)
 else:
  t=brentq(lambda t:at(t,d,w,V,1.)['U']-E,hi['T'],HI,xtol=1e-11);s=at(t,d,w,V,1.)
 if s['P']>MAXP or not LO<=s['T']<=HI:raise ValueError('outside accepted domain')
 if abs(s['U']-E)>2e-10*max(1.,abs(E)):raise ArithmeticError('energy closure')
 if s['v']>0:
  for k,key,iv in [('ice','i',VI),('liquid','l',VL)]:
   chem=RV*s['T']*(math.log(s['pv'])-log_sat(s['T'],k))-(s['P']-PR)*iv
   # Only thermodynamically allowed absent/present phases in their
   # supported range; far metastable hypothetical branches not queried.
   if s['T']>TM+.02 and k=='ice' or s['T']<TM-.02 and k=='liquid':continue
   if s[key]>0 and abs(chem)>1e-4 or s[key]==0 and chem>1e-4:
    raise ArithmeticError(('chemical phase',k,chem,s))
 return s
def phase(y,V):
 s=decode(y,V)
 return np.array([s[k] for k in ('T','v','i','l','void','pd','pv')])
def phase_compat(y,V):
 """Explicit archived decoder, exact legacy parity incl its dilute guard.
 Do not auto-select based on composition: that would silently switch EOS."""
 return old.phase(y,V)
