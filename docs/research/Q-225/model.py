"""Finite pure-water phase closure under pressure or volume mechanical control.
Pressure is total pressure, p_v is physically separate. No transient boiling
kinetics, vent, geographic atmosphere, or CO2 dissolution. Q218 gauge.
"""
from pathlib import Path
import math,sys,importlib.util
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent

def load(name,path):
 s=importlib.util.spec_from_file_location(name,D/path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q=load('q225_q218','Q-218/model.py');old=q.old
R,RV,CP,CPV,VI,VL,PR,TM,LO,HI=q.R,q.RV,q.CP,q.CPV,q.VI,q.VL,q.PR,q.TM,q.LO,q.HI
PMIN,PMAX=50.,50000.

def valid(d,w,C,P0):
 if not all(map(math.isfinite,(d,w,C,P0))) or d<=0 or w<0 or C<0 or not PMIN<=P0<=PMAX:raise ValueError('finite dry/water/C and pressure 50–50000 Pa required')

def meltT(P0):
 if not PMIN<=P0<=PMAX:raise ValueError('pressure boundary')
 # The continuation above the pure-water triple point is only a formal
 # ice/liquid equality; it cannot create a stable condensate below triple.
 return brentq(lambda t:q.phase_delta(t,P0),TM-.02,TM+.02,xtol=1e-12,rtol=9e-16)

def p_eq(T,P0,f):
 iv=(1-f)*VI+f*VL
 return math.exp(q.logs_mix(T,f)+(P0-PR)*iv/(RV*T))

def min_vapour(T,P0,f,d):
 es=p_eq(T,P0,f)
 if es>=P0:return math.inf
 return d*(R/RV)*es/(P0-es)

def fixed(T,d,v,i,l,C,P0):
 """Thermodynamic totals for an explicitly partitioned finite isobaric state.
 May represent an initial constrained (nonequilibrium) partition. No
 pressure correction to specific entropy when condensed volume constant.
 """
 valid(d,v+i+l,C,P0)
 if not all(map(math.isfinite,(T,v,i,l))) or not LO<=T<=HI or min(v,i,l)<0:raise ValueError('bounded positive phase partition')
 Vg=(d*R+v*RV)*T/P0;V=Vg+i*VI+l*VL;pv=P0*v*RV/(d*R+v*RV);pd=P0-pv
 Egas=d*(CP-R)*T+v*(old.hv(T)-RV*T)
 U=C*T+Egas+i*(old.hc(T,'ice')-PR*VI)+l*(old.hc(T,'liquid')-PR*VL)
 H=U+P0*V
 S=C*math.log(T/TM)+d*q.s_d(T,pd)+(v*q.s_v(T,pv) if v else 0.)+(i*q.s_c(T,'ice')if i else 0.)+(l*q.s_c(T,'liquid')if l else 0.)
 return dict(T=T,d=d,w=v+i+l,C=C,V=V,Vg=Vg,pd=pd,pv=pv,P=P0,v=v,i=i,l=l,U=U,H=H,S=S,xv=pv/P0)

def pt(T,d,w,C,P0,f):
 valid(d,w,C,P0)
 if not LO<=T<=HI or not 0<=f<=1:raise ValueError('phase point domain')
 v=min(w,min_vapour(T,P0,f,d));m=w-v
 return fixed(T,d,v,m*(1-f),m*f,C,P0)

def state_pt(T,d,w,C,P0):
 Tm=meltT(P0);return pt(T,d,w,C,P0,0. if T<=Tm else 1.)

def _bracket_eq(low,hi,x,point,quantity):
 a,b=point(low),point(hi)
 if x<a[quantity] or x>b[quantity]:raise ValueError('equilibrium outside supported thermal range')
 if x==a[quantity]:return a
 if x==b[quantity]:return b
 t=brentq(lambda t:point(t)[quantity]-x,low,hi,xtol=1e-11,rtol=9e-16)
 return point(t)

def isobaric(d,w,C,P0,x,quantity='H'):
 """Stable equilibrium at fixed total P; conserve H or S exactly. Isothermal
 point construction only for a separately declared control. No all-liquid
 extrapolation when p_eq>=P or finite water cannot saturate.
 """
 valid(d,w,C,P0)
 if quantity not in ('H','S') or not math.isfinite(x):raise ValueError('finite fixed H or S')
 Tm=meltT(P0);lo=pt(Tm,d,w,C,P0,0.);hi=pt(Tm,d,w,C,P0,1.);a,b=lo[quantity],hi[quantity]
 # Vapor masses at the formal equality can differ by roundoff only.
 if abs(lo['v']-hi['v'])>1e-8*max(1.,w):raise ArithmeticError('melt saturation inconsistency')
 def branch(tlo,thi,f):
  out=_bracket_eq(tlo,thi,x,lambda t:pt(t,d,w,C,P0,f),quantity)
  # Close to total-pressure saturation, T->v becomes extremely steep.
  # Use vapor mass as the second independent coordinate: this avoids
  # magnifying a last-bit T root by division by (P-p_sat). Root of the
  # log-pressure equation at each candidate exact vapor mass; no clip.
  if out['xv']>.95 and out['i']+out['l']>0:
   v0=pt(tlo,d,w,C,P0,f)['v'];v1=pt(thi,d,w,C,P0,f)['v']
   def point_v(v):
    lp=math.log(P0)+math.log(RV*v)-math.log(d*R+RV*v)
    iv=(1-f)*VI+f*VL
    def fn(T):return q.logs_mix(T,f)+(P0-PR)*iv/(RV*T)-lp
    # Opening endpoints can differ by one ulp in inverse coordinates.
    e0,e1=fn(tlo),fn(thi)
    if e0>=0 and e0<1e-12:T=tlo
    elif e1<=0 and e1>-1e-12:T=thi
    else:T=brentq(fn,tlo,thi,xtol=5e-14,rtol=9e-16)
    c=w-v;return fixed(T,d,v,c*(1-f),c*f,C,P0)
   ca,cb=point_v(v0),point_v(v1)
   if ca[quantity]<=x<=cb[quantity]:
    v=brentq(lambda v:point_v(v)[quantity]-x,v0,v1,xtol=1e-14,rtol=9e-16)
    out=point_v(v)
  return out
 if x<a:return branch(LO,Tm,0.)
 if x>b:return branch(Tm,HI,1.)
 if b==a:return lo
 if b<a:raise ArithmeticError('unordered plateau')
 f=brentq(lambda f:pt(Tm,d,w,C,P0,f)[quantity]-x,0.,1.,xtol=1e-12)
 return pt(Tm,d,w,C,P0,f)

def rigid_pt(T,d,w,C,V):
 q.check_stock(d,w,V)
 if C<0 or not math.isfinite(C):raise ValueError('finite substrate capacity')
 a=q.at_equil(T,d,w,V);out=fixed(T,d,a['v'],a['i'],a['l'],C,a['P'])
 if abs(out['V']-V)>2e-13*max(1.,V):raise ArithmeticError('rigid projection volume')
 return out

def rigid(d,w,C,V,U):
 """Fixed volume with finite sensible solid/source capacity. Q218 pressure-
 corrected coexistence; no addition of energy or mass.
 """
 q.check_stock(d,w,V)
 if C<0 or not all(map(math.isfinite,(C,U))):raise ValueError('finite substrate energy')
 def pt(T,f):
  a=q.at(T,d,w,V,f);return fixed(T,d,a['v'],a['i'],a['l'],C,a['P'])
 def mix(f):
  a=q.melt(d,w,V,f);return fixed(a['T'],d,a['v'],a['i'],a['l'],C,a['P'])
 a,b=mix(0.),mix(1.)
 if U<a['U']:out=_bracket_eq(LO,a['T'],U,lambda t:pt(t,0.),'U')
 elif U>b['U']:out=_bracket_eq(b['T'],HI,U,lambda t:pt(t,1.),'U')
 elif a['U']==b['U']:out=a
 else:out=mix(brentq(lambda f:mix(f)['U']-U,0.,1.,xtol=1e-12))
 if abs(out['V']-V)>2e-13*max(1.,V):raise ArithmeticError('fixed volume ledger')
 return out

def pressure_release(s,P1,mode):
 """Adiabatic boundary change: reversible isentropic or one irreversible
 constant external-pressure piston load. Output mechanical work explicitly.
 A different P is never a relabeling of a fixed state; no hidden heat.
 """
 if mode not in ('reversible','load') or not PMIN<=P1<=s['P']:raise ValueError('unsupported pressure expansion/load')
 d,w,C=s['d'],s['w'],s['C'];k='S' if mode=='reversible' else 'H';target=s['S'] if mode=='reversible' else s['U']+P1*s['V']
 z=isobaric(d,w,C,P1,target,k);work=s['U']-z['U'];ds=z['S']-s['S'];dv=z['V']-s['V']
 if dv<-1e-8 or work< -1e-6 or ds< -1e-7:raise ArithmeticError('nonphysical expansion ledger')
 if mode=='load' and abs(work-P1*dv)>1e-5:raise ArithmeticError('constant-load work')
 if mode=='reversible' and abs(ds)>1e-7:raise ArithmeticError('isentropic projection')
 return z,dict(mode=mode,P1=P1,workOut=work,entropyGain=ds,volumeGain=dv,heatIn=0.)

# Primary reference correlations, used solely for held-out validation.
def iapws_ice(T):
 if not 50<=T<=TM:raise ValueError('IAPWS ice saturation domain')
 th=T/TM;return PR*math.exp(sum(a*th**b for a,b in [(-21.2144006,.00333333333),(27.3203819,1.20666667),(-6.10598130,1.70333333)])/th)
def iapws_liquid(T):
 if not TM<=T<=647.096:raise ValueError('IAPWS liquid saturation domain')
 Tc=647.096;ta=1-T/Tc
 return 22064000.*math.exp(Tc/T*sum(a*ta**b for a,b in [(-7.85951783,1.),(1.84408259,1.5),(-11.7866497,3.),(22.6807411,3.5),(-15.9618719,4.),(1.80122502,7.5)]))
