"""Finite local gas-path sensitivity, actual escrow, conditional geometry.
No external atmosphere reservoir, no liquid capillary flow or wall frost law.
"""
from pathlib import Path
import sys,importlib.util,math
from dataclasses import dataclass,replace
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent

def load(name,path):
 s=importlib.util.spec_from_file_location(name,D/path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q225=load('q231_q225','Q-225/model.py');q=q225.q;old=q.old
R,RV,CP,CPV,TM,LO,HI,PR=q225.R,q225.RV,q225.CP,q225.CPV,q225.TM,q225.LO,q225.HI,q225.PR
RU=8.31446261815324;MD=RU/R;MW=RU/RV;CS=old.CS

# Laesecke & Muzny (2017), Eq.(4), Table 2, SI Pa s. Pure CO2 zero-density
# proxy ONLY, not measured pseudo-component or mixture viscosity.
def mu_co2(T):
 if not 100<=T<=2000:raise ValueError('CO2 zero-density proxy domain')
 a0,a1,a2,a3,a4,a5,a6=1749.354893188350,-369.069300007128,5423856.34887691,-2.21283852168356,-269503.247933569,73145.021531826,5.34368649509278
 t=T**(1/3)
 return .001*1.0055*math.sqrt(T)/(a0+a1*math.sqrt(t)+a2*math.exp(a3*t)+(a4+a5*t)/math.exp(t)+a6*math.sqrt(T))

def d12(T,P0):return 1.654e-5*(T/273.15)**1.5*101300/P0

@dataclass(frozen=True)
class Bank:
 d:float;w:float;U:float;V:float;C:float

@dataclass(frozen=True)
class Tube:
 r:float;L:float;count:int=1;muScale:float=1.;adv:bool=True;diff:bool=True;wall:str='conditional-open';strictMeasured:bool=False;wideProxy:bool=False
 def __post_init__(self):
  if not all(map(math.isfinite,(self.r,self.L,self.muScale)))or min(self.r,self.L,self.muScale)<=0 or type(self.count)is not int or self.count<0 or self.wall not in ('conditional-open','strict-linear-wall'):raise ValueError('tube geometry')

# Optimize the overwhelmingly cold fixed-volume branch by directly inverting
# the actual Q218 equilibrium point; no change to warm phase EOS or stock.
def phase(b):
 q.check_stock(b.d,b.w,b.V)
 if b.C<0 or not math.isfinite(b.U+b.C):raise ValueError('finite heat/stock')
 def point(t):
  a=q.at(t,b.d,b.w,b.V,0.)
  return a['U']+b.C*t,a
 lo=point(LO)[0];hi=point(TM-.02)[0]
 if lo<=b.U<hi:
  t=brentq(lambda t:point(t)[0]-b.U,LO,TM-.02,xtol=1e-11,rtol=9e-16);_,a=point(t)
  return q225.fixed(t,b.d,a['v'],a['i'],a['l'],b.C,a['P'])
 return q225.rigid(b.d,b.w,b.C,b.V,b.U)

def ng(s):return (s['d']*R+s['v']*RV)/RU

def wall_risk(a,b,tube):
 # Diagnostic only: a pressure-flow P² profile and linearly interpolated
 # wall temperature; advected donor composition, or linear mole fraction
 # interpolation as independent conservative diffusion-path test. No
 # assumed wall nucleation, deposition speed, closure or permeability.
 if not tube.count:return dict(maxAdvRatio=0.,maxDiffRatio=0.,maxRatio=0.,wallIceCapacity=0.)
 x=np.linspace(0,1,65);pp=np.sqrt((1-x)*a['P']**2+x*b['P']**2);tt=(1-x)*a['T']+x*b['T']
 donor=a if a['P']>=b['P'] else b;advx=donor['xv'];diffx=(1-x)*a['xv']+x*b['xv']
 es=np.array([q225.p_eq(float(t),float(p),0. if t<=TM else 1.)for t,p in zip(tt,pp)])
 ar=advx*pp/es;dr=diffx*pp/es;aa=float(max(ar)) if tube.adv else 0.;bb=float(max(dr)) if tube.diff else 0.
 # At endpoints both pure-water saturation curves normalized as above;
 # max ratio >1 inside hypothetical linear wall signals unsupported frost.
 return dict(maxAdvRatio=aa,maxDiffRatio=bb,maxRatio=max(aa,bb),wallIceCapacity=917*tube.count*math.pi*tube.r*tube.r*tube.L)

def coefficients(a,b,tube):
 if tube.count==0:return dict(kn=0.,Re=0.,Mach=0.,ndot=0.,kadv=0.,kdiff=0.,mu=0.,temperature=.5*(a['T']+b['T']),pressure=.5*(a['P']+b['P']),speed=0.,tubeVoid=0.,D=0.,wall=wall_risk(a,b,tube))
 if tube.strictMeasured:raise ValueError('Hudson porous-bead regime (294–5899Pa; 248.4–261.3K) does not identify this free tube')
 Ta,Tb=a['T'],b['T'];Pa,Pb=a['P'],b['P'];T=.5*(Ta+Tb);Pm=.5*(Pa+Pb)
 if min(Ta,Tb)<190 or max(Ta,Tb)>310 or max(Pa,Pb)/min(Pa,Pb)>1.2 or abs(Ta-Tb)>15.:raise ValueError('modest-head near-isothermal tube domain')
 if max(a['xv'],b['xv'])>(.25 if tube.wideProxy else .02):raise ValueError('dilute transport proxy xvap<=.02; EOS itself nondilute')
 if tube.wideProxy and min(Ta,Tb)<238.15:raise ValueError('Q57 wider-composition warm temperature support')
 # Q57 conservative radius Kn convention, dry CO2 order estimate.
 A=tube.count*math.pi*tube.r*tube.r;kn=9e-6*(max(Ta,Tb)/200)*(600/min(Pa,Pb))/tube.r
 if kn>.01:raise ValueError('continuum tube Kn guard')
 if tube.L<20*tube.r:raise ValueError('slender tube guard')
 if A*tube.L>.01*min(a['Vg'],b['Vg']):raise ValueError('neglected tube volume guard')
 mu=mu_co2(T)*tube.muScale;D0=d12(T,Pm)
 ka=A*tube.r*tube.r*(Pa+Pb)/(16*mu*tube.L*RU*T) if tube.adv else 0.;ndot=ka*(Pa-Pb)
 kd=A/tube.L*D0*Pm/(RU*T) if tube.diff else 0.
 speed=abs(ndot)*RU*max(Ta,Tb)/(min(Pa,Pb)*A);src=a if ndot>=0 else b
 gasr=(src['d']*R+src['v']*RV)/(src['d']+src['v']);gascp=(src['d']*CP+src['v']*CPV)/(src['d']+src['v']);gam=gascp/(gascp-gasr)
 rho=max((a['d']+a['v'])/a['Vg'],(b['d']+b['v'])/b['Vg']);re=rho*speed*2*tube.r/mu;ma=speed/math.sqrt(gam*gasr*min(Ta,Tb))
 if re>1000 or .05*re*2*tube.r>tube.L or ma>.1:raise ValueError('low-Mach developed laminar tube guard')
 wr=wall_risk(a,b,tube)
 if tube.wall=='strict-linear-wall' and wr['maxRatio']>1.00001:raise ValueError('wall supersaturation: unknown frost deposition/closure')
 return dict(kn=kn,Re=re,Mach=ma,ndot=ndot,kadv=ka,kdiff=kd,mu=mu,temperature=T,pressure=Pm,speed=speed,tubeVoid=A*tube.L,D=D0,wall=wr)

def exchange(a,b,sa,sb,dd,dw):
 # Positive flow A(pore)->B(receiver), signed component flux. Each species
 # carries its donor gas enthalpy in the rigid-volume first law. No extra
 # latent charge; each finite phase is re-equilibrated at same new U.
 da=sa if dd>=0 else sb;wa=sa if dw>=0 else sb
 if abs(dd)>.05*da['d'] or abs(dw)>.05*max(wa['v'],1e-300):raise ValueError('finite species debit >5%, refine')
 H=dd*CP*da['T']+dw*old.hv(wa['T']);a1=replace(a,d=a.d-dd,w=a.w-dw,U=a.U-H);b1=replace(b,d=b.d+dd,w=b.w+dw,U=b.U+H)
 sa1,sb1=phase(a1),phase(b1);ds=(sa1['S']+sb1['S'])-(sa['S']+sb['S'])
 if ds<-2e-8:raise ValueError('finite transfer entropy decrease, refine')
 return a1,b1,sa1,sb1,H,ds

def tag_step(tag,from_mass,to_mass,dm):
 """Water provenance enclosure; tag is recipient mass interval and
 conditional well-mixed total-water estimate. With unknown vapor/condensate
 partition of tag, these Fréchet bounds preserve all feasible allocations.
 Negative signed dm reverses donor without recreating prior nuclei/water.
 """
 lo,hi,mix,total=tag
 if dm>=0:
  nlo=max(lo,total-from_mass+dm);nhi=min(hi+dm,total);mix2=mix+dm*(total-mix)/from_mass if from_mass else mix
 else:
  nlo=max(0.,lo+dm);nhi=min(hi,to_mass+dm);mix2=mix+dm*mix/to_mass if to_mass else mix
 M=to_mass+dm;eps=1e-12
 if nlo>nhi+eps or mix2<nlo-eps or mix2>nhi+eps or nlo<-eps or nhi>M+eps:raise ArithmeticError('tag enclosure')
 # Only correct subulp bound roundoff, not physically positive trace stocks.
 return [max(0.,nlo),min(M,nhi),mix2,total]

def suggested_dt(a,b,k,maxdt,thermalK):
 h=maxdt
 # Estimated pressure response, no physics cutoff. At exact zero pressure
 # difference no advective donor; root guard still checks every transaction.
 if k['kadv']>0:
  jac=RU*(a['T']/a['Vg']+b['T']/b['Vg']);h=min(h,.18/(k['kadv']*jac))
 if k['kdiff']>0:h=min(h,.18/(k['kdiff']*(1/ng(a)+1/ng(b))))
 if thermalK>0:h=min(h,30.) # finite cold contact, explicit ledger
 return h

def step(a,b,tube,dt,K,tags):
 sa,sb=phase(a),phase(b);init=(sa,sb);k=coefficients(sa,sb,tube);F=[]
 # Advective upstream composition, explicit guarded transaction.
 dn=k['ndot']*dt;src=sa if dn>=0 else sb;di=dn*(1-src['xv'])*MD;dw=dn*src['xv']*MW
 if abs(dn)>.05*ng(src):raise ValueError('molar debit >5%, refine')
 oldtag=tags
 if di or dw:
  tags=(tag_step(tags[0],a.w,b.w,dw),tag_step(tags[1],a.d,b.d,di));av,bv,aa,bb,H,ds=exchange(a,b,sa,sb,di,dw)
  if (sa['P']-sb['P'])*(aa['P']-bb['P'])<0 and abs(aa['P']-bb['P'])>1e-6:raise ValueError('pressure overshoot, refine')
  a,b,sa,sb=av,bv,aa,bb
 else:H=ds=0.
 F.append(dict(kind='adv',dn=dn,dd=di,dw=dw,H=H,dS=ds,afterA=sa,afterB=sb,tags=tags,coeff=k))
 # Diffusion after pressure transfer, same finite molar amount exchanged in
 # opposite species directions. Fick free-gas proxy, not measured porous D.
 kd=coefficients(sa,sb,tube);dn=kd['kdiff']*(sa['xv']-sb['xv'])*dt;di=-dn*MD;dw=dn*MW
 if di or dw:
  tags=(tag_step(tags[0],a.w,b.w,dw),tag_step(tags[1],a.d,b.d,di));av,bv,aa,bb,H,ds=exchange(a,b,sa,sb,di,dw)
  if (sa['xv']-sb['xv'])*(aa['xv']-bb['xv'])<0 and abs(aa['xv']-bb['xv'])>1e-12:raise ValueError('diffusive gradient overshoot, refine')
  a,b,sa,sb=av,bv,aa,bb
 else:H=ds=0.
 F.append(dict(kind='diff',dn=dn,dd=di,dw=dw,H=H,dS=ds,afterA=sa,afterB=sb,tags=tags,coeff=kd))
 # Real inherited Q182 thermal contact coefficient to actual surface C.
 heat=K*dt*(sa['T']-sb['T']);at=replace(a,U=a.U-heat);bt=replace(b,U=b.U+heat);aa,bb=phase(at),phase(bt)
 ds=aa['S']+bb['S']-sa['S']-sb['S']
 if (sa['T']-sb['T'])*(aa['T']-bb['T'])<0 and abs(aa['T']-bb['T'])>1e-8:raise ValueError('thermal overshoot, refine')
 if ds<-2e-8:raise ValueError('thermal entropy decrease, refine')
 return at,bt,tags,dict(heat=heat,heatDS=ds,trans=F,openingA=init[0],openingB=init[1],endingA=aa,endingB=bb)
