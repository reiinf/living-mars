"""Finite molecular CO2 in actual Q68 warm paths. No carbonate species/pH/Henry extrapolation."""
from pathlib import Path
from dataclasses import dataclass,replace
import sys,importlib.util,math
from scipy.optimize import brentq
P=Path(__file__).resolve().parents[2]
def load(name,rel):
 s=importlib.util.spec_from_file_location(name,P/rel);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q=load('q76_q68','Q-68/warm-coupled/model.py');b=q.b
# actual Q32 Python implementation of Q24 molecular warm Henry fit.
henry=b.old.q42.q34.diss.henry
R=b.R;CV=b.CV
@dataclass(frozen=True)
class Box(b.Box):
 D:float=0.;Hsol:float=-20000.
 def check(self):
  super().check()
  if self.D<0 or not -25000<=self.Hsol<=0:raise ValueError('molecular solution energy')
 def phase(self,t,w):
  a=super().phase(t,w)
  a['E']+=self.D*(CV*t+self.Hsol)
  return a
def make(V,cap,w,s,t,pI,pV,Gfrac,Hsol=-20000.):
 a=b.make(V,cap,w,s,t,pI,pV)
 if not 0<=Gfrac<1:raise ValueError('carrier label')
 return Box(**vars(a),Hsol=Hsol),a.I*Gfrac
def check_label(a,G):
 if not math.isfinite(G) or not 0<=G<=a.I or a.I-G<=0:raise ValueError('finite dry carrier label')
 s=a.state()
 if s['w']<=0:raise ValueError('warm wet only; no drying/ice carbon branch')
 if not 0<=s['m']<=3:raise ValueError('Henry m support')
 if a.D/s['w']>.02:raise ValueError('trace molecular carbon domain')
 return s
def equilibrium(a,G,enable=True):
 s=check_label(a,G)
 if not enable or G+a.D==0:return a,G,dict(dD=0.,residual_mol=None)
 N=G+a.D;inert=a.I-G
 def candidate(D):
  c=replace(a,D=D,I=inert+N-D)
  z=c.state()
  if not z['w']>0 or not 0<=z['m']<=3:raise ValueError('Henry wet/m bracket')
  K=henry(z['t']+b.T0,z['m'])
  p=(N-D)*R*(z['t']+b.T0)/z['Vg']
  return D-K*p*z['w'],c,z,K,p
 upper=min(N,.019*a.W)
 if candidate(upper)[0]<0:raise ValueError('trace equilibrium beyond supported branch')
 root=brentq(lambda D:candidate(D)[0],0.,upper,xtol=1e-16)
 err,c,z,K,p=candidate(root);gg=N-root
 check_label(c,gg)
 if abs(err)>1e-12:raise ValueError('Henry residual')
 return c,gg,dict(dD=root-a.D,residual_mol=err,K=K,pC=p,aq_mol=root,gas_mol=gg,chemical_reference_change_J=a.Hsol*(root-a.D))
def carrier_fraction(G,I):
 if not 0<=G<=I or I<=0:raise ValueError('carrier fraction')
 return G/I
def labeled_gas_pair(a,c,Ga,Gc,e,dt):
 check_label(a,Ga);check_label(c,Gc)
 # Actual Q63 path, with dissolved stock frozen through this operator.
 new,rr=b.step([a,c],[b.replace(e,a=0,b=1)],dt);r=rr[0]
 di=r['adv_i'];cc=di*carrier_fraction(Ga,a.I) if di>=0 else di*carrier_fraction(Gc,c.I)
 Na=a.I-di;Nc=c.I+di;ga=Ga-cc;gc=Gc+cc
 # Q57 equimolar vapour flux has counter-moving carrier flux -diff_v.
 df=-r['diff_v'];cd=df*carrier_fraction(ga,Na) if df>=0 else df*carrier_fraction(gc,Nc)
 ga-=cd;gc+=cd
 if abs(new[0].I-(Na-df))>1e-13 or abs(new[1].I-(Nc+df))>1e-13:raise ValueError('actual gas stock mismatch')
 check_label(new[0],ga);check_label(new[1],gc)
 return new[0],new[1],ga,gc,dict(**r,carbon_adv_mol=cc,carbon_counter_mol=cd)
def labeled_liquid_pair(a,c,Ga,Gc,e,dt):
 sa=check_label(a,Ga);sc=check_label(c,Gc)
 if a.Hsol!=c.Hsol:raise ValueError('shared dissolved reference required')
 # Actual Q68 pair (water, salt, gas work), then add only missing dissolved
 # molecular carbon enthalpy/stock; no repeated mechanical work.
 x,y,r=q.liquid_pair(a,c,e,dt);dw=r['water_kg']
 if dw>=0:
  aq=dw*a.D/sa['w'];H=aq*(CV*sa['t']+a.Hsol)
 else:
  aq=dw*c.D/sc['w'];H=aq*(CV*sc['t']+c.Hsol)
 x=replace(x,D=x.D-aq,E=x.E-H);y=replace(y,D=y.D+aq,E=y.E+H)
 sx=check_label(x,Ga);sy=check_label(y,Gc)
 if dw and dw*(sx['p']-sy['p']) < -abs(dw)*1e-7:raise ValueError('post-carbon liquid head reversal')
 return x,y,dict(**r,aq_C_mol=aq,aq_H_J=H,total_E_A_to_B=r['E_A_to_B']+H)
def step(ns,G,gas,liquid,dt,enable=True):
 if len(ns)!=len(G) or not math.isfinite(dt) or dt<=0 or any(min(e.a,e.b)<0 or max(e.a,e.b)>=len(ns) for e in [*gas,*liquid]):raise ValueError('network')
 ns=list(ns);G=list(G);gs=[];ls=[];eqs=[]
 def settle():
  for i in range(len(ns)):
   ns[i],G[i],r=equilibrium(ns[i],G[i],enable);eqs.append(dict(cell=i,**r))
 for e in gas:
  a,c,ga,gc,r=labeled_gas_pair(ns[e.a],ns[e.b],G[e.a],G[e.b],e,dt)
  ns[e.a]=a;ns[e.b]=c;G[e.a]=ga;G[e.b]=gc;gs.append(dict(**r,original_edge=[e.a,e.b]))
 settle()
 for e in liquid:
  a,c,r=labeled_liquid_pair(ns[e.a],ns[e.b],G[e.a],G[e.b],e,dt);ns[e.a]=a;ns[e.b]=c;ls.append(dict(a=e.a,b=e.b,**r))
 settle()
 return ns,G,dict(gas=gs,liquid=ls,equilibria=eqs)
def totals(ns,G):
 return dict(W=math.fsum(a.W for a in ns),S=math.fsum(a.S for a in ns),C=math.fsum(a.D+g for a,g in zip(ns,G)),I_background=math.fsum(a.I-g for a,g in zip(ns,G)),E=math.fsum(a.E for a in ns))
