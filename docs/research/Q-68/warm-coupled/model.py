"""Finite warm Q63 gas/liquid coupling. Horizontal positive pressure branch only."""
from pathlib import Path
import math,sys,importlib.util
from dataclasses import dataclass,replace
P=Path(__file__).resolve().parents[2]
def load(name,rel):
 s=importlib.util.spec_from_file_location(name,P/rel);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
b=load('q68_q63','Q-63/warm-residue-path/model.py')
h=b.old.q42.hyd
# Q46's archived runner imports its Q42 model under generic module name.
# Isolated binding only during import, then restore this module.
prior=sys.modules.get('model')
try:
 sys.modules['model']=h
 prop=load('q68_q46','Q-46/warm-brine/run.py')
finally:
 if prior is None:sys.modules.pop('model',None)
 else:sys.modules['model']=prior
R,MW,MS=b.R,b.MW,b.MS
RW,RI,RS,CW,CS=h.RW,h.RI,h.RS,h.CW,h.CS
@dataclass(frozen=True)
class Liquid:
 a:int;b:int;r:float=.00016;L:float=.1;count:int=1;wet_min:float=1e-7;vulnerable:float=.1;factor:float=1.
 def __post_init__(self):
  if type(self.a)!=int or type(self.b)!=int or self.a==self.b or min(self.a,self.b)<0 or type(self.count)!=int or self.count<0 or not all(math.isfinite(x) for x in (self.r,self.L,self.wet_min,self.vulnerable,self.factor)) or min(self.r,self.L,self.vulnerable,self.factor)<=0 or not 0<=self.wet_min or self.vulnerable>1:raise ValueError('liquid edge')
def liquid_pair(a,c,e,dt):
 if not math.isfinite(dt) or dt<=0:raise ValueError('liquid timestep')
 x,y=a.state(),c.state()
 def zero(status):return a,c,dict(status=status,water_kg=0.,salt_kg=0.,volume_m3=0.,E_A_to_B=0.,dissipation_J=0.,G=0.)
 if not e.count:return zero('cut')
 if min(x['w'],y['w'])<=e.wet_min:return zero('conditional unprimed liquid path')
 if x['p']==y['p']:return zero('equal head')
 forward=x['p']>y['p'];src,dst,ss,ds=(a,c,x,y) if forward else (c,a,y,x)
 sign=1. if forward else -1.
 # Only measured liquid-property bracket, no concentrated donor extrapolation.
 if not 10<=ss['t']<=30 or not .05<=ss['m']<=.30:raise ValueError('unsupported donor viscosity; no transfer prediction')
 # Actual Q46 laboratory viscosity, conditional no pressure correction.
 mu=prop.estimate(ss['t']+b.T0,ss['m'])*1e-3*e.factor
 tube=h.Tube(0,1,e.r,e.L,mu,vulnerable=e.vulnerable,count=e.count)
 # Actual Q42 aperture law, Q48 selected-volume proxy: solid salt in hypothetical vulnerable volume, not real geometry.
 G=h.conductance(tube,[src,dst],[{'ice':ss['ss']/RS*RI},{'ice':ds['ss']/RS*RI}])
 if G<=0:return zero('conditional solid blockage')
 dp=ss['p']-ds['p'];ratio=ss['sd']/ss['w'];vkg=1/RW+ratio/RS;rho=(1+ratio)/vkg
 openarea=min(max(0.,1-f['ss']/RS/(n.V*e.vulnerable)) for n,f in ((src,ss),(dst,ds)))
 rr=e.r*math.sqrt(openarea);speed=G*dp/(e.count*math.pi*rr*rr);Re=2*rr*rho*speed/mu;entry=.05*Re*2*rr/e.L
 if Re>2000 or entry>1:raise ValueError('liquid laminar/entrance restriction')
 gs,gd=b.gas(ss,src),b.gas(ds,dst)
 # Q42 conservative receiver cap and frozen gas stiffness guard. Total W
 # retained includes vapor, so reserve for potential condensation.
 reservekg=1/RI+ratio/RS;capacity=max(0.,min(.98*dst.V-dst.W/RI-dst.S/RS,.05*ds['Vg']))/reservekg
 for g,st in ((gs,ss),(gd,ds)):
  gamma=1+R/g.Cv
  if dt*G*gamma*st['p']/st['Vg']/(.95**(gamma+1))>.5:raise ValueError('liquid pressure timestep')
 dw=min(dt*G*dp/vkg,ss['w'],capacity);salt=dw*ratio;vol=dw*vkg
 if dw<=0:return zero('finite receiver capacity')
 # Q42 mechanical ledger on actual Q63 fixed-composition gas packet at new
 # frozen phase void. Half of dissipated work each; use net paired energy
 # transfer ONCE in total E, no extra work at actual local phase equilibrium.
 dUs=b.Ug(gs.update(ss['Vg'],ss['Vg']+vol))-b.Ug(gs)
 dUd=b.Ug(gd.update(ds['Vg'],ds['Vg']-vol))-b.Ug(gd)
 diss=-(dUs+dUd)
 if diss < -1e-10:raise ValueError('negative mechanical work; refine')
 if diss<0:diss=0.
 heat=diss*.5
 adv=(CW*dw+CS*salt)*ss['t']
 Etransfer=adv-dUs-heat
 # Equivalent adv + dUd + heat. Rounding energy conservation checked.
 if abs(Etransfer-(adv+dUd+heat))>1e-9:raise ValueError('liquid paired work')
 A=replace(src,W=src.W-dw,S=src.S-salt,E=src.E-Etransfer)
 B=replace(dst,W=dst.W+dw,S=dst.S+salt,E=dst.E+Etransfer)
 z1,z2=A.state(),B.state()
 if z1['p']<z2['p']-1e-7:raise ValueError('liquid head reversal; refine')
 return (*((A,B) if forward else (B,A)),dict(status='flow',water_kg=sign*dw,salt_kg=sign*salt,volume_m3=sign*vol,E_A_to_B=sign*Etransfer,dissipation_J=diss,G=G,mu=mu,Re=Re,entry=entry,dp=sign*dp,advective_energy_J=sign*adv,source_gas_work_J=dUs,receiver_gas_work_J=dUd,pressure_before=[x['p'],y['p']],pressure_after=[z1['p'],z2['p']] if forward else [z2['p'],z1['p']]))
def step(boxes,gas_edges,liquid_edges,dt):
 if not math.isfinite(dt) or dt<=0 or any(not isinstance(e,Liquid) or min(e.a,e.b)<0 or max(e.a,e.b)>=len(boxes) for e in liquid_edges):raise ValueError('coupled step')
 # Actual Q63 gas transfer + local equilibrium. Then liquid paired flow and
 # actual Q63 equilibrium on finite remaining material; no shared throat.
 ns,gas=b.step(boxes,gas_edges,dt);ls=[]
 for e in liquid_edges:
  a,c,r=liquid_pair(ns[e.a],ns[e.b],e,dt);ns[e.a],ns[e.b]=a,c;ls.append(dict(a=e.a,b=e.b,**r))
 return ns,dict(gas=gas,liquid=ls)
