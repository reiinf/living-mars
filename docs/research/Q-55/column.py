"""Finite two-box hydrostatic-weight/enthalpy research column, not vertical PDE."""
from pathlib import Path
from dataclasses import replace
from types import SimpleNamespace
import importlib.util,sys,numpy as np
ROOT=Path(__file__).resolve().parents[1]
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
th=load('q55_q49thermo',ROOT/'Q-49/sphere/thermo.py')
ground=load('q55_q45surface',ROOT/'Q-45/warm-column/model.py')
P=th.Parameters(Tmin=155,Tmax=310)
M=SimpleNamespace(n=1,xyz=np.array([[1.,0.,0.]]),area=np.array([1.]),radius=3389500.)
CS=4e4;CD=2e5

def layer_params(q,p):
 """Representative layer base pressure = actual overlying column weight.
 Use effective-g solely as adapter to earlier saturation EOS p_rep=g_eff*s.
 Physical g always p.g, not g_eff, in hypsometric/energy calculation.
 """
 s=q[:,0];base=p.g*np.cumsum(s[::-1])[::-1]
 return [replace(p,g=float(pb/si)) for pb,si in zip(base,s)]
def project(q,p):
 out=q.copy();T=[]
 for j,pp in enumerate(layer_params(q,p)):
  out[j:j+1],t=th.equilibrium(q[j:j+1],pp);T.append(float(t[0]))
 return out,np.array(T)
def init(p=P,dry=False):
 # 60/40 dry-weight split, a prescribed stable thermal gradient.
 D=np.array([.6,.4])*16000/p.g;T=np.array([285.,245.])
 W=np.array([25.,5.]) if not dry else np.zeros(2)
 q=np.column_stack([D+W,np.zeros((2,3)),p.cp*D*T+W*th.phase_enthalpy(T,'vapour',p),W,W,np.zeros(2)])
 # Upper water intentionally unsaturated at opening under q49 projection.
 q,T=project(q,p)
 b=p.g*np.sum(q[:,0]);u=p.g*q[1,0]
 # One fixed representative height: dry hydrostatic hypsometric estimate
 # between representative bases using initial lower T. Not actual cloud height.
 z=np.array([0.,p.R*T[0]/p.g*np.log(b/u)])
 surf=ground.surface_state(2. if not dry else 0.,285.,280.,M,p,CS,CD)
 return q,surf,z
def inventory(q,s,z,p):
 return np.array([sum(q[:,0]-q[:,5]),sum(q[:,5])+s[0,0],sum(q[:,4]+q[:,0]*p.g*z)+s[0,1]+s[0,2]])
def metrics(q,s,z,p):
 q,T=project(q,p);Ts,Td,L=ground.surface_decode(s,p,CS,CD)
 return dict(T=T.tolist(),z=z.tolist(),Pbase=(p.g*np.cumsum(q[:,0][::-1])[::-1]).tolist(),
  dry=(q[:,0]-q[:,5]).tolist(),W=q[:,5].tolist(),V=q[:,6].tolist(),L=q[:,7].tolist(),
  I=((q[:,5]-q[:,6])-q[:,7]).tolist(),surfaceW=float(s[0,0]),surfaceT=float(Ts[0]),surfaceL=float(L[0]),deepT=float(Td[0]))
def collapse(q,z,p):
 # Same aggregate total mass, water and H+gz, compressed to z=0:
 # stored potential becomes enthalpy. No unsupported t averaging.
 a=q.sum(axis=0,keepdims=True);a[0,4]+=sum(q[:,0]*p.g*z);return project(a,p)[0],np.zeros(1)
def vertical(q,z,p,dt,mix,fall):
 q,T=project(q,p);out=q.copy();m=np.zeros(2);heat=np.zeros(2)
 if len(q)==1:return q,dict(swap=0.,vapour_up=0.,ice_fall=0.,liquid_fall=0.,fall_gpe=0.,phase_delta=np.zeros((1,2)))
 # Equal mass counter-exchange by sampled extensive parcel fractions.
 f=min(q[:,0])*(-np.expm1(-mix*dt));a=q[0]*f/q[0,0];b=q[1]*f/q[1,0]
 # Both packets move in opposite directions, equal mass: net GPE transport
 # is explicit and cancels in global ledger. Transfer enthalpy, species, no
 # modeled vertical KE or buoyancy work. Receiver fixed altitude book.
 e=a-b;e[0]=0.;out[0]-=e;out[1]+=e
 # For one upward and one equal downward packet gravitational energy
 # transfer cancels locally (equal mass), not a new heat source.
 r,T=project(out,p)
 # Settling path from upper representative box to lower, finite donor.
 W,V,L=r[1,5:8];I=max(0.,W-V-L);frac=-np.expm1(-fall*dt);fi=I*frac;fl=L*frac;mass=fi+fl
 h=(fi*th.phase_enthalpy(T[1],'ice',p) if fi else 0.)+(fl*th.phase_enthalpy(T[1],'liquid',p) if fl else 0.)
 packet=np.array([mass,0,0,0,h,mass,0,fl]);r[1]-=packet;r[0]+=packet;r[0,4]+=mass*p.g*(z[1]-z[0])
 final,_=project(r,p)
 return final,dict(swap=float(f),vapour_up=float(e[6]),ice_fall=float(fi),liquid_fall=float(fl),fall_gpe=float(mass*p.g*(z[1]-z[0])),phase_delta=final[:,6:]-r[:,6:])
def step(q,s,z,p,dt,*,mix,fall,k,settle,cooling,sensible,conductance):
 start=inventory(q,s,z,p)
 q,fl=vertical(q,z,p,dt,mix,fall)
 # External *specified* cooling, not radiative prediction.
 before_ice=float(q[-1,5]-q[-1,6]-q[-1,7]);q[-1,4]-=cooling*dt;q,T=project(q,p)
 fl["ice_from_cooling"]=float(q[-1,5]-q[-1,6]-q[-1,7])-before_ice
 # Material source actual Q45 lower-layer kernel at total overburden P.
 pp=layer_params(q,p)[0]
 a,b,fg=ground.exchange(q[:1],s,M,pp,dt,CS,CD,k,settle)
 # A one-box centroid comparator can use nonzero z[0]. The actual
 # Q45 surface interface transports enthalpy at z=0; pay its net GPE
 # change from ground thermal energy (opposite sign for settling).
 dm=float(a[0,0]-q[0,0]);b[0,1]-=dm*p.g*z[0]
 q[0]=a[0];s=b;fl["ground_gpe"]=dm*p.g*z[0]
 # Ground mass exchange changes true pressure proportionally; reproject using
 # recomputed actual weights (previous kernel used held-pressure ratio for step).
 q,T=project(q,p);Ts,Td,_=ground.surface_decode(s,p,CS,CD)
 H=sensible*(Ts[0]-T[0]);G=conductance*(Ts[0]-Td[0])
 q[0,4]+=dt*H;s[0,1]-=dt*(H+G);s[0,2]+=dt*G
 q,T=project(q,p);ground.surface_decode(s,p,CS,CD)
 r=inventory(q,s,z,p)-start;r[2]+=cooling*dt
 fl.update({x:float(fg[x][0]) for x in ('deposited','evaporated','ice_settled','liquid_settled')})
 return q,s,fl,r
def run(q,s,z,p=P,seconds=21600,dt=300,**controls):
 opts=dict(mix=1e-6,fall=1e-4,k=3e-7,settle=1e-5,cooling=80.,sensible=.2,conductance=.5);opts.update(controls)
 if len(q) not in (1,2) or np.any(q[:,1:4]) or not np.isfinite(dt) or dt<=0 or not np.isfinite(seconds) or seconds<0 or not all(np.isfinite(v) and v>=0 for v in opts.values()):raise ValueError('unsupported controls')
 q=q.copy();s=s.copy();initial=metrics(q,s,z,p);i0=inventory(q,s,z,p);t=0.;mr=np.zeros(3);lr=np.zeros(3);sums={};hist=[];counts=0;first_ice=None;max_ice=0.
 while t<seconds:
  h=min(dt,seconds-t);q,s,fl,r=step(q,s,z,p,h,**opts);t+=h;counts+=1
  for k,v in fl.items():
   if k=='phase_delta':continue
   sums[k]=sums.get(k,0.)+v
  ice=float(q[-1,5]-q[-1,6]-q[-1,7]);max_ice=max(max_ice,ice)
  if first_ice is None and ice>1e-9:first_ice=dict(t=t,ice=ice,**metrics(q,s,z,p))
  lr=np.maximum(lr,abs(r));r=inventory(q,s,z,p)-i0;r[2]+=opts['cooling']*t;mr=np.maximum(mr,abs(r))
  if counts%12==0 or t==seconds:hist.append(dict(t=t,**metrics(q,s,z,p)))
 return dict(initial=initial,final=metrics(q,s,z,p),initial_budget=i0.tolist(),local_residual=lr.tolist(),max_residual=mr.tolist(),transfer=sums,first_upper_ice=first_ice,max_upper_ice=max_ice,controls=opts,dt=dt,seconds=seconds,history=hist)
