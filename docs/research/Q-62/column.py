"""Hydrostatic finite mass two-level column, Q49 thermodynamics/Q45 surface.
Pressure coordinates with free zero-pressure top; no vertical momentum PDE.
"""
from pathlib import Path
import numpy as np
import importlib.util,sys
ROOT=Path(__file__).resolve().parents[1]
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q55=load('q62_q55',ROOT/'Q-55/column.py')
P=q55.P;th=q55.th;ground=q55.ground;CS=q55.CS;CD=q55.CD

def geometry(q,p=P):
 q=np.asarray(q,float)
 if q.shape!=(2,8) or not np.all(np.isfinite(q)) or np.any(q[:,0]<=0) or np.any(q[:,5]<0) or np.any(q[:,5]>=q[:,0]) or np.any(q[:,1:4]):raise ValueError('finite positive dry mass two hydrostatic layers at rest required')
 q,T=q55.project(q,p);s,W,V,L=q[:,0],q[:,5],q[:,6],q[:,7];D=s-W
 if len(s)!=2 or np.any(s<=0) or np.any(q[:,1:4]):raise ValueError('two hydrostatic static-momentum layers required')
 Pb=p.g*np.cumsum(s[::-1])[::-1];Pt=np.r_[Pb[1:],0.]
 A=(p.R*D+p.Rv*V)*T # int(p dz), J/m2
 scale=A/(p.g*s)
 dz=scale[0]*np.log(Pb[0]/Pt[0]);zb=np.array([0.,dz])
 mean=np.array([scale[0]*(1-Pt[0]/(Pb[0]-Pt[0])*np.log(Pb[0]/Pt[0])),dz+scale[1]])
 boundary=np.array([-Pt[0]*dz,Pb[1]*dz])
 G=p.g*s*mean;U=q[:,4]-A;E=U+G
 # Geometric/thermodynamic independent analytical identities, no fitting.
 if np.max(abs(G-(A+boundary)))>1e-6 or np.max(abs(E-(q[:,4]+boundary)))>1e-6:raise ArithmeticError('hydrostatic integral')
 pv=Pb*p.Rv*V/(p.R*D+p.Rv*V)
 return dict(T=T,Pb=Pb,Pt=Pt,z_interface=float(dz),scale=scale,z_mean=mean,pressure_integral=A,U=U,G=G,E=E,pv=pv)

def inventory(q,s,p=P):
 a=geometry(q,p);return np.array([sum(q[:,0]-q[:,5]),sum(q[:,5])+s[0,0],sum(a['E'])+s[0,1]+s[0,2]])

def account(q,r,p=P):
 """Exact finite moving-interface work and mass geopotential bookkeeping.
 At one pressure interface P_i=gσ_upper, z_i finite, midpoint product
 Δ(P_i z_i)=P_mid Δz_i + z_mid ΔP_i, positive into upper layer.
 """
 a,b=geometry(q,p),geometry(r,p);pa,pb=a['Pb'][1],b['Pb'][1];za,zb=a['z_interface'],b['z_interface']
 work=.5*(pa+pb)*(zb-za);mass_phi=.5*(za+zb)*(pb-pa)
 dh=r[:,4]-q[:,4];de=b['E']-a['E']
 res=de-dh-np.array([-1.,1.])*(work+mass_phi)
 return dict(work=float(work),mass_phi=float(mass_phi),residual=float(max(abs(res))),delta_h=dh.tolist(),delta_e=de.tolist())

def vertical(q,p,dt,mix,fall):
 q,T=q55.project(q,p);x=q.copy()
 f=min(q[:,0])*(-np.expm1(-mix*dt));a=q[0]*f/q[0,0];b=q[1]*f/q[1,0];e=a-b;e[0]=0.
 x[0]-=e;x[1]+=e;x,T=q55.project(x,p);a0=account(q,x,p)
 I=max(0.,x[1,5]-x[1,6]-x[1,7]);L=x[1,7];frac=-np.expm1(-fall*dt);fi=I*frac;fl=L*frac;mass=fi+fl
 h=(fi*th.phase_enthalpy(T[1],'ice',p) if fi else 0.)+(fl*th.phase_enthalpy(T[1],'liquid',p) if fl else 0.)
 packet=np.array([mass,0.,0.,0.,h,mass,0.,fl]);r=x.copy();r[0]+=packet;r[1]-=packet
 # H is the total hydrostatic column energy; adding a second m*g*Δz term
 # would inject energy. Potential carried at the interface is in account().
 r,T=q55.project(r,p);a1=account(x,r,p)
 return r,dict(swap=float(f),vapour_up=float(e[6]),ice_fall=float(fi),liquid_fall=float(fl),fall_work=a1['work'],fall_phi=a1['mass_phi']),[a0,a1]

def step(q,s,p,dt,*,mix,fall,k,settle,cooling,sensible,conductance):
 start=inventory(q,s,p);q,fl,led=vertical(q,p,dt,mix,fall)
 before=q.copy();ice=q[-1,5]-q[-1,6]-q[-1,7];q[-1,4]-=cooling*dt;q,T=q55.project(q,p)
 fl['ice_from_cooling']=float(q[-1,5]-q[-1,6]-q[-1,7]-ice);led.append(account(before,q,p))
 before=q.copy();pp=q55.layer_params(q,p)[0];a,s,fg=ground.exchange(q[:1],s,q55.M,pp,dt,CS,CD,k,settle);q[0]=a[0];q,T=q55.project(q,p);led.append(account(before,q,p))
 fl.update({x:float(fg[x][0]) for x in ('deposited','evaporated','ice_settled','liquid_settled')})
 before=q.copy();Ts,Td,_=ground.surface_decode(s,p,CS,CD);H=sensible*(Ts[0]-T[0]);G=conductance*(Ts[0]-Td[0])
 q[0,4]+=H*dt;s[0,1]-=(H+G)*dt;s[0,2]+=G*dt;q,T=q55.project(q,p);ground.surface_decode(s,p,CS,CD);led.append(account(before,q,p))
 r=inventory(q,s,p)-start;r[2]+=cooling*dt
 fl.update(interface_work=sum(x['work'] for x in led),interface_mass_phi=sum(x['mass_phi'] for x in led))
 return q,s,fl,r,max(x['residual'] for x in led)

def metrics(q,s,p):
 a=geometry(q,p);b=q55.metrics(q,s,a['z_mean'],p)
 b.update({k:v.tolist() if isinstance(v,np.ndarray) else v for k,v in a.items()});return b

def run(q,s,p=P,seconds=21600,dt=300,**controls):
 opts=dict(mix=1e-6,fall=1e-4,k=3e-7,settle=1e-5,cooling=80.,sensible=.2,conductance=.5);opts.update(controls)
 if len(q)!=2 or np.any(q[:,1:4]) or not np.isfinite(dt) or dt<=0 or not np.isfinite(seconds) or seconds<0 or not all(np.isfinite(v) and v>=0 for v in opts.values()):raise ValueError('unsupported controls')
 q=q.copy();s=s.copy();i0=inventory(q,s,p);initial=metrics(q,s,p);t=0.;mr=np.zeros(3);lr=np.zeros(3);ir=0.;sums={};hist=[];counts=0;first=None
 while t<seconds:
  h=min(dt,seconds-t);q,s,fl,r,workerr=step(q,s,p,h,**opts);t+=h;counts+=1
  for k,v in fl.items():sums[k]=sums.get(k,0.)+v
  lr=np.maximum(lr,abs(r));ir=max(ir,workerr);r=inventory(q,s,p)-i0;r[2]+=opts['cooling']*t;mr=np.maximum(mr,abs(r))
  if first is None and q[-1,5]-q[-1,6]-q[-1,7]>1e-9:first=dict(t=t,**metrics(q,s,p))
  if counts%12==0 or t==seconds:hist.append(dict(t=t,**metrics(q,s,p)))
 return dict(initial=initial,final=metrics(q,s,p),budget=i0.tolist(),local_residual=lr.tolist(),max_residual=mr.tolist(),interface_residual=ir,transfer=sums,controls=opts,dt=dt,seconds=seconds,first_upper_ice=first,history=hist)

def pulse(q,p=P,f=50.):
 """Actual finite upward sampled parcel, no artificial mass/energy added."""
 q,T=q55.project(q,p)
 if not np.isfinite(f) or not 0<=f<q[0,0]:raise ValueError('invalid pulse')
 e=q[0]*f/q[0,0];r=q.copy();r[0]-=e;r[1]+=e;r,T=q55.project(r,p)
 return r,account(q,r,p)
