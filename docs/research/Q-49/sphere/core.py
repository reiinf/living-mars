"""Q49 simple first-order finite donor spherical active mixed stable-phase kernel.
Shared D,V,I,L,E,J,K Rusanov flux, Q41 geometry; no high-order/entropy limiter.
Raw Euler states are mass/energy books, immediately equilibrated at same E.
"""
from pathlib import Path
import importlib.util,sys
import numpy as np
root=Path(__file__).resolve().parents[2]
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
thermo=load('q49_equilibrium',Path(__file__).with_name('thermo.py'))
geo=load('q49_q41_geometry',root/'Q-41'/'entropy'/'entropy_core.py')
Mesh=geo.Mesh
Parameters,state,quantities,phase,partial_pressure,entropy_area,entropy_pressure=(getattr(thermo,n) for n in ('Parameters','state','quantities','phase','partial_pressure','entropy_area','entropy_pressure'))
j_density=geo.axial_density
def bound(q,m,p):
 s,u,T,P,w,v,d,i,C,R,l=quantities(q,p)
 speed=np.linalg.norm(u,axis=1)+np.sqrt((1+R/C)*P/s)
 f=np.maximum(speed[m.l],speed[m.r])*m.length;return p.cfl*np.min(m.area/m.accumulate(f,f))

class Reconstruction(geo.Operator):
 def __init__(self,m,quad=4):
  super().__init__(m,high_order=False,quad=quad)
 def calc(self,q,p):
  m=self.m;l,r=m.l,m.r;R0=m.radius;O=p.rotation;c=self.coslat;c2=c*c
  s,u,T,P,w,v,d,i,C,R,L=quantities(q,p);parts=np.column_stack((d,v,i,L));f=parts/s[:,None]
  U=np.sum(u*self.east,axis=1)/c;V=np.sum(u*self.north,axis=1)
  re=R/s;ce=C/s;A=(.5*U*U+O*R0*U)/(re*T)
  # Frozen local reference density along face, preserving species fractions.
  # Donor coefficient lambda >= abs(u_n) ensures no outgoing flux from
  # an exactly empty local constituent, independent of other phase.
  h=(q[:,4]-.5*s*np.sum(u*u,axis=1))/s
  def trace(idx):
   ss=s[idx,None]*np.exp(A[idx,None]*(self.qc2-c2[idx,None]))
   ue=U[idx,None]*self.qc;un=np.broadcast_to(V[idx,None],ss.shape);vn=ue*self.qne+un*self.qnn
   pp=re[idx,None]*ss*T[idx,None];lam=abs(vn)+np.sqrt((1+re[idx,None]/ce[idx,None])*pp/ss)
   mass=ss[:,:,None]*f[idx,None,:];E=ss*(h[idx,None]+.5*(ue*ue+un*un));J=ss*R0*self.qc*(ue+O*R0*self.qc);K=ss*un
   return ss,ue,un,vn,pp,lam,mass,E,J,K
  al,bl=trace(l),trace(r);sa,ua,va,na,pa,la,ma,ea,ja,ka=al;sb,ub,vb,nb,pb,lb,mb,eb,jb,kb=bl
  lam=np.maximum(la,lb)
  fa=.5*(na+lam);fb=.5*(nb-lam)
  Fsp=fa[:,:,None]*ma+fb[:,:,None]*mb
  Pf=.5*(pa+pb)
  FE=fa*ea+fb*eb+.5*(pa*na+pb*nb)
  FJ=fa*ja+fb*jb+R0*self.qc*Pf*self.qne
  FK=fa*ka+fb*kb+Pf*self.qnn
  flux=self._integrate(np.concatenate((Fsp,FE[:,:,None],FJ[:,:,None],FK[:,:,None]),axis=2))
  # Q41 local meridional reference pressure source; no axial J source.
  src=m.accumulate(self._integrate(pa*self.qnn),-self._integrate(pb*self.qnn))/m.area
  rate=m.accumulate(-flux,flux)/m.area[:,None];rate[:,6]+=src
  rs=rate[:,:4].sum(axis=1);east=(rate[:,5]-O*R0*R0*c2*rs)/(R0*c)
  rhs=np.column_stack((rs,east[:,None]*self.east+rate[:,6,None]*self.north,rate[:,4],rate[:,1:4].sum(axis=1),rate[:,1],rate[:,3]))
  F=flux[:,:4].sum(axis=1);FW=flux[:,1:4].sum(axis=1)
  common=np.column_stack((F,flux[:,4],FW,flux[:,1],flux[:,5],flux[:,0],flux[:,2],flux[:,3]))
  self.j_source=np.zeros(m.n);self.j_flux=common[:,4]
  return rhs,common,0.

def require_donor(q,f,dt,m):
 s,u,w,v,d,i,l=thermo.masses(q);stocks=np.column_stack((s,d,v,i,l));fl=f[:,[0,5,3,6,7]]
 out=dt*m.accumulate(np.maximum(fl,0),np.maximum(-fl,0))/m.area[:,None]
 frac=np.divide(out,stocks,out=np.where(out>0,np.inf,0.),where=stocks>0)
 if np.any(np.isinf(frac)):raise RuntimeError('outgoing exact-zero constituent')
 return float(frac.max()),frac.max(axis=0)

def run(q,m,p,seconds,*,active=True,dtmax=np.inf,heat=None,on_flux=None,quad=4):
 if not np.isfinite(seconds) or seconds<0 or dtmax<=0 or p.drag!=0:raise ValueError('unsupported time or drag')
 q=np.asarray(q,float).copy();thermo.masses(q)
 if np.max(abs(np.sum(q[:,1:4]*m.xyz,axis=1)))>1e-10*max(1,np.max(abs(q[:,1:4]))):raise ValueError('non-tangent momentum')
 a=m.area;initial=a@q;j0=j_density(q,m,p);J0=float(a@j0);Jabs0=float(a@abs(j0));before=q.copy()
 eq=lambda x:phase(x,p) if active else x
 q=eq(q);netphase=a@(q[:,6:]-before[:,6:]);initial_phase=netphase.copy()
 rec=Reconstruction(m,quad);t=0.;steps=0;retries=0;Q=0.;maxdonor=np.zeros(5);Tmin=1e9;Tmax=0.;minice=1e9;minliquid=1e9;maxsup=0.;maxsat=0.;crosses=0;triple_samples=0;stage_residual=0.
 def observe(x):
  nonlocal Tmin,Tmax,minice,minliquid,maxsup,maxsat,triple_samples
  ss,u,T,P,w,v,d,i,C,R,l=quantities(x,p);pv=p.g*ss*p.Rv*v/R;es=np.empty_like(T)
  for kind,mask in [('ice',T<=thermo.TM),('liquid',T>thermo.TM)]:
   if mask.any():es[mask]=thermo.psat(T[mask],kind)
  Tmin=min(Tmin,float(T.min()));Tmax=max(Tmax,float(T.max()));minice=min(minice,float(i.min()));minliquid=min(minliquid,float(l.min()))
  maxsup=max(maxsup,float(np.max(np.maximum(0,(pv-es)/es))));cloud=i+l>1e-10
  if np.any(cloud):maxsat=max(maxsat,float(np.max(abs(pv[cloud]/es[cloud]-1))))
  triple_samples+=int(np.count_nonzero((i>1e-10)&(l>1e-10)))
  return T
 prevT=observe(q)
 while t<seconds:
  dt=min(seconds-t,bound(q,m,p)*.8,dtmax)
  rhs,F,_=rec.calc(q,p);Q1=np.zeros(m.n) if heat is None else np.broadcast_to(heat(t),(m.n,));rhs[:,4]+=Q1
  while True:
   try:
    dv,dfrac=require_donor(q,F,dt,m)
    if dv>1-32*np.finfo(float).eps:raise ValueError('finite donor bound')
    raw=q+dt*rhs
    # Independently scatter actual constituent fluxes, not a phase-dependent
    # residual clip. Raw I representation may differ only by arithmetic.
    ss,uu,ww,vv,dd,ii,ll=thermo.masses(q);old=np.column_stack((dd,vv,ii,ll))
    g=F[:,[5,3,6,7]];expected=old+dt*m.accumulate(-g,g)/m.area[:,None]
    scale=np.maximum(1,old+abs(expected));tol=64*np.finfo(float).eps*scale
    if np.any(expected < -tol):raise ValueError('negative independently transported species')
    _,_,_,rv,rd,ri,rl=thermo.masses(raw);actual=np.column_stack((rd,rv,ri,rl));err=float(np.max(abs(actual-expected)/scale))
    if err>1e-11:raise ValueError('raw constituent representation mismatch')
    nxt=eq(raw);newT=quantities(nxt,p)[2];break
   except (ValueError,FloatingPointError):
    dt*=.5;retries+=1
    if dt<1e-6:raise RuntimeError('finite donor/phase bracket guard failed')
  dp=nxt[:,6:]-raw[:,6:]
  if on_flux is not None:on_flux(previous=q,old=q,raw=raw,final=nxt,flux=F,heat=Q1,dt=dt,mesh=m,phase_delta=dp,j_source=np.zeros(m.n))
  netphase+=a@dp;Q+=float(a@Q1)*dt;maxdonor=np.maximum(maxdonor,dfrac);stage_residual=max(stage_residual,err)
  # Count cell events reaching/leaving triple boundary (not all literal crossings).
  crosses+=int(np.count_nonzero((prevT<thermo.TM)&(newT>=thermo.TM)|(prevT>thermo.TM)&(newT<=thermo.TM)|(prevT==thermo.TM)&(newT!=thermo.TM)))
  q=nxt;t+=dt;steps+=1;prevT=observe(q)
  if steps>1_000_000:raise RuntimeError('time guard')
 last=a@q;j=j_density(q,m,p);J=float(a@j);Jscale=max(1.,Jabs0,float(a@abs(j)));scale=lambda x,y:float((x-y)/max(1.,abs(y)))
 return q,dict(steps=steps,retries=retries,minT=Tmin,maxT=Tmax,minice=minice,minliquid=minliquid,max_supersaturation=maxsup,max_cloud_saturation_relative=maxsat,phase_boundary_events=crosses,triple_cell_samples=triple_samples,total_relative=scale(last[0],initial[0]),dry_relative=scale(last[0]-last[5],initial[0]-initial[5]),water_relative=scale(last[5],initial[5]),energy_relative_residual=float((last[4]-initial[4]-Q)/max(1,abs(initial[4]))),heat_J=Q,vapour_budget_relative=float((last[6]-initial[6]-netphase[0])/max(1.,abs(initial[5]))),liquid_budget_relative=float((last[7]-initial[7]-netphase[1])/max(1.,abs(initial[5]))),net_phase_vapour_kg=float(netphase[0]),net_phase_liquid_kg=float(netphase[1]),initial_phase_vapour_kg=float(initial_phase[0]),axial_characteristic_relative_residual=(J-J0)/Jscale,axial_characteristic_Nms=Jscale,max_raw_species_representation_relative=stage_residual,gross_donor_max_total_dry_vapour_ice_liquid=maxdonor.tolist(),mode='q49_mixed_phase_low_order')
