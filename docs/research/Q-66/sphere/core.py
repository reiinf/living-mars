"""Q66 bounded bulk hydrostatic terrain + actual Q60/Q49 moist low flux.
q=(sigma,mxyz,E_total,W,V,L), E_total=H+KE+g*z*sigma. No high terrain.
"""
from pathlib import Path
import importlib.util,sys
from dataclasses import replace
import numpy as np
root=Path(__file__).resolve().parents[2]
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q60=load('q66_q60',root/'Q-60'/'sphere'/'core.py');base=q60.base;thermo=q60.thermo
Mesh,Parameters,j_density=q60.Mesh,q60.Parameters,q60.j_density

def terrain(z,n):
 a=np.broadcast_to(z,(n,)).astype(float)
 if not np.all(np.isfinite(a)):raise ValueError('nonfinite terrain')
 return a

def thermal(q,z,p):
 a=np.asarray(q,float).copy();a[:,4]-=p.g*np.asarray(z)*a[:,0];return a

def state(s,T,w,v,l,m,p,z,u=None):
 a=q60.state(s,T,w,v,l,m,p,u);a[:,4]+=p.g*terrain(z,m.n)*a[:,0];return a

def quantities(q,p,z):return q60.quantities(thermal(q,z,p),p)
def phase(q,p,z):
 a=np.asarray(q,float).copy();a[:,6:]=q60.phase(thermal(q,z,p),p)[:,6:];return a

def entropy_area(q,p,z):return q60.entropy_area(thermal(q,z,p),p)
def entropy_pressure(q,p,z):return q60.entropy_pressure(thermal(q,z,p),p)

def _canonical(q,p,z,z0):
 a=np.asarray(q,float).copy();a[:,4]-=p.href*a[:,5]+p.g*z0*a[:,0];return a

def _restore(q,p,z0):
 a=q.copy();a[:,4]+=p.href*a[:,5]+p.g*z0*a[:,0];return a

def _restore_flux(F,p,z0):
 a=F.copy();a[:,1]+=p.href*a[:,2]+p.g*z0*a[:,0];return a

class Reconstruction(base.Reconstruction):
 """Same actual Q49 quadrature/LLF donor; one static terrain face height.
 Axial source integrates pressure lift difference, removing the analytically
 zero flat latitude-reference integral rather than a state-dependent rescale.
 """
 def calc(self,q,p,z):
  m=self.m;l,r=m.l,m.r;R0=m.radius;O=p.rotation;c=self.coslat;c2=c*c
  qt=thermal(q,z,p);s,u,T,P,w,v,d,i,C,R,L=q60.quantities(qt,p);parts=np.column_stack((d,v,i,L));f=parts/s[:,None]
  U=np.sum(u*self.east,axis=1)/c;V=np.sum(u*self.north,axis=1);re=R/s;ce=C/s;A=(.5*U*U+O*R0*U)/(re*T)
  H=(qt[:,4]-.5*s*np.sum(u*u,axis=1))/s
  faceh=np.maximum(z[l],z[r])
  def trace(idx):
   flat=s[idx,None]*np.exp(A[idx,None]*(self.qc2-c2[idx,None]));lift=np.exp(-p.g*(faceh-z[idx])[:,None]/(re[idx,None]*T[idx,None]));ss=flat*lift
   ue=U[idx,None]*self.qc;un=np.broadcast_to(V[idx,None],ss.shape);vn=ue*self.qne+un*self.qnn
   pp0=re[idx,None]*flat*T[idx,None];pp=pp0*lift;lam=abs(vn)+np.sqrt((1+re[idx,None]/ce[idx,None])*pp/ss)
   mass=ss[:,:,None]*f[idx,None,:];E=ss*(H[idx,None]+.5*(ue*ue+un*un)+p.g*faceh[:,None]);J=ss*R0*self.qc*(ue+O*R0*self.qc);K=ss*un
   # Stable lift pressure difference via expm1, avoids subtract cancellation.
   return ss,ue,un,vn,pp,lam,mass,E,J,K,lift[:,0],np.expm1(-p.g*(faceh-z[idx])/(re[idx]*T[idx]))
  sa,ua,va,na,pa,la,ma,ea,ja,ka,lifta,da=trace(l);sb,ub,vb,nb,pb,lb,mb,eb,jb,kb,liftb,db=trace(r)
  lam=np.maximum(la,lb);fa=.5*(na+lam);fb=.5*(nb-lam);Fsp=fa[:,:,None]*ma+fb[:,:,None]*mb;Pf=.5*(pa+pb)
  FE=fa*ea+fb*eb+.5*(pa*na+pb*nb);FJ=fa*ja+fb*jb;FK=fa*ka+fb*kb+Pf*self.qnn
  flux=self._integrate(np.concatenate((Fsp,FE[:,:,None],FJ[:,:,None],FK[:,:,None]),axis=2))
  # The flat zonal reference pressure has zero analytic cell integral;
  # only terrain-induced change enters the axial source. Meridional
  # reference (metric + terrain) remains full Q49 local lifted pressure.
  # Actual Q41 endpoint-primitive idea, now for pressure torque.
  # The same anchored integral at a shared vertex telescopes for each
  # cell, including A!=0. At A=0 it is the exact Killing-vector integral.
  def primitive(idx,end):
   zlat=m.xyz[idx,2];d=.5*(end-zlat);tn=.5*(end+zlat)[:,None]+d[:,None]*self.pnodes
   value=P[idx,None]*np.exp(A[idx,None]*(1-tn*tn-c2[idx,None]))
   return R0*R0*d*np.sum(value*self.pweights[None,:],axis=1)
  integral_l=primitive(l,self.zp)-primitive(l,self.zm);integral_r=primitive(r,self.zp)-primitive(r,self.zm)
  flux[:,5]+=.5*(integral_l*lifta+integral_r*liftb)
  jl=integral_l*da;jr=integral_r*db
  jsrc=m.accumulate(jl,-jr)/m.area;nsrc=m.accumulate(self._integrate(pa*self.qnn),-self._integrate(pb*self.qnn))/m.area
  rate=m.accumulate(-flux,flux)/m.area[:,None];rate[:,5]+=jsrc;rate[:,6]+=nsrc
  rs=rate[:,:4].sum(axis=1);east=(rate[:,5]-O*R0*R0*c2*rs)/(R0*c)
  rhs=np.column_stack((rs,east[:,None]*self.east+rate[:,6,None]*self.north,rate[:,4],rate[:,1:4].sum(axis=1),rate[:,1],rate[:,3]))
  common=np.column_stack((flux[:,:4].sum(axis=1),flux[:,4],flux[:,1:4].sum(axis=1),flux[:,1],flux[:,5],flux[:,0],flux[:,2],flux[:,3]))
  self.j_source=jsrc;self.j_face_left=jl;self.j_face_right=jr;self.face_height=faceh
  return rhs,common,dict(j_source=jsrc,j_face_left=jl,j_face_right=jr,face_height=faceh)

def run(q,z,m,p,seconds,*,active=True,dtmax=np.inf,heat=None,on_flux=None,quad=4,entropy_guard=True,audit_phase=False):
 """Actual shared finite donor Euler + phase. Closed frozen/all-vapour guard.
 Static terrain datum and water energy reference removed before transport.
 """
 if not np.isfinite(seconds) or seconds<0 or np.isnan(dtmax) or dtmax<=0 or p.drag!=0:raise ValueError('unsupported time/dt/drag')
 z=terrain(z,m.n);z0=float(z.min());zc=z-z0;pp=replace(p,href=0.);q=_canonical(q,p,z,z0);thermo.masses(q)
 if q.shape!=(m.n,8) or np.max(abs(np.sum(q[:,1:4]*m.xyz,axis=1)))>1e-10*max(1,np.max(abs(q[:,1:4]))):raise ValueError('shape or non-tangent momentum')
 a=m.area;initial=a@q;j0=j_density(q,m,pp);J0=float(a@j0);Ja0=float(a@abs(j0));before=q.copy()
 q=phase(q,pp,zc) if active else q;quantities(q,pp,zc);netphase=a@(q[:,6:]-before[:,6:]);initial_phase=netphase.copy()
 rec=Reconstruction(m,quad);t=0.;steps=retries=0;Q=torque=0.;maxdonor=np.zeros(5);Tmin=1e9;Tmax=0.;minice=minliquid=1e9;crosses=triple_samples=stage_residual=0.
 checked=skipped=entropy_retries=0;entropy_min=1e99;entropy_total=0.;phase_min=1e99;phase_undefined=phase_negative=phase_audited=0;tolS=2e-12
 def observe(q):
  nonlocal Tmin,Tmax,minice,minliquid,triple_samples
  s,u,T,P,w,v,d,i,C,R,L=quantities(q,pp,zc);Tmin=min(Tmin,float(T.min()));Tmax=max(Tmax,float(T.max()));minice=min(minice,float(i.min()));minliquid=min(minliquid,float(L.min()));triple_samples+=int(np.count_nonzero((i>1e-10)&(L>1e-10)));return T
 prev=observe(q)
 while t<seconds:
  qt=thermal(q,zc,pp);enforce=entropy_guard and heat is None and (not active or q60.vapour_only(q));dt=min(seconds-t,base.bound(qt,m,pp)*.8,dtmax)
  rhs,F,meta=rec.calc(q,pp,zc);H=np.zeros(m.n) if heat is None else np.broadcast_to(heat(t),(m.n,));rhs[:,4]+=H
  while True:
   try:
    dv,dfrac=base.require_donor(q,F,dt,m)
    if dv>1-32*np.finfo(float).eps:raise ValueError('finite donor')
    raw=q+dt*rhs;ss,uu,ww,vv,dd,ii,ll=thermo.masses(q);old=np.column_stack((dd,vv,ii,ll));g=F[:,[5,3,6,7]]
    expected=old+dt*m.accumulate(-g,g)/m.area[:,None];scale=np.maximum(1,old+abs(expected));tol=64*np.finfo(float).eps*scale
    if np.any(expected < -tol):raise ValueError('negative independently transported species')
    _,_,_,rv,rd,ri,rl=thermo.masses(raw);actual=np.column_stack((rd,rv,ri,rl));err=float(np.max(abs(actual-expected)/scale))
    if err>1e-11:raise ValueError('raw constituent representation mismatch')
    nxt=phase(raw,pp,zc) if active else raw.copy();T=quantities(nxt,pp,zc)[2];gain=None
    if enforce:
     gain=q60.entropy_delta(qt,thermal(raw,zc,pp),a,pp)
     if gain < -tolS:entropy_retries+=1;raise ValueError('frozen low terrain entropy failure')
    break
   except (ValueError,FloatingPointError):
    dt*=.5;retries+=1
    if dt<1e-6:raise RuntimeError('finite donor/phase/entropy terrain guard failed')
  dp=nxt[:,6:]-raw[:,6:];Jrate=float(np.sum(meta['j_face_left']-meta['j_face_right'],dtype=np.longdouble));torque+=dt*Jrate
  if enforce:checked+=1;entropy_min=min(entropy_min,gain);entropy_total+=gain
  elif active and entropy_guard and heat is None:skipped+=1
  if active and audit_phase:
   pg=q60.phase_entropy_audit(thermal(raw,zc,pp),thermal(nxt,zc,pp),pp);ok=np.isfinite(pg);phase_undefined+=int((~ok).sum());phase_audited+=int(ok.sum());phase_negative+=int((pg < -tolS).sum())
   if np.any(ok):phase_min=min(phase_min,float(pg[ok].min()))
  if on_flux is not None:on_flux(previous=_restore(q,p,z0),old=_restore(q,p,z0),raw=_restore(raw,p,z0),final=_restore(nxt,p,z0),flux=_restore_flux(F,p,z0),heat=H,dt=dt,mesh=m,phase_delta=dp,j_source=meta['j_source'].copy(),j_face_left=meta['j_face_left'].copy(),j_face_right=meta['j_face_right'].copy(),face_height=meta['face_height']+z0,entropy_gain=gain)
  netphase+=a@dp;Q+=float(a@H)*dt;maxdonor=np.maximum(maxdonor,dfrac);stage_residual=max(stage_residual,err)
  crosses+=int(np.count_nonzero((prev<thermo.TM)&(T>=thermo.TM)|(prev>thermo.TM)&(T<=thermo.TM)|(prev==thermo.TM)&(T!=thermo.TM)));q=nxt;t+=dt;steps+=1;prev=observe(q)
  if steps>1_000_000:raise RuntimeError('time guard')
 last=a@q;j=j_density(q,m,pp);J=float(a@j);Js=max(1.,Ja0,float(a@abs(j)));scale=lambda x,y:float((x-y)/max(1.,abs(y)))
 return _restore(q,p,z0),dict(steps=steps,retries=retries,minT=Tmin,maxT=Tmax,minice=minice,minliquid=minliquid,phase_boundary_events=crosses,triple_cell_samples=triple_samples,total_relative=scale(last[0],initial[0]),dry_relative=scale(last[0]-last[5],initial[0]-initial[5]),water_relative=scale(last[5],initial[5]),energy_relative_residual=float((last[4]-initial[4]-Q)/max(1.,abs(initial[4]))),heat_J=Q,vapour_budget_relative=float((last[6]-initial[6]-netphase[0])/max(1.,abs(initial[5]))),liquid_budget_relative=float((last[7]-initial[7]-netphase[1])/max(1.,abs(initial[5]))),net_phase_vapour_kg=float(netphase[0]),net_phase_liquid_kg=float(netphase[1]),initial_phase_vapour_kg=float(initial_phase[0]),terrain_torque_Nms=torque,axial_characteristic_relative_residual=(J-J0-torque)/Js,axial_characteristic_Nms=Js,max_raw_species_representation_relative=stage_residual,gross_donor_max_total_dry_vapour_ice_liquid=maxdonor.tolist(),entropy_checked_steps=checked,entropy_skipped_active=skipped,entropy_anchor_retries=entropy_retries,entropy_step_min=None if entropy_min==1e99 else entropy_min,entropy_sum_steps=entropy_total,phase_entropy_min=None if phase_min==1e99 else phase_min,phase_entropy_audited=phase_audited,phase_entropy_undefined=phase_undefined,phase_entropy_negative=phase_negative,mode='q66_terrain_moist_low')
