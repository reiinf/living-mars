"""Independent short forced mixed-phase check of Q39's *separate* Q37 moist sibling."""
from pathlib import Path
import numpy as np
import importlib.util,sys,json,time
p0=Path(__file__).resolve().parents[1]/'moist'/'moist.py'
sp=importlib.util.spec_from_file_location('moist_under_test',p0);api=importlib.util.module_from_spec(sp);sys.modules[sp.name]=api;sp.loader.exec_module(api)
m=api.Mesh(1);p=api.Parameters();a=m.area;x=m.xyz[:,0];z=m.xyz[:,2]
s=170+4*x; t=195+9*z; w=s*(.0007+.0002*x);v=w*(.5+.45*z)
u=8*np.cross([0,0,1.],m.xyz)
q=api.state(s,t,w,v,m,p,u); selected=[0,4,5,6];init=a@q
seconds=.25*88775; x=x-a@x/sum(a)
heat=lambda t:.2+3*x*np.sin(2*np.pi*t/88775.)
class Oracle:
 def __init__(self):
  self.max_stage=np.zeros(4);self.max_phase=np.zeros(3);self.min_dry=np.inf;self.min_water=np.inf;self.min_vap=np.inf;self.min_ice=np.inf
  self.steps=0;self.heat=0.;self.phase_kg=0.;self.first=None
 def __call__(self,previous,old,stage1_raw,stage1,stage2_raw,final_raw,final,flux1,flux2,heat1,heat2,dt,mesh,phase0,phase1,phase2):
  def div(F):
   r=np.zeros((mesh.n,4));np.add.at(r,mesh.l,-F);np.add.at(r,mesh.r,F);return r
  def rhs(F,H):
   r=div(F);r[:,1]+=H*a;return r/a[:,None]
  def err(expected,actual,scale):
   return np.max(abs(expected-actual)/np.maximum(abs(scale),1e-12),axis=0)
  prev=previous[:,selected];o=old[:,selected];y=stage1_raw[:,selected];p1=stage1[:,selected];y2=stage2_raw[:,selected];f0=final_raw[:,selected];f=final[:,selected]
  if self.first is None:self.first=prev.copy()
  self.max_stage=np.maximum.reduce([self.max_stage,err(o+dt*rhs(flux1,heat1),y,o),err(p1+dt*rhs(flux2,heat2),y2,o),err(.5*(o+y2),f0,o)])
  for i,(before,after,delta) in enumerate(((prev,o,phase0),(y,p1,phase1),(f0,f,phase2))):
   pred=before.copy();pred[:,3]+=delta
   self.max_phase[i]=max(self.max_phase[i],float(np.max(err(pred,after,o))))
  for v in (prev,o,y,p1,y2,f0,f):
   self.min_dry=min(self.min_dry,float(np.min(v[:,0]-v[:,2])))
   self.min_water=min(self.min_water,float(np.min(v[:,2])))
   self.min_vap=min(self.min_vap,float(np.min(v[:,3])))
   self.min_ice=min(self.min_ice,float(np.min(v[:,2]-v[:,3])))
  self.phase_kg+=float(a@(phase0+.5*phase1+phase2));self.heat+=float(.5*dt*(a@(heat1+heat2)));self.steps+=1
def get(r):
 ss,uu,tt,PI,ww,vv,dd,ii,C,R=api.quantities(r,p)
 sat=np.exp(9.550426-5723.265/tt+3.53068*np.log(tt)-.00728332*tt)
 pv=p.g*ss*p.Rv*vv/(p.R*dd+p.Rv*vv)
 return dict(Tmin=float(tt.min()),Tmax=float(tt.max()),Tmean=float(a@(tt*ss)/(a@ss)),kinetic_J=float(a@(.5*ss*np.sum(uu*uu,axis=1))),sensible_J=float(a@(C*tt)),latent_J=float(a@(p.Lv0*vv)),vapour_kg=float(a@vv),ice_kg=float(a@ii),max_supersaturation=float(np.max(np.maximum(0,pv/sat-1))),cloud_sat_error=float(np.max(abs(pv[ii>1e-12]/sat[ii>1e-12]-1))) if np.any(ii>1e-12) else None)
for active in (False,True):
 audit=Oracle();start=time.process_time()
 out,info=api.run(q,m,p,seconds,active=active,heat=heat,on_flux=audit)
 final=a@out
 # initial t=0 phase may have been projected before first callback.
 phase_init=float(a@audit.first[:,3]-init[6])
 row=dict(active=active,cells=m.n,seconds=seconds,steps=audit.steps,cpu_s=time.process_time()-start,
   stage_component_errors=audit.max_stage.tolist(),phase_local_errors=audit.max_phase.tolist(),
   min_dry=audit.min_dry,min_water=audit.min_water,min_vapour=audit.min_vap,min_ice=audit.min_ice,
   total_mass_residual=float((final[0]-init[0])/init[0]),dry_mass_residual=float(((final[0]-final[5])-(init[0]-init[5]))/(init[0]-init[5])),water_residual=float((final[5]-init[5])/init[5]),
   total_E_residual=float((final[4]-init[4]-audit.heat)/init[4]),vapour_residual=float((final[6]-init[6]-phase_init-audit.phase_kg)/init[5]),
   independent_heat_difference=float((audit.heat-.2*sum(a)*seconds)/init[4]),initial_phase_kg=phase_init,stage_phase_kg=audit.phase_kg,initial=get(q),final=get(out),runinfo=info)
 print(json.dumps(row),flush=True)
