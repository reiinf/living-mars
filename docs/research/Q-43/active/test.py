"""Reproducible Q43 active-composition experiments; independent face ledger."""
from core import *
from dataclasses import replace
import time,json
from pathlib import Path
q41=load('q43_q41_baseline',root/'Q-41'/'moist-core'/'coupled.py')
class Audit:
 def __init__(self): self.max=0;self.stages=0
 def __call__(self,**x):
  m=x['mesh'];a=m.area;dt=x['dt']
  for i,old,new in [(1,x['old'],x['stage1_raw']),(2,x['stage1'],x['stage2_raw'])]:
   flux=x['flux'+str(i)]
   pred=np.zeros((m.n,5))
   # independent np.add.at against exact common flux data; include metric J source
   f=flux[:,[0,1,2,3,4]]
   np.add.at(pred,m.l,-f);np.add.at(pred,m.r,f);pred/=a[:,None]
   pred[:,1]+=x['heat'+str(i)];pred[:,4]+=x['j_source'+str(i)]
   state=lambda z:np.column_stack((z[:,0],z[:,4],z[:,5],z[:,6],j_density(z,m,self.p)))
   u=state(old);v=state(new)
   err=np.max(abs(v-u-dt*pred)/np.maximum(1,np.maximum(abs(u),abs(v))))
   self.max=max(self.max,float(err));self.stages+=1
   assert err<1e-10
   assert np.all(new[:,5]>=0) and np.all(new[:,6]>=0) and np.all(new[:,5]>=new[:,6]) and np.all(new[:,0]>new[:,5])
   assert np.max(abs(flux[:,5]+flux[:,2]-flux[:,0]))/max(1.,np.max(abs(flux[:,0])))<1e-10
   assert np.max(abs(flux[:,6]+flux[:,3]-flux[:,2]))/max(1.,np.max(abs(flux[:,2])))<1e-10

def measure(q,m):
 s=q[:,0];f=q[:,5]/s;mass=m.area*s;avg=lambda x:float(mass@x/mass.sum())
 return dict(var=avg((f-avg(f))**2),min=float(f.min()),max=float(f.max()),vap=float(m.area@q[:,6]/m.area.sum()),ice=float(m.area@(q[:,5]-q[:,6])/m.area.sum()))
def case(level,kind,seconds,high,dtmax=np.inf):
 m=Mesh(level);p=Parameters();xyz=m.xyz;x=xyz[:,0];z=xyz[:,2]
 U=12.;T=np.full(m.n,210.);wc=np.full(m.n,.000002)
 if kind=='smooth': wc*=1+.85*x
 elif kind=='sharp':wc*=2*(x>.1)
 elif kind=='cloud':wc=(.005+.004*x)/170;T[:]=188.
 elif kind=='constant':pass
 elif kind=='dry':wc[:]=0.
 elif kind=='zero':wc=(x>0)*.00001;T[:]=188.
 else:raise ValueError(kind)
 u=U*np.cross([0,0,1.],xyz)
 A=(.5*U*U+p.rotation*m.radius*U)/((p.R*(1-wc)+p.Rv*wc)*T)
 s=170*np.exp(A*(1-z*z));w=wc*s
 q=state(s,T,w,w,m,p,u)
 a=Audit();a.p=p;t=time.perf_counter()
 r,info=run(q,m,p,seconds,high=high,on_flux=a,dtmax=dtmax)
 cpu=time.perf_counter()-t
 init=measure(q,m);end=measure(r,m)
 assert max(abs(info[k]) for k in ('total_relative','water_relative','dry_relative','energy_relative_residual','vapour_budget_relative','axial_characteristic_relative_residual'))<1e-10
 assert info['max_supersaturation']<1e-9 and info['max_cloud_saturation_relative']<1e-9
 return dict(level=level,cells=m.n,kind=kind,seconds=seconds,high=high,dtmax=None if np.isinf(dtmax) else dtmax,initial=init,end=end,var_retained=end['var']/init['var'] if init['var']>1e-30 else None,cpu=cpu,stage_audit=a.max,stages=a.stages,ledger=info),q,r,m,p

def main():
 for lev,kind,sec in [(1,'dry',3600),(1,'constant',3600),(1,'sharp',7200),(1,'cloud',7200),(1,'zero',7200),(1,'smooth',88775),(2,'smooth',88775),(3,'smooth',22193.75)]:
  for high in (False,True):
   d,q,r,m,p=case(lev,kind,sec,high)
   if kind in ('dry','constant'):
    old,_=q41.run(q,m,p,sec);d['q41_max_relative']=float(np.max(abs(old-r)/np.maximum(1,abs(old))))
    assert d['q41_max_relative']<1e-8
   print(json.dumps(d,allow_nan=False),flush=True)
 for cap in (120,60,30):
  d,*_=case(1,'cloud',3600,True,cap);print(json.dumps(d,allow_nan=False),flush=True)
 # gauge shift for active phase and variable water
 d,q,r,m,p=case(1,'cloud',3600,True,60);g=replace(p,href=+7e6);qq=q.copy();qq[:,4]+=g.href*qq[:,5]
 rr,info=run(qq,m,g,3600,high=True,dtmax=60);rr[:,4]-=g.href*rr[:,5]
 print(json.dumps(dict(gauge_error=float(np.max(abs(rr-r)/np.maximum(1,abs(r)))),gauge_ledger=info)),flush=True)
 assert np.max(abs(rr-r)/np.maximum(1,abs(r)))<1e-8
if __name__=='__main__':main()
