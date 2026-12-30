"""Warm mixed-zero condensate gauge heldout localization."""
import numpy as np,json,hashlib
from dataclasses import replace
from guard import module,ROOT,thermo,run
f=ROOT/'Q-47'/'sphere'/'core.py';fa=f.with_name('thermo_adapter.py')
sp=module('q47_sphere_guard_gauge_audit',f);p=sp.Parameters(Tmin=155.,Tmax=310.);pg=replace(p,href=2312345.67)
m=sp.Mesh(2);x=m.xyz[:,0];y=m.xyz[:,1]
s=2200*(1+.003*x);T=285.+.15*y;w=s*(.10+.01*x)
v=thermo.sat_v(T,s,w,p,'liquid')*.998;v[x>0]=w[x>0];l=w-v;u=12*np.cross([0.,0.,1.],m.xyz)
q=sp.state(s,T,w,v,l,m,p,u);qg=q.copy();qg[:,4]+=pg.href*w
class Stable:
 def __getattr__(self,n):
    if n in ('quantities','phase','entropy_area','entropy_pressure','bound','partial_pressure'):return lambda *a,**kw:getattr(sp,n)(*a,kind='liquid',**kw)
    return getattr(sp,n)
 def Reconstruction(self,m,high=True,kind='auto'):return sp.Reconstruction(m,high,'liquid')
def report(a,b):
    b0=b.copy();b0[:,4]-=pg.href*b0[:,5];D=abs(a-b0);err=D/np.maximum(1.,abs(a));ix=np.unravel_index(err.argmax(),a.shape)
    aa=sp.quantities(a,p,kind='liquid');bb=sp.quantities(b,pg,kind='liquid')
    return dict(max_component_relative=float(err[ix]),argmax=list(map(int,ix)),values=[float(a[ix]),float(b0[ix])],
                max_T_K=float(np.max(abs(aa[2]-bb[2]))),max_wind_m_s=float(np.max(np.linalg.norm(aa[1]-bb[1],axis=1))),
                max_water_kg_m2=float(D[:,5].max()),max_vapour_kg_m2=float(D[:,6].max()),max_liquid_kg_m2=float(D[:,7].max()),
                max_density_kg_m2=float(D[:,0].max()),max_energy_J_m2=float(D[:,4].max()))
records=[]
for hi in (False,True):
 a=[];b=[];mod=Stable()
 r,st=run(q,m,p,mod,600.,active=False,high=hi,kind='liquid',dtmax=100.,liquid_reduced=True,on_step=lambda **kw:a.append({k:kw[k].copy() for k in ('old','stage1','stage2','final')}))
 rg,sg=run(qg,m,pg,mod,600.,active=False,high=hi,kind='liquid',dtmax=100.,liquid_reduced=True,on_step=lambda **kw:b.append({k:kw[k].copy() for k in ('old','stage1','stage2','final')}))
 records.append(dict(high=hi,initial=report(q,qg),final=report(r,rg),stages=[{k:report(a[i][k],b[i][k]) for k in a[i]} for i in range(len(a))]))
print(json.dumps(dict(core_sha=hashlib.sha256(f.read_bytes()).hexdigest(),adapter_sha=hashlib.sha256(fa.read_bytes()).hexdigest(),records=records),indent=2))
