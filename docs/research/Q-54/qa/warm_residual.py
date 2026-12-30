"""Clarify exact dependent-I roundoff vs actual physical ice flux warm frozen."""
from limiter import *
from dataclasses import replace
import numpy as np,json,hashlib
f=ROOT/'Q-54'/'sphere'/'core.py';source=hashlib.sha256(f.read_bytes()).hexdigest();sp=module('q54_warm_residual_actual',f);p=sp.Parameters(Tmin=155.,Tmax=310.)
rows=[]
for lev in (1,2):
 m=sp.Mesh(lev);x=m.xyz[:,0];y=m.xyz[:,1];s=2200*(1+.003*x);T=285+.15*y;w=s*(.10+.01*x)
 v=th.sat_v(T,s,w,p,'liquid');v[x>0]=w[x>0];l=w-v;u=12*np.cross([0,0,1.],m.xyz)
 q=sp.state(s,T,w,v,l,m,p,u);z=dict(n=m.n,count=0,raw_residual_min=0.,raw_residual_max=0.,max_physical_ice=0.,max_abs_ice_flux=0.,min_independent_physical_ice=1e99,negative_independent_physical_ice_count=0)
 def cb(**r):
    old,raw,F,dt=r['old'],r['raw'],r['flux'],r['dt']
    Iraw=(raw[:,5]-raw[:,6])-raw[:,7];z['raw_residual_min']=min(z['raw_residual_min'],float(Iraw.min()));z['raw_residual_max']=max(z['raw_residual_max'],float(Iraw.max()))
    I=sp.quantities(old,p)[7];z['max_physical_ice']=max(z['max_physical_ice'],float(I.max()))
    z['max_abs_ice_flux']=max(z['max_abs_ice_flux'],float(np.max(abs(F[:,6]))))
    dd=I+dt*scatter(m.l,m.r,F[:,6,None],m.n)[:,0]/m.area
    z['min_independent_physical_ice']=min(z['min_independent_physical_ice'],float(dd.min()));z['negative_independent_physical_ice_count']+=int((dd<0).sum());z['count']+=1
 r,l=sp.run(q,m,p,600.,high=True,active=False,dtmax=100.,on_flux=cb);rows.append(z)
assert source==hashlib.sha256(f.read_bytes()).hexdigest()
print(json.dumps(dict(core_sha=source,records=rows),indent=2))
