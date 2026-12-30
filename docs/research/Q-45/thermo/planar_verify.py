import json,numpy as np
from dataclasses import replace
from types import SimpleNamespace
import thermo as t
from planar import *
p=t.Parameters();rng=np.random.default_rng(45144);N=1000
def single():
    d=L(10**rng.uniform(-1,3));v=L(10**rng.uniform(-9,0));i=L(rng.choice([0,10**rng.uniform(-4,0)]));s=d+v+i
    T=L(rng.uniform(157,242));u=np.array(rng.normal(0,20,3),dtype=L)
    h=d*t.phase_enthalpy(T,'dry',p)+v*t.phase_enthalpy(T,'vapour',p)+i*t.phase_enthalpy(T,'ice',p)
    return np.r_[s,s*u,h+s*np.dot(u,u)/2,v+i,v]
err=0.;mindiss=1e20;cons=0.;gauge=0.;jensen=1e20;count=0
for k in range(N):
    a,b=single(),single();n=np.array(rng.normal(size=3),dtype=L);n/=np.sqrt(n@n)
    f=flux(a,b,p,n);dw=gradient(a,p)-gradient(b,p);df=potential(b,p,n)-potential(a,p,n)
    scale=max(L(1),abs(dw@f),abs(df),np.sum(abs(dw*f)))
    err=max(err,float(abs(dw@f-df)/scale));mindiss=min(mindiss,float(dw@(b-a)))
    x=flux(a,a,p,n);s,u,T,PI,w,v,d,i,C,R=(z[0] for z in t.quantities(a[None,:],p));un=u@n
    phys=a*un;phys[1:4]+=PI*n;phys[4]+=PI*un
    cons=max(cons,float(np.max(abs(x-phys)/np.maximum(1,abs(phys)))))
    pg=replace(p,href=2312345.67);ag=a.copy();bg=b.copy();ag[4]+=pg.href*ag[5];bg[4]+=pg.href*bg[5]
    fg=flux(ag,bg,pg,n);fg[4]-=pg.href*fg[5];gauge=max(gauge,float(np.max(abs(fg-f)/np.maximum(1,abs(f)))))
    z=L(rng.uniform(.001,.999));c=z*a+(1-z)*b
    try:sc=t.entropy_area(c[None,:],p)[0]
    except ValueError:continue # upper T domain not convex
    gap=sc-z*t.entropy_area(a[None,:],p)[0]-(1-z)*t.entropy_area(b[None,:],p)[0]
    jensen=min(jensen,float(gap));count+=1
assert err<1e-10 and mindiss>=0 and cons<1e-10 and gauge<1e-10 and jensen>=-1e-10
print(json.dumps(dict(cases=N,max_entropy_pair_relative=err,min_convexity_dissipation=mindiss,max_consistent_flux_relative=cons,max_gauge_relative=gauge,valid_jensen_samples=count,min_jensen_J_m2K=jensen),indent=2))
