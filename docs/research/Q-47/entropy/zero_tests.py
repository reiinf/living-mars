"""Actual periodic nonlinear LLF tests with zero species, temporal entropy guard."""
import json,numpy as np
from dataclasses import replace
from guard import run,domain,GuardExhausted,UnsupportedDomain,components
import planar_zero as pz
p=pz.Parameters(rotation=0.);records=[]
for n in (80,320):
    m=pz.Mesh(n,dx=20000000/n)
    x=np.arange(n)*2*np.pi/n;s=170*(1+.02*np.sin(x));T=210+.1*np.cos(x);u=np.zeros((n,3));u[:,0]=16.
    for case in ('dry','all_vapour','mixed_vapour_zero','mixed_ice_zero','all_ice_then_phase','near_zero_vapour'):
        w=.01*(1+.5*np.cos(x));v=w.copy();active=False
        if case=='dry':w*=0;v*=0
        elif case=='mixed_vapour_zero':v[np.cos(x)<0]=0;w[np.sin(x)<-.6]=0;v[w==0]=0
        elif case=='mixed_ice_zero':v[np.cos(x)<0]*=.4
        elif case=='all_ice_then_phase':v*=0;active=True
        elif case=='near_zero_vapour':v[np.cos(x)<0]=1e-20
        q=pz.state(s,T,w,v,m,p,u);rec=dict(case=case,n=n,initial=domain(q))
        try:
            r,st=run(q,m,p,pz,3600.,high=False,active=active,dtmax=100.)
            rec.update(status='pass',ledger=st,final_minima=components(r).min(axis=0).tolist())
        except (UnsupportedDomain,GuardExhausted,ValueError) as e:rec.update(status='fail closed',reason=str(e))
        records.append(rec)
# Larger 1-sol frozen zero fronts check and active warm-free case.
m=pz.Mesh(320,dx=20000000/320);x=np.arange(m.n)*2*np.pi/m.n;s=170*(1+.01*np.sin(x));T=210.+.01*x;u=np.zeros((m.n,3));u[:,0]=12.
w=.01*(1+.5*np.cos(x));v=w.copy();v[np.cos(x)<0]=0;w[np.sin(x)<-.6]=0;v[w==0]=0
q=pz.state(s,T,w,v,m,p,u)
for act in (False,True):
    try:
        r,st=run(q,m,p,pz,88775.,active=act,high=False)
        records.append(dict(case='sol_mixed_exact_zero',active=act,n=m.n,status='pass',ledger=st,final_minima=components(r).min(axis=0).tolist()))
    except (UnsupportedDomain,GuardExhausted,ValueError) as e:records.append(dict(case='sol_mixed_exact_zero',active=act,n=m.n,status='fail closed',reason=str(e)))
print(json.dumps(records,indent=2))
