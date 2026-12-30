"""Actual Q49 low anchor + deliberately adverse finite edge-flux corrections."""
import numpy as np,json
from dataclasses import replace
from limiter import *
rng=np.random.default_rng(5401);p=replace(q49.Parameters(),Tmin=155.,Tmax=310.)
rows=[]
for lev in (1,2):
 m=q49.Mesh(lev);x=m.xyz[:,0];y=m.xyz[:,1]
 for case in ('dry','empty_water_front','cold_all_ice','warm_zero_liquid','sharp_cross_triple','triple'):
    if case=='dry':s=170*(1+.01*x);T=228+.1*y;w=np.zeros(m.n)
    elif case=='cold_all_ice':s=170*(1+.01*x);T=188+.1*y;w=s*.0002
    else:s=2000*(1+.005*x);T=np.where(x<0,265.,285.)+.1*y;w=.12*s
    if case=='warm_zero_liquid':T=285+.1*y
    if case=='empty_water_front':w[y<0]=0
    if case=='triple':T=np.zeros(m.n)+th.TM
    v=np.empty_like(s);l=np.zeros_like(s)
    for k,mk in [('ice',T<=th.TM),('liquid',T>th.TM)]:
        v[mk]=th.sat_v(T[mk],s[mk],w[mk],p,k)
        if k=='liquid':l[mk]=w[mk]-v[mk]
    if case=='cold_all_ice':v*=0
    if case=='warm_zero_liquid':v[x>0]=w[x>0];l=w-v
    if case=='triple':l=(w-v)*(.5+.4*x)
    u=12*np.cross([0.,0.,1.],m.xyz)
    q=q49.phase(q49.state(s,T,w,v,l,m,p,u),p)
    dt=min(100.,q49.bound(q,m,p)*.8)
    old,anchor,F=low_anchor(q,m,p,dt);lowsp=F[:,[5,3,6,7]]
    for stress in ('mass_and_energy','energy_only','momentum_only','mixed_extreme'):
        n=len(m.l);scale=np.minimum(m.area[m.l],m.area[m.r])/dt;sbar=.5*(s[m.l]+s[m.r]);df=np.zeros((n,7))
        if stress in ('mass_and_energy','mixed_extreme'):
            # deliberately request outflow from exact zero species and extreme
            # positive/negative finite edge corrections; NOT a physical flux.
            sp=.5*(old[m.l,:4]+old[m.r,:4]);ref=np.maximum(sp,.005*sbar[:,None])
            df[:,:4]=rng.uniform(-1,1,(n,4))*ref*scale[:,None]*(8. if stress=='mixed_extreme' else .2)
        if stress in ('mass_and_energy','energy_only','mixed_extreme'):
            df[:,6]=rng.uniform(-1,1,n)*scale*sbar*1.e6*(4. if stress=='mixed_extreme' else 1.)
        if stress in ('momentum_only','mixed_extreme'):
            df[:,4]=rng.uniform(-1,1,n)*scale*sbar*m.radius*1500.
            df[:,5]=rng.uniform(-1,1,n)*scale*sbar*1500.
        z,theta,info=limit(old,anchor,lowsp,df,m,p,dt,max_local_rounds=0 if stress=='energy_only' and case=='sharp_cross_triple' else (4 if stress=='mixed_extreme' else 24))
        raw=decode(z,m,p);r=q49.phase(raw,p);rr=q49.quantities(r,p)
        # Exact conservation from correction only (low anchor already accepted).
        assert np.min(z[:,:4])>=0 and np.array_equal(r[:,:6],raw[:,:6]) and np.all(bracket_valid(z,m,p))
        # Algebraic gauge lift doesn't modify actual z, only output energy;
        # very large offsets can lose thermal precision when stored in binary64.
        gauges=[]
        for href in (2312345.67,-2312345.67,1e8,-1e8):
            pg=replace(p,href=href);g=encode(decode(z,m,pg),m,pg)
            gauges.append(dict(href=href,max_canonical_energy_abs=float(np.max(abs(g[:,6]-z[:,6]))),max_canonical_energy_rel=float(np.max(abs(g[:,6]-z[:,6])/np.maximum(1,abs(z[:,6]))))))
        rows.append(dict(cells=m.n,case=case,stress=stress,dt=dt,stats=info,gauge_representation=gauges,
            final_T=[float(rr[2].min()),float(rr[2].max())]))
assert any(x['stats']['fallback_rounds']>0 for x in rows)
print(json.dumps(rows,indent=2))
