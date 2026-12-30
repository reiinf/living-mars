import numpy as np,json
from shared import advect,phase,qsat,CP,LS
from scipy.optimize import brentq
rng=np.random.default_rng(42)
mx=0.; mm=0.; un=0.; ph=0.; wrong=False; cfl=False
for _ in range(150):
    n=int(rng.integers(3,80)); edges=3*n
    l=rng.integers(0,n,edges);r=(l+rng.integers(1,n,edges))%n
    m=np.exp(rng.uniform(0,20,n));f=rng.normal(size=edges)
    donor=np.where(f>=0,l,r)
    out=np.bincount(donor,weights=abs(f),minlength=n)
    dt=.8*np.min(m/np.maximum(out,1e-99))
    tr=np.stack([m*rng.uniform(0,1,n),m*.33,m*rng.uniform(150000,160000,n)])
    new=m.copy(); oracle=tr.copy()
    for k,i,j in zip(f,l,r):
        a,b=(i,j) if k>=0 else (j,i)
        v=abs(k)*dt
        new[a]-=v;new[b]+=v
        # independent extensive ledger subtract then add, same donor concentration at t0
        transfer=v*tr[:,a]/m[a]
        oracle[:,a]-=transfer;oracle[:,b]+=transfer
    rez=advect(m,new,f,dt,l,r,tr)
    mx=max(mx,float(np.max(abs(rez-oracle)/np.maximum(1,abs(oracle)))))
    mm=max(mm,float(np.max(abs(rez.sum(axis=1)-tr.sum(axis=1))/tr.sum(axis=1))))
    un=max(un,float(np.max(abs(rez[1]/new-.33))))
    assert np.min(rez)>=0
try: advect([1.,1.],[1.,1.],[.2],1,[0],[1],[[1.,0.]])
except ValueError:wrong=True
try: advect([1.,3.],[1.,3.],[2.,2.],1,[0,1],[1,0],[[1.,0.]])
except ValueError:cfl=True
for _ in range(150):
    T=rng.uniform(175,235);p=rng.uniform(600,15000);w=rng.uniform(0,.001);h=CP*T+LS*min(w,qsat(T,p))
    t,v,i=phase(w,h,p)
    oracle=brentq(lambda z: CP*z+LS*min(w,qsat(z,p))-h,(h-LS*w)/CP-1e-8,h/CP+1e-8,xtol=1e-11)
    ph=max(ph,abs(t-oracle))
    assert abs(w-v-i)<1e-14 and abs(h-CP*t-LS*v)<1e-8
assert mx<2e-10 and mm<1e-14 and un<1e-12 and ph<1e-8 and wrong and cfl
print(json.dumps(dict(random_graphs=150,max_face_oracle_relative=mx,max_total_relative=mm,max_uniform_error=un,phase_controls=150,max_phase_K=ph,reject_mass_flux_mismatch=wrong,reject_excessive_outflow=cfl),indent=2))
