"""Independent scalar face oracle: both stages, stage-specific donor directions."""
import json,numpy as np
from shared import rk2,partition
rng=np.random.default_rng(51511)
err=0.;unif=0.;conserve=0.;stage_err=0.;reverse=0
for _ in range(500):
    n=int(rng.integers(3,60));l=np.arange(n);r=(l+1)%n
    mass=rng.uniform(1,10,n);x=np.stack([rng.uniform(0,0.01,n),np.ones(n)*.37,np.zeros(n)])*mass[None,:]
    dt=rng.uniform(.05,2.)
    def oracle(m,x,F):
        mn=m.copy();xn=x.copy()
        for a,b,f in zip(l,r,F):
            donor,rec=(a,b) if f>=0 else (b,a)
            transfer=abs(f)*dt
            mn[donor]-=transfer;mn[rec]+=transfer
            delta=x[:,donor]*transfer/m[donor]
            xn[:,donor]-=delta;xn[:,rec]+=delta
        return mn,xn
    F=rng.uniform(-.2,.2,n)*np.minimum(mass[l],mass[r])/dt
    mid,mid_x=oracle(mass,x,F)
    F2=rng.uniform(-.2,.2,n)*np.minimum(mid[l],mid[r])/dt
    reverse+=np.count_nonzero(F*F2<0)
    m2,x2=oracle(mid,mid_x,F2);mf=(mass+m2)/2.;xf=(x+x2)/2.
    got,g1,g2,s=rk2(mass,mid,mf,F,F2,dt,l,r,x)
    err=max(err,float(np.max(abs(xf-got))));stage_err=max(stage_err,float(np.max(abs(mid_x-g1))),float(np.max(abs(x2-g2))))
    unif=max(unif,float(np.max(abs(got[1]/mf-.37))))
    conserve=max(conserve,float(np.max(abs(got.sum(axis=1)-x.sum(axis=1)))))
    assert np.min(got)>=0 and not got[2].any()
    assert np.max(abs(got-xf))<1e-13
assert stage_err<1e-13 and conserve<1e-12 and unif<1e-13
rejected=[]
for which in ('first','second','cfl','domain'):
    try:
        if which=='domain':partition([.001],[270],[636.]);continue
        mm1=mid.copy();mmf=mf.copy();ff=F.copy()
        if which=='first':mm1[0]+=1
        if which=='second':mmf[0]+=1
        if which=='cfl':ff[0]+=1000
        rk2(mass,mm1,mmf,ff,F2,dt,l,r,x)
    except ValueError:rejected.append(which)
assert len(rejected)==4
v,i=partition(np.array([0.,.001,.001]),np.array([210.,190.,240.]),np.full(3,636.))
assert v[0]==i[0]==0 and i[1]>0 and i[2]==0 and np.all(v+i==[0.,.001,.001])
print(json.dumps(dict(cases=500,reversed_face_rates=int(reverse),max_final_oracle_abs=err,max_stage_oracle_abs=stage_err,max_uniform_ratio_abs=unif,max_inventory_abs=conserve,rejected=rejected,phase_vapor=v.tolist(),phase_ice=i.tolist()),indent=2))
