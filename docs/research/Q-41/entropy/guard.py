"""Final finite parameter guard and exact numerical comparison to source snapshot."""
import entropy_core as new
import entropy_core_pre_guard as old
from dataclasses import replace
import numpy as np,json
m=new.Mesh(1);p=new.Parameters();z=np.zeros(m.n);q=new.equilibrium(m,p,20,210)
invalid=[]
for k,v in [('cp',float('nan')),('R',float('inf')),('g',0.),('rotation',float('nan')),
            ('drag',float('nan')),('drag',-1.),('cfl',float('inf')),('cfl',.5)]:
    try:new.run(q,z,m,replace(p,**{k:v}),0.)
    except ValueError as e:invalid.append(dict(field=k,value=str(v),error=str(e)))
    else:raise AssertionError('bad config accepted')
for zbad in [np.ones(m.n)*float('nan'),m.xyz[:,0]]:
    try:new.run(q,zbad,m,p,0.)
    except ValueError as e:invalid.append(dict(field='z',value='nonfinite/nonflat',error=str(e)))
    else:raise AssertionError('bad geometry accepted')
# Deliberately nonstationary plus stationary, same valid numerical path.
rng=np.random.default_rng(42);s,u,T,_=new.vars(q,p,z)
qq=new.state(s*np.exp(rng.uniform(-.05,.05,m.n)),T+rng.uniform(-2,2,m.n),m,p,u)
rows=[]
for high in (False,True):
    for case,initial in [('steady',q),('perturbed',qq)]:
        a,ka=new.run(initial,z,m,p,3600,high_order=high)
        b,kb=old.run(initial,z,m,p,3600,high_order=high)
        assert np.array_equal(a,b) and ka==kb
        rows.append(dict(high_order=high,case=case,bitwise_equal=True,stats_equal=True,steps=ka['steps']))
print(json.dumps(dict(invalid=invalid,valid_repeats=rows),indent=2))
