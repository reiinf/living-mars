"""Prove passive phase diagnostics do not perturb dry core arrays or outputs."""
from run import core
from shared import Ledger,partition
import numpy as np,json
m=core.Mesh(2);p=core.Parameters();x=m.xyz;z=np.zeros(m.n);s=636/p.g*(1+.025*x[:,1]);T=210+5*x[:,1];q=core.state(s,T,m,p);initial=q.copy()
qref,ref=core.run(q,z,m,p,7200)
rows=[]
for w in (np.zeros(m.n),np.full(m.n,0.008),0.0005*np.exp(-30*(1-x[:,0]))):
    led=Ledger(s*m.area,w)
    qnew,stats=core.run(q,z,m,p,7200,on_step=led.callback)
    sigma,_,temperature,_=core.vars(qnew,p);mass=sigma*m.area
    v,i=partition(led.ext[0]/mass,temperature,p.g*sigma)
    assert np.array_equal(q,initial) and np.array_equal(qref,qnew) and stats==ref
    rows.append(dict(water_kg=float(led.ext[0].sum()),ice_kg=float(i@mass),dry_state_bitwise_equal=True,dry_output_metrics_equal=True,maximum_water_error=led.stats['inventory_error']))
print(json.dumps(rows,indent=2))
