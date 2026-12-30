"""Deterministic stress of donor-CFL on accepted dry dynamics, no winds prescribed."""
from run import core
from shared import Ledger
import numpy as np,json
m=core.Mesh(2);p=core.Parameters(cfl=.45);rng=np.random.default_rng(53507);x=m.xyz;z=np.zeros(m.n)
rows=[]
for j in range(24):
    s=636/p.g*np.exp(rng.uniform(-1,1,m.n));T=rng.uniform(180,240,m.n);q=core.state(s,T,m,p);led=Ledger(s*m.area,.001*rng.random(m.n));qn,stats=core.run(q,z,m,p,3600,on_step=led.callback)
    rows.append(dict(case=j,steps=led.steps,donor1=led.stats['stage1_donor_fraction'],donor2=led.stats['stage2_donor_fraction'],water_error=led.stats['inventory_error'],uniform_error=led.stats['uniform_error'],peak_speed=stats['peak_speed']))
print(json.dumps(rows,indent=2))
