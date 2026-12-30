"""Coordinator actual held-out warm all-vapour terrain and finite perturbation."""
from test import *
import numpy as np,json
m,z,dry,zm,ds,h=setup(2)
q=hydro(m,z,.002,285.)
out={}
for name,initial,seconds in [('heldout_rest',q,3600.),('heldout_perturbed',perturb(q,m,-.004),1800.)]:
 r,o=runner(name,initial,m,p,z,seconds)
 assert abs(o['initial']['dry_kg']/M-1)<1e-14 and abs(o['final']['dry_kg']/M-1)<1e-14
 assert o['ledger']['entropy_checked_steps']==o['ledger']['steps']
 assert o['ledger']['entropy_step_min']>=-2e-12
 if name=='heldout_rest':assert o['final']['rms_wind']<1e-10
 else:assert o['final']['rms_wind']>1e-4
 out[name]=o
# Unsupported NaN dtmax rejected rather than ignored.
try:run(q,z,m,p,10.,dtmax=np.nan);raise AssertionError('NaN accepted')
except ValueError:pass
print(json.dumps(out,indent=2,allow_nan=False))
