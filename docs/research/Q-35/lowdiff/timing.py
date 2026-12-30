"""Noncanonical local wall time, includes solver setup; not phone performance."""
from run import *
for l in (2,3):
 m=Mesh(l,R); z=np.zeros(m.n);q=state(S*np.exp(-a*m.xyz[:,2]**2)/zmean,U*np.cross([0,0,1],m.xyz))
 for name,fn in [('Q33',original_run),('MUSCL',run)]:
  st=time.perf_counter();fn(q,z,m,p,SOL);print(m.n,name,time.perf_counter()-st,flush=True)
