from run import *
from dataclasses import replace
rows=[]
for l in (2,3):
 m=Mesh(l,R); z=np.zeros(m.n);q=state(S*np.exp(-a*m.xyz[:,2]**2)/zmean,U*np.cross([0,0,1],m.xyz))
 for shear in (False,True):
  pp=replace(p,shear_aware=shear);out,info=original_run(q,z,m,pp,3*SOL)
  rows.append(dict(cells=m.n,shear_aware=shear,seconds=3*SOL,**metrics(q,out,m,z,pp),steps=info['steps']))
print(json.dumps(rows,indent=2))
