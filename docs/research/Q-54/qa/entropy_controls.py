"""Actual Q54 frozen entropy negative control: no artificial global proof."""
import numpy as np,json,hashlib
from dataclasses import replace
from limiter import *
f=ROOT/'Q-54'/'sphere'/'core.py';source=hashlib.sha256(f.read_bytes()).hexdigest();sp=module('q54_entropy_actual',f)
p=sp.Parameters(Tmin=155.,Tmax=310.);pc=replace(p,Tmax=250.);m=sp.Mesh(3);fw=.0002;U=20.;T=210.
re=p.R*(1-fw)+p.Rv*fw;A=(.5*U*U+p.rotation*m.radius*U)/(re*T)
x,y,z=m.xyz.T;s=170*np.exp(A*(1-z*z))*(1+.01*x);u=U*np.cross([0,0,1.],m.xyz)
q=sp.state(s,T,s*fw,s*fw,0,m,p,u);aa=np.asarray(m.area,np.longdouble);M=np.sum(aa*np.asarray(q[:,0],np.longdouble))
def ent(a):return th.entropy_area(np.asarray(a[:,:7],np.longdouble),pc)
def delta(a,b):return float(np.sum(aa*(ent(b)-ent(a)))/M)
rows=[]
for hi in (False,True):
 for cap in (np.inf,30.):
    gains=[]
    r,info=sp.run(q,m,p,3600.,high=hi,active=False,dtmax=cap,on_flux=lambda **r:gains.append(delta(r['old'],r['final'])))
    rows.append(dict(high=hi,dtcap=None if np.isinf(cap) else cap,entropy_change_J_kgK=delta(q,r),min_step_J_kgK=min(gains),negative_steps=sum(x<0 for x in gains),sum_step_delta=float(np.sum(gains)),ledger=info))
assert source==hashlib.sha256(f.read_bytes()).hexdigest()
print(json.dumps(dict(core_sha=source,records=rows),indent=2))
