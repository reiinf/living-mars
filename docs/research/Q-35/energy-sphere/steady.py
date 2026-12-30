"""Steady gradient wind oracle for the energy solver; not tuned."""
from model import *
import json
p=Parameters(); rows=[];U=20.
for level in [1,2,3]:
 m=Mesh(level);x=m.xyz[:,2];A=(U*U+2*p.rotation*m.radius*U)/(2*p.R*210)
 s=np.exp(-A*x*x);s*=636/p.g*m.area.sum()/np.sum(s*m.area)
 v=U*np.cross(np.array([0.,0.,1.]),m.xyz)
 q=state(s,210,m,p,v);r,l=run(q,m,p,88775)
 ss,u,T,_=vars(r,p)
 def J(q):
  s,u,_,_=vars(q,p)
  return float(m.area@(s*(m.radius*np.cross(m.xyz,u)[:,2]+p.rotation*m.radius**2*(1-x*x))))
 rows.append(dict(cells=m.n,rms_wind_drift=float(np.sqrt(m.area@np.sum((u-v)**2,axis=1)/m.area.sum())),rms_T_drift=float(np.sqrt(m.area@((T-210)**2)/m.area.sum())),axial_J_relative=(J(r)-J(q))/J(q),**l))
print(json.dumps(rows,indent=2))
