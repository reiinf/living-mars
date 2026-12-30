import json
from model import *
m=Mesh(3);p=Parameters();s=636/p.g;x=m.xyz[:,0]
rest=state(s,210,m,p)
out={}
for name,T,heat,work in [
 ('rest',210,None,True),('warm_dipole',210*(1+.03*x),None,True),
 ('cold_reversed',210*(1-.03*x),None,True),('without_pressure_work',210*(1+.03*x),None,False),
 ('heated',210,lambda t:10+40*x,True)]:
 q,l=run(state(s,T,m,p),m,p,1800,heat=heat,work=work)
 ss,u,T,P=vars(q,p)
 grad=np.array([1.,0,0])-x[:,None]*m.xyz
 out[name]=dict(**l,maxT=float(T.max()),max_pressure_pa=float((ss*p.g).max()),min_pressure_pa=float((ss*p.g).min()),wind_gradient_projection=float(np.sum(m.area*np.sum(u*grad,axis=1))/np.sum(m.area*np.sum(grad*grad,axis=1))))
print(json.dumps(out,indent=2))
