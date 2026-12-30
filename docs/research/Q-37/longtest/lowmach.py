"""Exploratory Q35 flux ablation: reduce acoustic normal momentum diffusion,
leave mass/pressure flux unchanged. Not production scheme, no shock guarantee."""
from baselines import *
import inspect,textwrap
src=textwrap.dedent(inspect.getsource(Reconstruction.calc))
old='diff=lam[:,None]*normal+np.maximum(abs(un),abs(vn))[:,None]*(jump-normal)'
new='diff=(np.maximum(abs(un),abs(vn))+alpha*np.sqrt(p.cs2))[:,None]*normal+np.maximum(abs(un),abs(vn))[:,None]*(jump-normal)'
assert src.count(old)==1
for alpha in [float(sys.argv[1])]:
 d=dict(np=np,transport=transport,alpha=alpha)
 exec(src.replace(old,new),d)
 calc=d['calc']
 m=Mesh(2,R);z=np.zeros(m.n);q0=state(S*np.exp(-a*m.xyz[:,2]**2)/zmean,U*np.cross([0,0,1],m.xyz))
 rec=Reconstruction(m);q=q0.copy();E0=available(q0,m,z,p);t=0.;start=time.monotonic();steps=0
 for day in range(1,21):
  while t<day*SOL:
   dt=min(dt_bound(q,m,p)*.8,day*SOL-t)
   x=rotate(q,m,p,dt/2);y=x+dt*calc(rec,x,z,p,True)
   out=.5*(x+y+dt*calc(rec,y,z,p,True))
   if not np.isfinite(out).all() or min(out[:,0])<=0:raise ValueError('bad state')
   q=rotate(out,m,p,dt/2);t+=dt;steps+=1
  if day in {1,3,5,10,20}:
   print(json.dumps(dict(alpha=alpha,cells=m.n,sols=day,steps=steps,elapsed_s=time.monotonic()-start,available_change=available(q,m,z,p)/E0-1,**metrics(q0,q,m,z,p))),flush=True)
