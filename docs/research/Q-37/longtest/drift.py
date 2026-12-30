"""Reversible one-at-a-time ablations of Q35 (not a proposed release)."""
from baselines import *
from dataclasses import replace
def run_ablation(l,days,mode):
 m=Mesh(l,R);z=np.zeros(m.n);q0=state(S*np.exp(-a*m.xyz[:,2]**2)/zmean,U*np.cross([0,0,1],m.xyz))
 rec=Reconstruction(m);q=q0.copy();E0=available(q0,m,z,p);t=0.;start=time.monotonic();steps=0
 pp=replace(p,cfl=p.cfl/2) if mode=='half_dt' else p
 for day in range(1,days+1):
  while t<day*SOL:
   dt=min(dt_bound(q,m,pp)*.8,day*SOL-t)
   def rhs(x):
    y=rec.calc(x,z,pp,mode!='unlimited')
    if mode=='unsplit':y[:,1:]-=2*p.rotation*m.xyz[:,2,None]*np.cross(m.xyz,x[:,1:])
    return y
   x=q.copy() if mode=='unsplit' else rotate(q,m,pp,dt/2)
   y=x+dt*rhs(x);out=.5*(x+y+dt*rhs(y))
   if not np.isfinite(out).all() or min(out[:,0])<=0:raise ValueError('bad state')
   q=out if mode=='unsplit' else rotate(out,m,pp,dt/2)
   t+=dt;steps+=1
  if day in {1,3,5,10,20,30,days}:
   row=dict(mode=mode,cells=m.n,sols=day,steps=steps,elapsed_s=time.monotonic()-start,available_change=available(q,m,z,p)/E0-1,**metrics(q0,q,m,z,p))
   print(json.dumps(row),flush=True)
if __name__=='__main__':run_ablation(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
