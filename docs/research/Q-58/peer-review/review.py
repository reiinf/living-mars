"""Small independent Q58 audit (no heavy actual replay)."""
import math,json,sys,hashlib,copy
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parents[1];sys.path.insert(0,str(P));import model as m
q=m.q48;n=0;worst={}
def check(a,k):
 global n
 n+=1
 if not a:raise AssertionError(k)
def eq(x,y,t,k):
 err=float(np.max(np.abs(np.asarray(x)-np.asarray(y))));worst[k]=max(worst.get(k,0),err);check(err<=t,(k,err,t))
def reject(f,k):
 try:f();ok=False
 except (ValueError,TypeError):ok=True
 check(ok,k)
rng=np.random.default_rng(582)
for j in range(250):
 Z=rng.uniform(-2,2,2);A=np.exp(rng.uniform(-1,8,2));v=rng.uniform(0,5,2)*A;dt=10**float(rng.uniform(-2,2));dx=10.;dy=7.;p=q.Friction()
 g=q.Grid(Z[None,:],A[None,:],dx,dy);solver=m.Solver(g,v)
 z=g.z;H=z+v/A;s,t=(0,1) if H[0]>=H[1] else (1,0);d=H[s]-H[t];h=H[s]-max(z[s],z[t]);cap=min(v[s],max(0.,h*A[s]),d/(1/A[s]+1/A[t]))
 if cap<=0:expected=0.
 else:
  def flow(x):
   over=max(0.,h-x/A[s]);head=max(0.,d-x*(1/A[s]+1/A[t]))
   if over==0 or head==0:return 0.
   alpha=3*p.nu/over;beta=p.g*over*head/dx;gamma=p.g*p.n**2/over**(1/3)
   u=2*beta/(alpha+math.sqrt(alpha**2+4*gamma*beta))
   return dt*dy*over*u
  expected=brentq(lambda x:x-flow(x),0,cap,xtol=1e-12)
 w=v.copy();stats=solver.step(w,dt,0)
 eq(v[s]-w[s],expected,1e-8*max(1.,expected),'Brent pair root')
 eq(w.sum(),v.sum(),max(1e-10,1e-14*v.sum()),'pair stock')
 eq(w[t]-v[t],v[s]-w[s],max(1e-10,1e-14*v.sum()),'paired debit credit')
 E=lambda v:float(np.sum(z*v+.5*v*v/A))
 eq(E(v)-E(w),stats[0],max(1e-8,1e-12*abs(E(v))),'PE dissipation')
 check(np.all(w>=0) and stats[0]>=-1e-10,'positive/dissipation')
 gr=q.Grid(Z[::-1][None,:],A[::-1][None,:],dx,dy);sr=m.Solver(gr,v[::-1]);wr=v[::-1].copy();sr.step(wr,dt,0)
 eq(wr[::-1],w,1e-10*max(1.,v.max()),'mirror')
# Closed invalid contact and adaptive floor alert.
g=q.Grid.rectangular(np.array([[0.,2.,0.],[1.,0.,1.]]),10.,10.,np.array([[True,False,True],[True,False,True]]))
v=np.array([[20.,0.,0.],[0.,0.,0.]])
S=m.Solver(g,v);r=S.run(60.,5.,min_dt=1.);check(r['final'][:,2].sum()==0,'no void barrier transfer')
# malformed high-head and length guard without native unsafe calls
for vv in [np.zeros(1),np.zeros(6,dtype=np.float32),np.full(6,np.nan),np.full(6,-1.),np.arange(12,dtype=float)[::2],np.array([1000.,0,0,0,0,0])]:
 reject(lambda vv=vv:S.step(vv,1.,0),'step guard')
ro=S.v.copy();ro.flags.writeable=False;reject(lambda:S.step(ro,1,0),'readonly guard')
for dt,par in [(math.nan,0),(0,0),(1,-1),(1,.5)]:
 reject(lambda:S.step(S.v.copy(),dt,par),'time parity guard')
for kw in [dict(duration=math.nan),dict(dt=0),dict(tol=0),dict(min_dt=5,dt=2),dict(record=0),dict(mask=np.zeros(1))]:
 reject(lambda kw=kw:S.run(**kw),'run guard')
g0=q.Grid.rectangular(np.array([[0.,0.,0.],[0.,0.,0.]]),10.,10.);v0=np.array([[100.,0.,0.],[0.,0.,0.]])
for bad in ['bounds','negative area','diagonal','duplicate','nonfinite distance','shape']:
 gg=copy.deepcopy(g0)
 if bad=='negative area':gg.area[0]=-1
 else:
  a,b,d,w=[x.copy() for x in gg.colors[0]]
  if bad=='bounds':b[0]=10000
  elif bad=='diagonal':b[0]=4
  elif bad=='duplicate':a[1]=a[0];b[1]=b[0]
  elif bad=='nonfinite distance':d[0]=math.nan
  elif bad=='shape':d=d[:1]
  gg.colors[0]=(a,b,d,w)
 reject(lambda gg=gg:m.Solver(gg,v0),'malformed grid')
S=m.Solver(g0,v0)
a=S.run(20.,10.,adaptive=True,tol=1e-12,min_dt=5.,record=1)
check(a['floor_exceeded']>0 and a['max_accepted_error']>1e-12,'floor exceed recorded')
eq(a['final'].sum(),v0.sum(),1e-10,'adaptive stock')
check(a['rows'][-1]['time_s']==20.,'duration')
# Actual archive no heavy replay: native fixed hash matches detailed Q52 reference.
d=json.loads((P/'results.json').read_text())
for site in ['valles','hellas']:
 ref=np.load(P.parent/'Q-52'/f'{site}-reference.npz')['final'];sha=hashlib.sha256(ref.astype('<f8').tobytes()).hexdigest()
 fixed=[o for k,o in d[site].items() if isinstance(o,dict) and o.get('bitwise_exact') is True]
 check(len(fixed)>0 and all(o['final_sha256']==sha for o in fixed),'exact actual fixed reference')
 for k,o in d[site].items():
  if k.startswith('adaptive'):check(o['floor_exceeded']>0,'actual adaptive tolerance failure disclosed')
out=dict(checks=n,worst=worst,adaptive_floor=a['floor_exceeded'],adaptive_error=a['max_accepted_error'])
(Path(__file__).parent/'review.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print(out)
