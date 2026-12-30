"""Small independent Q52 test. No production edits."""
import sys,json,math,hashlib
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.ndimage import label
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import model as m
q=m.q48
n=0;worst={}
def chk(x,msg):
 global n
 n+=1
 if not x:raise AssertionError(msg)
def eq(x,y,t,k):
 worst[k]=max(worst.get(k,0),abs(x-y));chk(abs(x-y)<=t,(k,x,y,t))
# Independent analytical curve with plateau and unequal area.
z=np.array([0.,2.,2.,5.]);A=np.array([2.,3.,5.,7.]);c=m.Curve(z,A)
for h,V in [(0,0),(1,2),(2,4),(3,14),(5,34),(8,85)]:
 eq(c.volume(h),V,1e-12,'plateau volume')
 if V:eq(c.level(V),h,1e-12,'inverse')
 vs=A*np.maximum(0,h-z);eq(c.energy(V),float(np.sum(z*vs+vs**2/(2*A))),1e-12,'plateau PE')
# Exact max wet reachability, incl high barrier and dry.
g=q.Grid.rectangular(np.array([[0.,1.,0.],[2.,3.,0.]]),10.,10.)
for V in [0.,1.,50.,100.,100.0001,300.]:
 v=np.zeros(g.shape);v[0,0]=V
 clean,meta=m.prune(g,v);a=q.evolve(g,v,duration_s=40,dt_s=5);b=q.evolve(clean,v,duration_s=40,dt_s=5)
 chk(np.array_equal(a['final'],b['final']),'prune state mismatch')
 chk(m.maxwet(g,a['final'])<=m.maxwet(g,v)+1e-8,'head maximum')
# Counterexample: basin mask contiguous, but low internal beds separated by tall saddle.
# Pool has zero water initially and is not in contact across the internal tall barrier.
z=np.array([[5.,0.,.2,0.,10.,0.,5.]])
g=q.Grid.rectangular(z,10.,10.);v=np.zeros(g.shape);v[0,1]=50.;mask=np.zeros(g.shape,bool);mask[0,3:6]=True
raster=q.evolve(g,v,duration_s=300.,dt_s=5.)
try:
 u=m.Hybrid(g,[mask],v).evolve(300.,5.)
 cex=dict(raster_remote_m3=float(raster['final'][0,5]),hybrid_remote_m3=float(u['final'][0,5]),hybrid_total_m3=float(u['final'].sum()),volume_residual=u['max_volume_residual'],PE_residual_J=u['max_PE_residual_J'],accepted=True)
 chk(cex['raster_remote_m3']==0,'raster crossed tall bed')
except ValueError as exc:
 cex=dict(accepted=False,rejected=str(exc))
# Dry receiving contact has its own perched shelf: final pool level alone
# stays below the contact and cannot establish a route to it.
g=q.Grid.rectangular(np.array([[0.,10.,5.,4.]]),10.,10.)
v=np.array([[100.,0.,0.,200.]]);mask=np.array([[True,True,True,False]])
raster=q.evolve(g,v,duration_s=300.,dt_s=5.)
try:
 u=m.Hybrid(g,[mask],v).evolve(300.,5.)
 cex2=dict(accepted=True,raster_remote_m3=float(raster['final'][0,0]),hybrid_remote_m3=float(u['final'][0,0]))
except ValueError as exc:
 cex2=dict(accepted=False,rejected=str(exc))
chk(not cex['accepted'] and not cex2['accepted'],'topology guards')
# Every strict sublevel interval is independently checked by cardinal flood
# and min-plateau convention, including reconnecting saddle intermediates.
rng=np.random.default_rng(952);stagechecks=0
for j in range(50):
 z=rng.integers(0,6,(5,6)).astype(float);mask=rng.random(z.shape)<.8;mask[0,0]=True
 g=q.Grid.rectangular(z,1.,1.);c=m.Connectivity(g,mask.ravel())
 lev=np.unique(g.z[mask.ravel()]);stages=np.r_[lev[0],lev+.25];counts=[]
 for s0 in stages:
  wet=(g.z.reshape(z.shape)<s0)&mask
  if not np.any(wet):wet=(g.z.reshape(z.shape)==lev[0])&mask
  counts.append(label(wet)[1])
 for a in range(len(stages)):
  for b in range(a,len(stages)):
   good=all(x==1 for x in counts[a:b+1])
   try:c.check(float(stages[a]),float(stages[b]));accepted=True
   except ValueError:accepted=False
   chk(accepted==good,'cardinal sublevel interval guard');stagechecks+=1
# Explicit sink above bed only; frozen control.
z=np.array([[0.,.35,1.]])
g=q.Grid.rectangular(z,10.,10.);v=np.array([[50.,15.,0.]])
mask=np.array([[True,True,False]])
for mobile in (True,False):
 h=m.Hybrid(g,[mask],v,mobile=mobile)
 r=h.evolve(50.,10.,sinks=[(1,1.,1.,25.)])
 final=r['rows'][-1];eq(final['sink_m3'],25. if mobile else 0.,1e-9,'finite sink')
 eq(final['volume_m3']+final['sink_m3'],65.,1e-9,'sink conserved')
 eq(final['PE_residual_J'],0.,1e-7,'sink PE')
# Numerical pinning scan with large host stocks and small receiving volumes.
# Compare actual root via direct one-cell hydrostatic analytical heads; no private Curve formula.
rng=np.random.default_rng(81524);pins=[];pairs=0
for i in range(300):
 A0=10**float(rng.uniform(0,7));A1=10**float(rng.uniform(0,7));z0=0.;z1=float(rng.uniform(.001,5));delta=10**float(rng.uniform(-7,1));height=z1+delta;V=A0*height
 g=q.Grid(np.array([[z0,z1]]),np.array([[A0,A1]]),10.,10.);v=np.array([[V,0.]])
 h=m.Hybrid(g,[np.array([[True,False]])],v);dt=10**float(rng.uniform(-2,3));p=q.Friction()
 cap=min(A0*delta,delta/(1/A0+1/A1))
 def f(x):
  d=max(0.,delta-x*(1/A0+1/A1));over=max(0.,delta-x/A0)
  alpha=3*p.nu/over if over else math.inf;beta=p.g*over*d/10.;gamma=p.g*p.n*p.n/over**(1/3) if over else math.inf
  u=2*beta/(alpha+math.sqrt(alpha**2+4*gamma*beta)) if over and beta else 0.
  return x-dt*10*over*u
 x=brentq(f,0,cap,xtol=1e-14)
 y,*_=h.pair(0,1,10.,10.,dt,p);pairs+=1
 if x>100*math.ulp(V) and y==0:pins.append((A0,A1,z1,delta,dt,x,math.ulp(V)))
 eq(h.stock(),V,max(1e-9,1e-14*V),'pair stock')
 chk(y>=0,'negative flow')
 chk(y<=x+max(1e-10,20*math.ulp(V)),'root overshoot')
# Actual source wet-connected components, if final candidate NPZ ready; no large source raster load.
sites={}
archive=json.loads((HERE.parent/'results.json').read_text())
q46=json.loads((HERE.parent.parent/'Q-46/watershed/results.json').read_text())
q48=json.loads((HERE.parent.parent/'Q-48/runoff/results.json').read_text())
for site in ('valles','hellas'):
 p=HERE.parent/(site+'-reference.npz')
 if not p.exists():continue
 with np.load(p) as x:
  z=x['z'];mask=x['mask'].astype(bool);init=x['initial'];final=x['final'];area=x['area']
 def conn(w):
  _,n4=label(w);_,n8=label(w,np.ones((3,3)));return [int(n4),int(n8)]
 a=archive['cases'][site+'-pruned-0.46875'];b=archive['cases'][site+'-hybrid-1.875']
 with np.load(HERE.parent/(site+'-hybrid.npz')) as x:hybrid=x['final']
 for f,rec in [(final,a),(hybrid,b)]:
  chk(hashlib.sha256(f.astype('<f8').tobytes()).hexdigest()==rec['state_sha256'],'state SHA')
  eq(float(f.sum()),float(init.sum()),1e-8*max(1.,float(init.sum())),'actual packet total')
  eq(float(f[~mask].sum()),rec['rows'][-1].get('outside_mask_m3',rec['rows'][-1].get('outside_initial_basin_m3')),1e-8,'actual outside volume')
  chk(np.all(f>=0),'actual nonnegative volumes')
 old=q48['cases'][site+'-mesa-512-prefill-1.01-7.5']
 chk(archive['cases'][site+'-pruned-7.5']['state_sha256']==old['state_sha256'],'Q48 exact prune hash')
 chk(archive['sources'][site]['sha256']==q46[site+'-mesa-512']['source']['fileSHA256'],'Q46 pinned source hashes')
 for name,h in archive['sources'][site]['sha256'].items():
  path=Path('/tmp/q52-mesa')/(site+'-'+name+'.bin')
  if path.exists():chk(hashlib.sha256(path.read_bytes()).hexdigest()==h,'actual MESA raw hash')
 sites[site]=dict(reference_outside_m3=float(final[~mask].sum()),hybrid_outside_m3=float(hybrid[~mask].sum()),hybrid_vs_reference_outside_relative=float((hybrid[~mask].sum()-final[~mask].sum())/final[~mask].sum()),hybrid_wet_components_4_8=conn((hybrid>0)&mask),field_L1_m3=float(abs(hybrid-final).sum()),mask_cells=int(mask.sum()),initial_wet_components_4_8=conn((init>0)&mask),final_wet_components_4_8=conn((final>0)&mask),mask_components_4_8=conn(mask),initial_m3=float(init.sum()),final_m3=float(final.sum()))
out=dict(checks=n,worst=worst,connected_mask_barrier_counterexample=cex,perched_receiver_counterexample=cex2,stage_interval_checks=stagechecks,pair_scan=pairs,pinning_examples=pins,sites=sites)
(HERE/'review.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print(out)
