"""Empirical adaptive optical rectangle table plus conservative finite-wave trace bound.
No interpolation/extrapolation of raw IY11 data; only derived 37×3 moments.
"""
from pathlib import Path
import sys,math,json,hashlib,time,importlib.util
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
sys.path.insert(0,str(D/'Q-160'));import exact as X
# Q167 is independently loaded (its O has same primary cache).
spec=importlib.util.spec_from_file_location('q172_q167',D/'Q-167/model.py');E=importlib.util.module_from_spec(spec);sys.modules[spec.name]=E;spec.loader.exec_module(E)
O=X.O
CACHE=json.loads((D/'Q-144/results.json').read_text())['dataHashes'];sha=lambda f:hashlib.sha256(Path(f).read_bytes()).hexdigest()
assert all(sha(O.CACHE/f)==h for f,h in CACHE.items())
SOURCES={str(f.relative_to(D)):sha(f)for f in (D/'Q-144/model.py',D/'Q-160/exact.py',D/'Q-167/model.py',D/'Q-167/bridge.cpp',D/'Q-162/cohorts.py',D/'Q-156/extended.py',D/'Q-125/model.py',D/'Q-167/trace_bound.py',D/'Q-14/ice/mie.cpp')}
# Finite partial wave conservative all-x envelope based on Q167 trace_bound.
# For original <=100um use its smaller order N, covered by 6x^(1/3)+10.
# Re(a_n), Re(b_n)<=1 for passive exact coefficients; ceil bound and max
# ratio at x=.001. Not a theorem of infinite series or full nonlinear flux.
x=.001
WAVE_BOUND=4*(1+6*x**(-2/3)+11/x)*(1+6*x**(-2/3)+13/x)
# All IY11 node extrema bound log-k/linear T interpolation. Den>0 assures
# Rayleigh |f| bound. No optical extrapolation.
nmin=float(O.A[:,1:13].min());kmax=float(O.A[:,13:].max());den=2+nmin*nmin-kmax*kmax;assert den>0
f=1+3/den;RAY_BOUND=4*x*f+8/3*x**4*f*f
UPPER=max(WAVE_BOUND,RAY_BOUND)*1.000001
DIFF_BOUND=2*UPPER
BUDGET=2e-5 # per-column, per-entry optical-depth error budget; not flux bound
def direct(T,r):
 if not math.isfinite(T) or not math.isfinite(r) or not 160<=T<=270 or not .8<=r<=250:raise ValueError('Q172 direct optical support')
 return np.vstack(X.batch_original(T,r)) if r<=100 else E.allmom(T,r)
def passive(M):
 E0,S,G=M.T
 return np.all(np.isfinite(M)) and np.min(E0)>0 and np.min(S)>=0 and np.all(S<=E0+1e-14) and np.all(abs(G)<=S+1e-14)
def getpoint(cell,u,v):
 t0,t1,r0,r1=cell['bounds']
 return t0+u*(t1-t0),math.exp(math.log(r0)+v*(math.log(r1)-math.log(r0)))
def interp(corners,u,v):
 # convex weighted additive optical moments (never interpolate omega/g directly).
 return (1-u)*(1-v)*corners[0]+(1-u)*v*corners[1]+u*(1-v)*corners[2]+u*v*corners[3]
def build():
 nodes=[];coords=[];keys={};rr=[];cells=[];start=time.perf_counter();cpu=time.process_time();split=0;evals=0
 def point(T,r):
  nonlocal evals
  key=(float(T),float(r))
  if key in keys:return keys[key]
  M=direct(*key);assert passive(M);idx=len(nodes);keys[key]=idx;nodes.append(M);coords.append(key);evals+=1;return idx
 def make(T0,T1,r0,r1,branch,depth=0):
  nonlocal split
  idx=[point(T,r)for T,r in ((T0,r0),(T0,r1),(T1,r0),(T1,r1))];C=np.asarray([nodes[i]for i in idx]);cell=dict(bounds=[T0,T1,r0,r1],branch=branch,depth=depth,nodes=idx)
  t,r=getpoint(cell,.5,.5);im=interp(C,.5,.5);k=point(t,r);mid=float(np.max(abs(im-nodes[k])));cell['calibration']=dict(T=t,r=r,node=k,maxAbs=mid)
  # Deterministic adaptive radius bisection only where calibration indicates
  # high local deviation; cap total refinement work. No holdout archive used.
  if branch=='legacy' and depth==0 and split<4 and mid>.15:
   split+=1;cell['split']=True;rr.append(cell);R=math.sqrt(r0*r1);make(T0,T1,r0,R,branch,depth+1);make(T0,T1,R,r1,branch,depth+1);return
  # Empirical envelope from center only (not the two challenge points).
  env=4*mid+1e-4;test=[]
  for u,v in ((.23,.71),(.77,.29)):
   t,r=getpoint(cell,u,v);k=point(t,r);d=float(np.max(abs(interp(C,u,v)-nodes[k])));test.append(dict(T=t,r=r,node=k,u=u,v=v,maxAbs=d,passEnvelope=d<=env))
  cell.update(envelope=env,validation=test,empiricalAccepted=all(x['passEnvelope']for x in test));cells.append(cell)
  print(branch,cell['bounds'],'mid',mid,'bound',env,'hold',max(v['maxAbs']for v in test),cell['empiricalAccepted'],flush=True)
  # Durable partial checkpoint only inside new folder.
  np.savez_compressed(P/'table-partial.npz',moments=np.asarray(nodes),coords=np.asarray(coords))
  (P/'table-partial.json').write_text(json.dumps(dict(cells=cells,splitParents=rr),indent=2,allow_nan=False)+'\n')
 loT=(190.,205.,220.);loR=(.8,2.,6.,16.,36.,60.,82.,100.)
 for t0,t1 in zip(loT,loT[1:]):
  for r0,r1 in zip(loR,loR[1:]):make(t0,t1,r0,r1,'legacy')
 # Keep extension separate, no interpolation across 100um change in
 # recurrence/quadrature. Actual high r outside narrow validated patch
 # falls back to Q167 direct rather than extrapolating.
 make(190.,215.,110.,150.,'extended')
 f=P/'table.npz';np.savez_compressed(f,moments=np.asarray(nodes),coords=np.asarray(coords));assert f.stat().st_size<800000
 report=dict(scope='derived optical moments only; empirical local held validation and conservative finite-series optical-depth envelope; no global continuous error theorem',sources=SOURCES,cache=CACHE,cells=cells,splitParents=rr,split=split,evals=evals,buildWall=time.perf_counter()-start,buildCPU=time.process_time()-cpu,tableSHA=sha(f),tableBytes=f.stat().st_size,rawBytes=np.asarray(nodes).nbytes+np.asarray(coords).nbytes,finiteBound=dict(partialWave=WAVE_BOUND,rayleigh=RAY_BOUND,nmin=nmin,kmax=kmax,den=den,extinctionUpper=UPPER,absoluteMomentDiffUpper=DIFF_BOUND,budget=BUDGET))
 (P/'table.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
 for name in ('table-partial.npz','table-partial.json'):(P/name).unlink(missing_ok=True)
class Table:
 def __init__(self):
  self.meta=json.loads((P/'table.json').read_text());assert sha(P/'table.npz')==self.meta['tableSHA'];p=np.load(P/'table.npz');self.M=p['moments'];self.coords=p['coords'];self.M.setflags(write=False);self.coords.setflags(write=False)
  self.cells=self.meta['cells']
 def locate(self,T,r):
  if not math.isfinite(T)or not math.isfinite(r)or not 160<=T<=270 or not .8<=r<=250:raise ValueError('Q172 optical support, no extrapolation')
  branch='legacy'if r<=100 else'extended'
  for c in self.cells:
   t0,t1,r0,r1=c['bounds']
   if c['branch']==branch and t0<=T<=t1 and r0<=r<=r1:
    u=(T-t0)/(t1-t0);v=(math.log(r)-math.log(r0))/(math.log(r1)-math.log(r0));return c,u,v
  return None
 def lookup(self,T,r,area,remaining,mode='hybrid'):
  if not math.isfinite(area)or area<0 or remaining<0:raise ValueError('finite optical area/budget')
  c=self.locate(T,r)
  if c is None:return None,'outside',0.,None
  cell,u,v=c;M=interp(self.M[cell['nodes']],u,v)
  if not passive(M)or M[:,0].max()>UPPER:return None,'passive',0.,None
  # Both exact computed finite wave and passive derived surrogate <=UPPER,
  # so component-wise difference <=2*UPPER; weighted additive τ only.
  cert=area*DIFF_BOUND
  if cert<=remaining:return M,'finite-bound',cert,cell
  # Empirical, not guaranteed interval. Require both predeclared validation
  # points and budget; actual independent archived holdouts audited.
  empirical=area*cell['envelope']
  if mode=='hybrid'and cell['empiricalAccepted']and empirical<=remaining:return M,'empirical',empirical,cell
  return None,'budget-or-unvalidated',0.,cell
if __name__=='__main__':build()
