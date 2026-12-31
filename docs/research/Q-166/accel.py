"""Actual Q156 Q160 exact batch + ordered per-column concurrency, no support changes."""
from pathlib import Path
import sys,contextlib,hashlib,inspect,json,math,threading
from functools import lru_cache
from concurrent.futures import ThreadPoolExecutor
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
# Load Q156 extended once and Q160 exact module, sharing same Q150 module.
sys.path.insert(0,str(D/'Q-156'));import extended as E,parallel as Par
sys.path.insert(0,str(D/'Q-160'));import exact as X
assert X.O is E.O and X.coupled is E.K and Par.K is E
O=E.O;K=E.K;C=E.C;Q=E.Q;BASE=K.broadband_heat;PBASE=Par.fast
sha=lambda f:hashlib.sha256(Path(f).read_bytes()).hexdigest()
SOURCE={str(f.relative_to(D)):sha(f)for f in (D/'Q-156/extended.py',D/'Q-156/parallel.py',D/'Q-156/run.py',D/'Q-160/exact.py',D/'Q-144/model.py',D/'Q-144/mie_bridge.cpp',D/'Q-14/ice/mie.cpp',D/'Q-155/model.py',D/'Q-150/coupled.py',D/'Q-145/dynamic.py',D/'Q-125/model.py')}
CACHE=json.loads((D/'Q-144/results.json').read_text())['dataHashes'];assert all(sha(O.CACHE/f)==h for f,h in CACHE.items())
# Original Q156 newflux is a copy of Q144 function's globals. Replacing
# O.properties alone does NOT update that copied namespace. Scope both
# references, leave only Q156 independent <=100um guard exactly as written.
newglob=E.newflux.__globals__;OLDPROP=newglob['properties'];assert OLDPROP is X.BASE
ORIG_SOLAR=X.solar_grid
@lru_cache(maxsize=16)
def solar_grid_cached(r,refine):
 lam,wt=ORIG_SOLAR(r,refine);lam.setflags(write=False);wt.setflags(write=False);return lam,wt
def make_heat(threads):
 # Same source-derived Q156 parallel implementation (per-column map then
 # deterministic existing sequential accumulation), parameterize workers.
 if threads==1:return BASE
 def rows(Ts,T,q,N,S,record,alb,cloud):
  ids=np.flatnonzero(cloud)
  def f(i):return O.column_flux(float(Ts[i]),T[i],q[i],N[i],float(S[i]),float(S[i]/record[3]),float(alb[i]),source='compiled')
  with ThreadPoolExecutor(max_workers=threads)as pool:return dict(zip(ids,pool.map(f,ids)))
 ns=dict(PBASE.__globals__,flux_rows=rows);src=inspect.getsource(BASE);old=' for i in np.flatnonzero(cloud):';assert src.count(old)==1
 src=src.replace(old," values=flux_rows(Ts,a['T'],q,active,S,record,alb,cloud)\n for i in np.flatnonzero(cloud):")
 old="flux,meta=O.column_flux(float(Ts[i]),a['T'][i],q[i],active[i],float(S[i]),float(S[i]/record[3]),float(alb[i]),source='compiled')";assert src.count(old)==1
 src=src.replace(old,"flux,meta=values[i]");exec(compile(src,'<Q166 Q156 ordered columns>','exec'),ns);return ns['broadband_heat']
HEAT={n:make_heat(n)for n in (1,2,3,4)}
@contextlib.contextmanager
def scope(method='batch',threads=3,grid=False,reset=True):
 assert K.broadband_heat is BASE and newglob['properties']is OLDPROP and O.properties is X.BASE and X.solar_grid is ORIG_SOLAR
 if method not in ('base','batch')or threads not in HEAT:raise ValueError('explicit Q166 execution method')
 if reset:X.reset();solar_grid_cached.cache_clear()
 O.lib();O.q125();X.fixed(1) # no concurrent runtime init or table generation
 prop=X.BASE if method=='base'else X.batch_original
 try:
  O.properties=prop;newglob['properties']=prop
  if grid:X.solar_grid=solar_grid_cached
  K.broadband_heat=PBASE if method=='base'and threads==3 else HEAT[threads]
  yield
 finally:
  K.broadband_heat=BASE;newglob['properties']=OLDPROP;O.properties=X.BASE;X.solar_grid=ORIG_SOLAR
def stats(method):
 props=X.BASE if method=='base'else X.batch_original
 return dict(properties=props.cache_info()._asdict(),solarGrid=solar_grid_cached.cache_info()._asdict())
def bits(a,b):
 a,b=np.asarray(a),np.asarray(b);return a.dtype==b.dtype and a.shape==b.shape and a.tobytes()==b.tobytes()
def flat(out):
 q,s,N,Ng,led,ev,frozen=out
 return dict(q=q,s=s,N=N,Ng=Ng,frozen=frozen,events=ev,**led)
def digest(out):
 return {k:dict(shape=list(np.shape(v)),sha256=hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest())for k,v in sorted(flat(out).items())}
def same(a,b):
 x,y=flat(a),flat(b);assert x.keys()==y.keys()
 for k,v in x.items():assert bits(v,y[k]),k
def actual(path):
 p=D/'Q-156'/path
 n=path.split('-')[0];cfg=json.loads((p.parent/(n+'.json')).read_text())if 'resume'in n else None
 if cfg:meta=next(v for v in cfg['archives']if v['name']==path);assert sha(p)==meta['sha256'];alpha=cfg['alpha']
 else:
  base=n;pref=json.loads((p.parent/'prefix-manifest.txt').read_text())[base];meta=next(v for v in pref['archives']if v['name']==path);assert sha(p)==meta['sha256'];alpha=pref['alpha']
 with np.load(p,allow_pickle=False)as f:a={k:f[k].copy()for k in f.files}
 m,z,*_=C.q101.inputs();return a,m,z,alpha,meta
def evaluate(a,m,z,alpha,method,threads,grid=False,reset=True):
 with scope(method,threads,grid,reset):out=E.run_step(*(a[k]for k in ('q0','s0','N0','Ng0')),z,m,a['record'],C.OMEGA,alpha=alpha,broadband=True);sc=stats(method)
 return out,sc
def prior(a,meta,out):
 vals=flat(out);saved=meta['arrays'];omitted=meta.get('omitted',{});n=0
 for k,v in vals.items():
  if k in a:assert bits(np.asarray(v,dtype='<f8'),a[k]),k;n+=1
  else:
   x=omitted[k];assert list(np.shape(v))==x['shape'] and hashlib.sha256(np.asarray(v,dtype='<f8').tobytes()).hexdigest()==x['sha256'],k;n+=1
 return n
