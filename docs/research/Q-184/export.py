"""Pack only derived optical moments and bound quadrature coefficients; no IY11 n/k."""
from pathlib import Path
import numpy as np,sys,json,hashlib,time,importlib.util
P=Path(__file__).resolve().parent;D=P.parent
sys.path.insert(0,str(D/'Q-178'));import accelerator as A
def sha(x):return hashlib.sha256(Path(x).read_bytes()).hexdigest()
M=A.old.Table();powers=np.array([0.,-2/3,-1.,-4/3,-5/3,-2.]); coeff=np.array([1.,12.,24.,36.,144.,143.])*4*1.000001
ray=np.array([4*(1+3/(2+A.old.nmin**2-A.old.kmax**2)),8/3*(1+3/(2+A.old.nmin**2-A.old.kmax**2))**2])*1.000001
arrays={};buf=bytearray()
def pack(k,x):
 a=np.ascontiguousarray(x,dtype='<f8');o=len(buf);buf.extend(a.tobytes());arrays[k]=dict(offset=o,count=a.size,shape=list(a.shape))
# For constant-weight native bands, precompute prefix/Rayleigh and suffix/wave
# sums only for wavelengths whose x may cross .001 within supported r .8..100.
# Others use 6 weighted coefficient means. No refractive-index nodes exported.
meta=[]
for j,(lo,hi)in enumerate(zip(A.edges[:-1],A.edges[1:])):
 if j==35:
  v=A.inv[lo:hi];wt=A.wt0[lo:hi];nu=A.nu
  assert .8*v.min()>.001
  pack('tail',np.column_stack((nu,wt,v[:,None]**powers[None,:])));continue
 v=A.inv[lo:hi];w=A.wt0[lo:hi];assert np.all(np.diff(v)>0)
 wave=v[:,None]**powers[None,:]*w[:,None];ray0=v[:,None]**np.array([1.,4.])[None,:]*w[:,None];den=w.sum()
 if .8*v.min()>=.001:
  pack(f'b{j}',wave.sum(axis=0)/den);meta.append(dict(kind='all-wave',data=f'b{j}',n=len(v)))
 else:
  assert (100*v.max())>.001
  pr=np.vstack((np.zeros((1,2)),np.cumsum(ray0,axis=0)))/den
  su=np.vstack((np.cumsum(wave[::-1],axis=0)[::-1],np.zeros((1,6))))/den
  pack(f'c{j}',v);pack(f'b{j}',np.column_stack((pr,su)));meta.append(dict(kind='split',data=f'b{j}',cut=f'c{j}',n=len(v)))
pack('moments',M.M)
cells=[dict(bounds=c['bounds'],nodes=c['nodes'],branch=c['branch'],empiricalAccepted=c['empiricalAccepted'],envelope=c['envelope'])for c in M.cells]
p=P/'derived.bin';p.write_bytes(buf)
manifest=dict(scope='Derived 37x3 table and discrete finite-series bound quadrature coefficients only, no n/k table; all numbers little-endian Float64',arrays=arrays,cells=cells,bands=meta,powers=powers.tolist(),coeff=coeff.tolist(),ray=ray.tolist(),HC=A.O.HC_K,UPPER=A.old.UPPER,DIFF=A.old.DIFF_BOUND,BUDGET=A.BUDGET,derived=dict(file=p.name,bytes=len(buf),sha256=sha(p)),sources={str(f.relative_to(D)):sha(f)for f in (D/'Q-172/table.npz',D/'Q-172/table.json',D/'Q-178/accelerator.py',D/'Q-174/exact-queries-00.npz',D/'Q-178/tailbroad-hybrid.json',D/'Q-144/model.py',D/'Q-160/exact.py')},cache=A.old.CACHE,cases=[])
def input178():
 x=[dict(np.load(p))for p in sorted((D/'Q-178').glob('tailbroad-hybrid-rows-*.npz'))];return np.concatenate([a['rows']for a in x])[:,:6]
def input174():return np.load(D/'Q-174/exact-queries-00.npz')['coords'][:,:6]
# Independent original policies precomputed on actual opening coordinates,
# not rounded or fabricated. Reference accepted-only sum, strict unresolved
# counts, and all per-row decision/cost. Full per-row moments independently
# compared from local Node output by verify.py, no redundancy published.
policy=A.Policy();codes=['exact','large-exact','outside','passive','budget-or-unvalidated','finite-bound','empirical','global-table','global-representative','quadrature-table','quadrature-representative']
manifest['codes']=codes
def reference(rows,method,mode):
 cols=int(rows[:,0].max())+1;budget=np.full(cols,A.BUDGET);agg=np.zeros((cols,2,37,3));rm=np.zeros(cols);rc=np.zeros((len(rows),2));M0=np.zeros((len(rows),37,3))
 st=time.process_time();w=time.perf_counter()
 for i,(col,T,r,area,j,k)in enumerate(rows):
  c,j=int(col),int(j)
  if method=='q178':m,kind,cost=policy.lookup(T,r,area,budget[c],mode)
  else:m,kind,cost,_=policy.table.lookup(T,r,area,budget[c],mode)
  if m is None:rm[c]+=1
  else:
   budget[c]-=cost;agg[c,j]+=area*m;M0[i]=m
  rc[i]=codes.index(kind),cost
 return dict(agg=agg,remaining=budget,unresolved=rm,decisions=rc,mom=M0,timing=dict(cpu=time.process_time()-st,wall=time.perf_counter()-w))
for name,rows in [('actual1808',input178()),('actual1828',input174())]:
 p=P/f'{name}-input.bin';p.write_bytes(np.asarray(rows,dtype='<f8').tobytes());case=dict(name=name,rows=len(rows),columns=int(rows[:,0].max())+1,input=dict(file=p.name,bytes=p.stat().st_size,sha256=sha(p)),refs=[])
 for method in ('q172','q178'):
  for mode in ('finite','hybrid'):
   b=reference(rows,method,mode);r=np.concatenate([b['decisions'].ravel(),b['remaining'],b['unresolved'],b['agg'].ravel()]);p=P/f'{name}-{method}-{mode}.bin';p.write_bytes(np.asarray(r,dtype='<f8').tobytes());case['refs'].append(dict(method=method,mode=mode,file=p.name,bytes=p.stat().st_size,sha256=sha(p),counts={codes[int(i)]:int(c)for i,c in zip(*np.unique(b['decisions'][:,0],return_counts=True))},pythonBaselineSingle=b['timing']))
 manifest['cases'].append(case)
(P/'manifest.json').write_text(json.dumps(manifest,indent=2,allow_nan=False)+'\n')
print('derived bytes',len(buf),[(c['name'],[(r['method'],r['mode'],r['counts'])for r in c['refs']])for c in manifest['cases']],flush=True)
