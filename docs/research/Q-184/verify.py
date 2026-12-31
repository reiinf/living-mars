"""Fresh independent Python Q172/Q178 policy and full accepted moment comparison to Node dump."""
from pathlib import Path
import numpy as np,sys,json,hashlib,time,statistics,psutil
P=Path(__file__).resolve().parent;D=P.parent;sys.path.insert(0,str(D/'Q-178'));import accelerator as A
man=json.load(open(P/'manifest.json'));codes=man['codes'];policy=A.Policy();checks=0
def read(f):
 p=P/f['file'];assert p.stat().st_size==f['bytes'] and hashlib.sha256(p.read_bytes()).hexdigest()==f['sha256'];
 if f.get('gzip'):
  import gzip
  b=gzip.decompress(p.read_bytes());assert len(b)==f['rawBytes']and hashlib.sha256(b).hexdigest()==f['rawSHA'];return np.frombuffer(b,dtype='<f8')
 return np.fromfile(p,dtype='<f8')
for loc,h in man['sources'].items():assert hashlib.sha256((D/loc).read_bytes()).hexdigest()==h
def ref(rows,columns,method,mode):
 budget=np.full(columns,A.BUDGET);unresolved=np.zeros(columns);agg=np.zeros((columns,2,37,3));decision=np.zeros((len(rows),2));mom=np.zeros((len(rows),37,3))
 for i,(col,T,r,area,j,k)in enumerate(rows):
  c,j=int(col),int(j)
  if method=='q178':m,kind,cost=policy.lookup(T,r,area,budget[c],mode)
  else:m,kind,cost,_=policy.table.lookup(T,r,area,budget[c],mode)
  if m is None:unresolved[c]+=1
  else:
   budget[c]-=cost;agg[c,j]+=area*m;mom[i]=m
  decision[i]=codes.index(kind),cost
 return np.r_[decision.ravel(),budget,unresolved,agg.ravel()],mom
out=Path(sys.argv[1])if len(sys.argv)>1 else Path('/tmp/q184-out');R=[]
for c in man['cases']:
 rows=read(c['input']).reshape(-1,6);n=len(rows);cols=c['columns']
 if c['name']=='actual1808':
  a=np.concatenate([np.load(x)['rows']for x in sorted((D/'Q-178').glob('tailbroad-hybrid-rows-*.npz'))])[:,:6]
 else:a=np.load(D/'Q-174/exact-queries-00.npz')['coords'][:,:6]
 assert rows.tobytes()==a.tobytes()
 checks+=rows.size
 for r in c['refs']:
  method,mode=r['method'],r['mode'];key=f"{c['name']}-{method}-{mode}";expected,M=ref(rows,cols,method,mode);assert read(r).tobytes()==expected.tobytes()
  got=np.fromfile(out/(key+'-result.bin'),dtype='<f8');gm=np.fromfile(out/(key+'-mom.bin'),dtype='<f8').reshape(M.shape)
  assert len(got)==len(expected);assert np.array_equal(got[:2*n:2],expected[:2*n:2]);err=abs(got[1:2*n:2]-expected[1:2*n:2]);assert np.all(err<=3e-13*abs(expected[1:2*n:2])+1e-24)
  assert np.max(abs(got[2*n:2*n+cols]-expected[2*n:2*n+cols]))<=1e-17
  assert np.array_equal(got[2*n+cols:2*n+2*cols],expected[2*n+cols:2*n+2*cols]);assert np.allclose(got[2*n+2*cols:],expected[2*n+2*cols:],rtol=2e-14,atol=2e-15)
  e=abs(gm-M);assert np.all(e<=2e-14*abs(M)+2e-15);bad=expected[1:2*n:2]==0;assert np.all(gm[bad]==0);checks+=got.size+gm.size
  # Strict original Q174 archived direct-reference policy decisions where available.
  if c['name']=='actual1828' and method=='q172':
   ar=np.load(D/'Q-174'/f'exact-reference-{mode}.npz');conf=json.load(open(D/'Q-174/exact.json'));p=ar['coords'];assert p[:,:6].tobytes()==rows.tobytes();assert np.array_equal(p[:,7],expected[1:2*n:2]);checks+=n
   # Direct exact no missing reference; accepted approximate moments hash match original saved.
   for i in np.flatnonzero(~bad):
    assert hashlib.sha256(np.asarray(M[i],dtype='<f8').tobytes()).hexdigest()==ar['momenthash'][i].decode();checks+=1
  # Python baseline exactly same output construction, fresh coordinate cache,
  # no Mie. Three repeats, process CPU and elapsed wall (shared host).
  times=[]
  for _ in range(3):
   ct=time.process_time();wt=time.perf_counter();z,m=ref(rows,cols,method,mode);times.append(dict(cpuMs=(time.process_time()-ct)*1000,wallMs=(time.perf_counter()-wt)*1000,rss=psutil.Process().memory_info().rss));assert z.tobytes()==expected.tobytes()
  R.append(dict(key=key,momentMaxAbs=float(e.max()),momentMaxRel=float(np.max(e/np.maximum(abs(M),1e-300))),momentBitwiseCount=int(np.count_nonzero(gm.view('u8')==M.view('u8'))),momentCount=M.size,unresolved=int(bad.sum()),maxChargeAbs=float(err.max()),pythonTimings=times,pythonMedian={k:statistics.median(t[k]for t in times)for k in ('cpuMs','wallMs','rss')}))
  print(key,R[-1]['momentMaxAbs'],R[-1]['pythonMedian'],flush=True)
(P/'verification.json').write_text(json.dumps(dict(status='pass',checks=checks,cases=R),indent=2,allow_nan=False)+'\n')
