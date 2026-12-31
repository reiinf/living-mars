"""Independent actual complete optical moment aggregation, no weather coupling."""
from pathlib import Path
import numpy as np,json,hashlib,gzip,sys
P=Path(__file__).resolve().parent;D=P.parent;TMP=Path('/tmp/q190-direct')
sys.path.insert(0,str(D/'Q-178'));import accelerator as A
M=json.load(open(D/'Q-184/manifest.json'));C=next(c for c in M['cases']if c['name']=='actual1828');R=next(r for r in C['refs']if r['method']=='q178'and r['mode']=='hybrid');N=json.load(open(P/'native-results.json'));S=json.load(open(P/'direct-results.json'));assert N['complete']and S['complete']and len(N['rows'])==len(S['rows'])==84
def load(r):
 b=(D/'Q-184'/r['file']).read_bytes();assert hashlib.sha256(b).hexdigest()==r['sha256'];b=gzip.decompress(b)if r.get('gzip')else b;return np.frombuffer(b,dtype='<f8')
rows=load(C['input']).reshape(-1,6);dec=load(R)[:len(rows)*2].reshape(-1,2);idx=np.flatnonzero(dec[:,1]==0);assert len(idx)==84 and set(idx)=={r['id']for r in N['rows']}=={r['id']for r in S['rows']}
nm=np.asarray([np.fromfile(TMP/f'{i}-mom.bin',dtype='<f8').reshape(37,3)for i in idx]);jm=np.asarray([np.fromfile(TMP/f'{i}-js-mom.bin',dtype='<f8').reshape(37,3)for i in idx]);p=A.Policy();budget=np.full(C['columns'],A.BUDGET);ref=np.zeros((C['columns'],2,37,3));alt=ref.copy();j=0;checks=0;maxMoment=0.;maxWeighted=0.
Q=np.load(D/'Q-174/exact-queries-00.npz')
for i,(c,T,r,area,l,k)in enumerate(rows):
 c,l=int(c),int(l);mom,kind,cost=p.lookup(T,r,area,budget[c],'hybrid');assert dec[i,1]==cost
 if mom is None:
  assert idx[j]==i;assert hashlib.sha256(nm[j].astype('<f8').tobytes()).hexdigest()==Q['momenthash'][i].decode()
  assert A.old.passive(jm[j]);e=float(np.max(abs(nm[j]-jm[j])));assert e<=1e-8+1e-7*float(np.max(abs(nm[j])));maxMoment=max(maxMoment,e);maxWeighted=max(maxWeighted,e*area)
  ref[c,l]+=area*nm[j];alt[c,l]+=area*jm[j];j+=1;checks+=111
 else:
  budget[c]-=cost;ref[c,l]+=area*mom;alt[c,l]+=area*mom
 checks+=111
assert j==84
np.savez_compressed(P/'complete-moments.npz',id=idx,native=nm,js=jm)
# Temporary trusted exact-provider packet. Publish derived aggregate reference
# and actual fallback moments NPZ; no raw n/k values.
(TMP/'complete.bin').write_bytes(np.r_[idx,jm.ravel(),ref.ravel()].astype('<f8').tobytes())
res=dict(status='pass',cohorts=len(rows),columns=C['columns'],fallback=len(idx),checks=checks,maxMomentError=maxMoment,maxWeightedMomentError=maxWeighted,maxCompleteAggregateError=float(np.max(abs(ref-alt))),maxCompleteRelativeToMax=float(np.max(abs(ref-alt))/np.max(abs(ref))),scope='all 1828 actual optical moments reconstructed; accepted Q178 surrogate unchanged, all 84 actual fallback rows JS recurrence with private exact input; no full weather flux or trajectory')
(P/'complete-qa.json').write_text(json.dumps(res,indent=2)+'\n');print(res)
