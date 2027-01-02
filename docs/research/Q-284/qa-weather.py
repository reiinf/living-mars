"""Independent linear-program oracle of actual Q283 selected cohort retention.
Does not import agent's recurrence or model. Verifies archived arithmetic and
pins; each marginal LP is separate, not asserted jointly attainable.
"""
import json, hashlib, numpy as np
from pathlib import Path
from scipy.optimize import linprog
p=Path(__file__).resolve().parent
r=p.parent/'Q-283'
report=json.loads((r/'results.json').read_text())
count=0;lpcount=0;maxerr=0.
def ck(v,m):
 global count
 if not v:raise AssertionError(m)
 count+=1
for path,h in report['sources'].items():
 ck(hashlib.sha256((p.parent/path).read_bytes()).hexdigest()==h,'source pin '+path)
results={}
for name, meta in report['cases'].items():
 f=r/meta['file'];ck(hashlib.sha256(f.read_bytes()).hexdigest()==meta['sha'],'output pin '+name)
 with np.load(f) as z:
  a=z['arrivalBins'];x=z['x'];W0=z['W0'];W1=z['W1'];g=z['arrivalGroups'];b=z['bounds'];A=z['area'];labels=z['labels'];n=len(a)
  ck(np.max(np.abs(a.sum(axis=2)-z['a']))<1e-12,'arrivals')
  ck(np.max(np.abs(W1-W0-a.sum(axis=2)-x))<1e-10,'mass ledger')
  ck(np.all(W1>=0),'nonnegative final surface')
  ck(np.allclose(W1[:-1],W0[1:],rtol=0,atol=1e-12),'chronological continuity')
  ck(abs(float(A@a.sum(axis=(0,2)))-meta['arrivedKg'])<5e-3,'global arrival')
  ck(np.all(b[:,:,0]<=b[:,:,2]+1e-12)and np.all(b[:,:,2]<=b[:,:,1]+1e-12),'mixed between marginals')
  # Scale every cell LP to ~unit water mass; avoid dropping small positive cohorts
  # below solver tolerance. Objective minimize/maximize sum of target withdrawals.
  samples=np.argsort(np.sum(a,axis=(0,2)))[-12:]
  for j,label in enumerate(labels):
   for c in samples:
    sel=(a[:,c,:]*g[j,:,c,:]).sum(axis=1)
    if sel.sum()==0:continue
    for end in range(1,n+1):
     if sel[:end].sum()==0:continue
     available=W0[:end,c]+a[:end,c,:].sum(axis=1)
     loss=np.maximum(0,-x[:end,c])
     S=float(np.max(available)); scale=max(S,1e-30)
     cum=np.cumsum(sel[:end]/scale);L=loss/scale
     remain=(available-loss)/scale
     # Let u_k be cohort removal on step k; constraints from the total stock.
     # 0 <= u_k <= gross liquid/ice loss; 0 <= cumulative selected arrivals minus
     # cumulative selected withdrawals <= total stock immediately after loss.
     m=np.tril(np.ones((end,end))); AA=np.r_[m,-m]; bb=np.r_[cum,remain-cum]
     for ix,objective in [(0,-np.ones(end)),(1,np.ones(end))]:
      opt=linprog(objective,A_ub=AA,b_ub=bb,bounds=list(zip(np.zeros(end),L)),method='highs')
      ck(opt.success,'LP feasible '+name)
      q=(cum[-1]-sum(opt.x))*scale; expected=float(b[j,end-1,ix,c])
      err=abs(q-expected);maxerr=max(maxerr,err)
      ck(err<=1e-9*max(S,1e-5),'independent marginal LP '+name)
      lpcount+=1
  results[name]={'groups':len(labels),'steps':n,'arrivedKg':meta['arrivedKg'],'netGroundKg':meta['netGroundKg']}
output={'status':'PASS','checks':count,'independentLPs':lpcount,'maxAbsoluteMassErrorKgM2':maxerr,'cases':results,'testedReportSHA':hashlib.sha256((r/'results.json').read_bytes()).hexdigest()}
(p/'weather-results.json').write_text(json.dumps(output,indent=2)+'\n');print(json.dumps(output,indent=2))
