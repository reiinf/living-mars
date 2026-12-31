"""Independent archive-based compensated count/explicit water check; not parcel provenance."""
from pathlib import Path
import hashlib, json, math
import numpy as np
P=Path(__file__).resolve().parent; D=P.parent
R=json.loads((P/'results.json').read_text());case=R['cases'][0]
opening=D/'Q-181/cloud-last.npz';assert hashlib.sha256(opening.read_bytes()).hexdigest()==case['sourceSHA']
checks=0
def ck(a):
 global checks
 a=np.asarray(a);checks+=a.size;assert bool(np.all(a))

def summary(x):
 # fsum with explicit compensated channel; reporting terms separately avoids interpreting tiny
 # residue as measured independent nucleus population or trusting rounded aggregate to track it.
 w=x['area']; n=x['N']; G=x['Ng'];
 ck(n.shape==(320,2,4));ck(n>=0);ck((n[:,:,2]>0)==(x['I']>0));ck(x['vl']>=0);ck(x['Sl']>=0)
 total=math.fsum([*(w[:,None,None]*n).ravel(),*(w*G)])
 masses=[math.fsum((w[:,None]*n[:,:,k]).ravel()) for k in range(4)]
 comp=n[:,:,3]; exact_transfer_diff=[]
 for i,j in np.ndindex(comp.shape):
  # This is deliberately separate from total stock: exact 2Sum expansion may round on collapse.
  e=math.fsum([float(n[i,j,0]),float(comp[i,j]),-float(n[i,j,0]+comp[i,j])]);exact_transfer_diff.append(e)
  ck(abs(e)<=np.spacing(n[i,j,0]+comp[i,j]))
 return dict(totalIncludingGround=total,channels=masses,ground=math.fsum(w*G),positiveCompensation=int(np.count_nonzero(comp)),nonzeroFastSumResidual=int(np.count_nonzero(exact_transfer_diff)),maxFastSumResidual=float(max(map(abs,exact_transfer_diff))),positiveVaporResidues=int(np.count_nonzero(x['vl'])),positiveGroundResidues=int(np.count_nonzero(x['Sl'])))

with np.load(opening) as x:
    n0=x['N'];G0=x['Ng'];w=x['area'];before=summary(x)
rows=[];prev=G0;source=before['totalIncludingGround'];
for j,st in enumerate(case['steps'],1):
 with np.load(P/f"{case['name']}-step{j}.npz") as x:
  ck(x['area']==w);a=summary(x);a['step']=j;a['globalNumberRelativeResidual']=(a['totalIncludingGround']-source)/source;ck(abs(a['globalNumberRelativeResidual'])<3e-15)
  for i in range(len(w)):
   # Ground count changes by the sum of actual proportional settling transfers, not release events.
   residual=math.fsum([float(x['Ng'][i]),-float(prev[i]),-float(x['settledN'][i])]);ck(abs(residual)<=3e-14*max(1.,x['Ng'][i]))
  a['releasedGrossNumber']=math.fsum((w[:,None]*x['released']).ravel());a['activatedGrossNumber']=math.fsum((w[:,None]*x['activated']).ravel());a['settledGrossNumber']=math.fsum(w*x['settledN']);ck(math.isclose(a['releasedGrossNumber'],st['released'],rel_tol=1e-14));ck(math.isclose(a['settledGrossNumber'],st['settledN'],rel_tol=1e-14));ck(a['activatedGrossNumber']==0);prev=x['Ng'].copy();rows.append(a)
out=dict(status='PASS',checks=checks,scope='Global finite count budget and actual ground crossing, separate compensation diagnostics; no parcel lineage inferred',opening=before,steps=rows)
(P/'number-book.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(out)
