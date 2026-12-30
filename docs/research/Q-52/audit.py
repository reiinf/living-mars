"""Root archive check of four exact reference/hybrid heldout fields."""
import hashlib,json,numpy as np
from pathlib import Path
P=Path(__file__).parent
r=json.loads((P/'results.json').read_text())
assert hashlib.sha256((P/'model.py').read_bytes()).hexdigest()==r['q52_model_sha256']
assert hashlib.sha256((P.parent/'Q-48/runoff/model.py').read_bytes()).hexdigest()==r['q48_model_sha256']
x=[]
for region in ('valles','hellas'):
 with np.load(P/f'{region}-reference.npz') as v, np.load(P/f'{region}-hybrid.npz') as h:
  mask=v['mask'];initial=v['initial'];last=v['final'];hy=h['final']
  ref=r['cases'][region+'-pruned-0.46875'];alt=r['cases'][region+'-hybrid-1.875']
  def check(a,o):
   assert a.shape==tuple(o['final_shape']) and np.min(a)>=0 and np.all(np.isfinite(a))
   assert hashlib.sha256(a.astype('<f8',copy=False).tobytes()).hexdigest()==o['state_sha256']
   e=float(np.sum(a,dtype=np.longdouble)-np.sum(initial,dtype=np.longdouble))
   outside=float(np.sum(a[~mask],dtype=np.longdouble))
   assert abs(e)<=1e-6 and abs(outside-o['rows'][-1].get('outside_mask_m3',o['rows'][-1].get('outside_initial_basin_m3')))<=1e-6
   return e,outside
  e,z=check(last,ref);f,w=check(hy,alt)
  x.append(dict(region=region,referenceStockResidualM3=e,hybridStockResidualM3=f,referenceOutsideM3=z,hybridOutsideM3=w,
     relativeOutsideDifference=(w-z)/z,fieldL1M3=float(np.sum(abs(hy-last),dtype=np.longdouble))))
print(json.dumps(dict(finalFieldHashesVerified=4,unmodifiedQ48ModelSha=r['q48_model_sha256'],Q52ModelSha=r['q52_model_sha256'],cases=x),indent=2))
