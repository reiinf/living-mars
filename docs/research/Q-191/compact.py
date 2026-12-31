"""Lossless conservation/state archive; reduce redundant instantaneous drag to per-stage extrema."""
from pathlib import Path
import numpy as np,json,hashlib
P=Path(__file__).resolve().parent;R=json.load(open(P/'results.json'));packs=[]
for var in [.1,.2]:
 for group in ('held-coarse','held-fine','refresh'):
  cases=[c for c in R['cases'] if c['var']==var and ((c['mode']=='refresh' and group=='refresh') or (c['mode']=='held' and ((c['dt']==.390625 and group=='held-fine') or (c['dt']!=.390625 and group=='held-coarse'))))]
  if not cases:continue
  ar={};out=P/('v'+str(var).replace('.','p')+'_'+group+'.npz')
  for c in cases:
   f=P/(c['key']+'.npz');a=dict(np.load(f));n=a['I'].shape[-1];F=a['flow']
   # Preserve exact all states and finite fluxes; replace instantaneous per-bin v/Re
   # at two half-falls by their actual stage extrema (no mass/energy stocks removed).
   if len(F):
    arr=F[:,1+12*n:1+20*n].reshape(len(F),4,2*n);a['dragSummary']=arr.max(axis=2);a['flow']=np.column_stack((F[:,:1+12*n],F[:,-4:]))
   else:a['dragSummary']=np.zeros((0,4))
   ar.update({c['key']+'_'+k:v for k,v in a.items()});c['pack']=out.name
  np.savez_compressed(out,**ar);assert out.stat().st_size<800000;packs.append(dict(path=out.name,bytes=out.stat().st_size,sha=hashlib.sha256(out.read_bytes()).hexdigest()))
  for c in cases:(P/(c['key']+'.npz')).unlink()
R['packs']=packs;R['flowCompact']='exact dt,dI,release,F1,Fn1,F2,Fn2,Q45 exchange1/2; per-half v/Re diagnostics reduced to their exact actual extrema';(P/'results.json').write_text(json.dumps(R,indent=2,allow_nan=False))
