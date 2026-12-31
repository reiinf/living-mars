"""Group existing derived cases into fewer than 20 files, preserving arrays exactly."""
from pathlib import Path
import numpy as np,json,hashlib
P=Path(__file__).resolve().parent;R=json.load(open(P/'results.json'));packs=[]
for mode,method in sorted(set((c['mode'],c['method']) for c in R['cases'])):
 group=[c for c in R['cases'] if c['mode']==mode and c['method']==method];out=P/(method+'_'+mode+'.npz');arr={}
 for c in group:
  f=P/(c['key']+'.npz');a=np.load(f)
  for k in a.files:arr[c['key']+'_'+k]=a[k]
 np.savez_compressed(out,**arr);assert out.stat().st_size<800000;packs.append(dict(path=out.name,bytes=out.stat().st_size,sha=hashlib.sha256(out.read_bytes()).hexdigest()))
 for c in group:
  c['pack']=out.name;(P/(c['key']+'.npz')).unlink()
R['packs']=packs;(P/'results.json').write_text(json.dumps(R,indent=2,allow_nan=False))
