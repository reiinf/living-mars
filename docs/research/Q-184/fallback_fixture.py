"""Archived exact-fallback injection fixture only; not a Mie implementation."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util
P=Path(__file__).resolve().parent;D=P.parent
spec=importlib.util.spec_from_file_location('q178_compact',D/'Q-178/compact.py');cm=importlib.util.module_from_spec(spec);spec.loader.exec_module(cm)
F=[]
for mode in ('finite','hybrid'):
 x=cm.load(mode);r=np.concatenate([q['rows']for q in x]);M=np.concatenate([q['mom']for q in x]);indices=np.flatnonzero(r[:,7]==0);assert len(indices)==(264 if mode=='finite'else 82);n=int(r[:,0].max())+1;agg=np.zeros((n,2,37,3))
 for a,b in zip(r,M):agg[int(a[0]),int(a[4])]+=a[3]*b
 # Float64 indices inside binary; actual worker receives explicitly cast Int32.
 out=np.r_[indices,M[indices].ravel(),agg.ravel()];p=P/f'fallback-{mode}.bin';p.write_bytes(out.astype('<f8').tobytes());F.append(dict(mode=mode,file=p.name,bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),fallbackRows=len(indices),columns=n,scope='Actual archived direct moments; injected only to verify strict complete aggregation, not timed as Mie'))
(P/'fallback.json').write_text(json.dumps(F,indent=2)+'\n')
