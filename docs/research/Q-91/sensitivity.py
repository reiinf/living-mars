"""Finite endpoint sensitivity, never truth error or measured weather."""
from pathlib import Path
import json
import numpy as np
import model as m
P=Path(__file__).parent
R=json.loads((P/'results.json').read_text());C={r.get('case',i):r for i,r in enumerate(R['cases'])};state={}
for j,c in C.items():
 with np.load(P/c['archives'][0]['file']) as f:q,s,z=(f[k] for k in ('q','s','z'))
 mesh,*_=m.base.setup(c['config']['scenario'],c['config']['wfrac']);sig,u,T,_,W,V,D,I,_,_,L=m.q66.quantities(q,m.p,z);Ts,*_=m.ground.surface_decode(s,m.p,m.base.CS,m.base.CD);state[j]=(mesh.area/mesh.area.sum(),dict(T=T,Ts=Ts,W=W,V=V,I=I,u=u))
def comp(j,k):
 a,x=state[j];aa,y=state[k];assert np.array_equal(a,aa)
 def rms(v):return float(np.sqrt(a@((v*v).sum(axis=1) if v.ndim==2 else v*v)))
 d={key:rms(x[key]-y[key]) for key in x}
 vals={key:float(C[j]['final'][key]-C[k]['final'][key]) for key in ('vaporKg','iceKg','rmsWind')}
 vals['netTOAJ']=C[j]['history'][-1]['netTOAJ']-C[k]['history'][-1]['netTOAJ']
 return dict(case=j,reference=k,areaRMS=d,globalDelta=vals)
pairs=[(0,1),(8,9),(1,19)]
# finite order contrasts at matched dt.
for off in (0,8):
 for j in (2,3,4):pairs.append((off+j,off+1))
 for j in (6,7):pairs.append((off+j,off+5))
 for j,k in ((1,5),(2,6),(4,7)):pairs.append((off+j,off+k))
for j,k in ((13,16),(14,17),(15,18),(9,16),(10,17),(12,18),(16,17),(16,18)):pairs.append((j,k))
out=dict(scope='paired finite endpoint differences only, no continuum truth or order theorem',comparisons=[comp(j,k) for j,k in pairs if j in C and k in C])
(P/'sensitivity.json').write_text(json.dumps(out,indent=2,allow_nan=False))
print(json.dumps(out,indent=2))
