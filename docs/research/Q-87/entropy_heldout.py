"""Entropy-admissible counterpart of heldout Q81 archive test."""
import heldout as h, entropy_adjust as e, json,numpy as np,hashlib
from pathlib import Path
P=Path(__file__).parent
B,s=e.adjust(h.A,h.gamma)
a=e.m.entropy_column(B,h.gamma)-e.m.entropy_column(h.A,h.gamma)
sn,T,ps,pi,pc,pu,nc,col=e.m.vars(B,h.gamma);z,*_=e.m.geometry(B,h.gamma);low=nc[:,0].reshape(-1,h.n)/.043;c=col.reshape(-1,h.n)/.043
w=np.broadcast_to(h.W,h.Frost.shape)
regions=[]
for name,mask in [('N',h.lat>=50),('S',h.lat<=-50)]:
 wt=w*((h.Frost>1)&mask);regions.append(dict(pole=name,surfacePeakEF=float(low[wt>0].max()),paired=float(wt[(low>=6)&(low<=9)&(c>=1)&(c<=2)&(z.reshape(-1,h.n)<2000)].sum()/wt.sum())))
out=dict(sourceSha=hashlib.sha256((P/'entropy_adjust.py').read_bytes()).hexdigest(),heldoutSha=hashlib.sha256((P/'heldout.py').read_bytes()).hexdigest(),stats=s,regions=regions,rows=len(B),minColumnEntropy=float(a.min()),maxPressureChange=float(np.max(abs(ps.reshape(-1,h.n)-h.Pt))),note='Q81 asymmetric frozen archived packet/heat adjustment; no surface equilibration.')
(P/'entropy-heldout.json').write_text(json.dumps(out,indent=2));print(out)
