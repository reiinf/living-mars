"""Independent same-air gas-only comparison, even on positive-ice columns."""
from pathlib import Path
import hashlib,json,numpy as np
import coupled as K
P=Path(__file__).resolve().parent;C=K.O.q125();m,z,*_=K.C.q101.inputs();worst=0.;rows=0;files={}
for path in sorted(list(P.glob('*step*.npz'))+list(P.glob('*last*.npz'))):
 f=np.load(path);q=f['q0']+f['mix_dq']+f['fall_dq'];_,g=K.K.K.geom(q,z);Ts,*_=K.C.ground.surface_decode(f['s0'],K.p,K.C.CS,K.C.CD);files[path.name]=hashlib.sha256(path.read_bytes()).hexdigest()
 for i in np.flatnonzero(f['optActive']):
  a,b,c,_=K.C.q101.moist_lw(float(Ts[i]),g['T'][i],q[i]);d,e,h,_=C.lw(float(Ts[i]),g['T'][i],q[i],False);worst=max(worst,float(np.max(abs(np.r_[a,b,c]-np.r_[d,e,h]))));rows+=1
assert worst<1e-10
(P/'gas-baseline.txt').write_text(json.dumps(dict(rows=rows,maxGasOnlyFluxDifferenceWm2=worst,archiveSHA=files),indent=2)+'\n');print(rows,worst)
