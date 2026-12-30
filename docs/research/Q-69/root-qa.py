"""Coordinator independent check of actual archived fields and finite donor events."""
from pathlib import Path
import numpy as np,json,hashlib
P=Path(__file__).resolve().parent
j=json.loads((P/'results.json').read_text())
out={}
for site,s in j.items():
 p=P/(site+'-source-reference.npz')
 assert hashlib.sha256(p.read_bytes()).hexdigest()==s['source_checkpoint_sha256']
 with np.load(p) as z:
  a,b,c=[z[k] for k in ('full','dynamic','static_negative')]
  assert np.array_equal(a,b) and not np.array_equal(a,c)
  assert np.all(a>=0) and np.all(c>=0) and np.isfinite(a).all()
  delta=float(np.sum(abs(a-c)))
  assert abs(delta-s['difference_from_static_L1_m3'])<1e-8
  assert abs(np.sum(a,dtype=np.longdouble)-np.sum(c,dtype=np.longdouble))<1e-8
  assert np.all(z['donor_final']==0)
  event=s['dynamic']['events']
  src=float(sum(x['debit_m3'] for x in event))
  credit=float(sum(x['credit_m3'] for x in event))
  assert abs(src-600)<1e-8 and abs(src-credit)<1e-8
  h=s['dynamic']['face_history'];faces=[r['retained_faces'] for r in h]
  assert all(q>=p for p,q in zip(faces,faces[1:]))
  assert faces[-1]>faces[0]
  out[site]=dict(fieldEquality=True,staticL1=delta,debit=src,credit=credit,faceStart=faces[0],faceFinal=faces[-1])
print(json.dumps(out,indent=2,allow_nan=False))
