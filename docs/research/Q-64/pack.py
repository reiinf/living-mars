"""Generate disposable little-endian fixture from exact archived Q52 NPZ."""
from pathlib import Path
import numpy as np,sys,hashlib,struct
HERE=Path(__file__).resolve().parent
EXPECTED={'valles':'e23f22dba0e9f28debb7ceefe93488459baa5c2a5c985e1d7cadbe427493b5ca','hellas':'7a87fdf8e1e603e2e9207da9699fb5d8a6009ac63a593fca249c2dcc714ebb7b'}
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
for site,h in EXPECTED.items():
    p=HERE.parent/'Q-52'/(site+'-reference.npz');assert hashlib.sha256(p.read_bytes()).hexdigest()==h
    with np.load(p) as x:
        rows,cols=x['z'].shape
        raw=struct.pack('<8sIId',b'LMQ64V1\0',rows,cols,float(x['dy']))
        for k in ('z','area','dx','initial','final'):raw+=x[k].astype('<f8').tobytes()
        raw+=x['mask'].astype('u1').tobytes()
    (out/(site+'.bin')).write_bytes(raw)
    print(site,len(raw),hashlib.sha256(raw).hexdigest())
