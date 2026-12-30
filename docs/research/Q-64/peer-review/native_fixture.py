"""Small actual Q52 fixture native reference (two fixed steps, not full benchmark)."""
from pathlib import Path
import numpy as np,sys,json,hashlib
P=Path(__file__).resolve().parents[2];sys.path.insert(0,str(P/'Q-58'))
import model as m
out={}
for site in ('valles','hellas'):
 with np.load(P/'Q-52'/f'{site}-reference.npz') as x:
  g=m.q48.Grid(x['z'],x['area'],x['dx'],float(x['dy']))
  r=m.Solver(g,x['initial']).run(duration=.9375,dt=.46875,record=2,mask=x['mask'])
  out[site]=dict(two_step_sha=hashlib.sha256(r['final'].astype('<f8').tobytes()).hexdigest(),final_archive_sha=hashlib.sha256(x['final'].astype('<f8').tobytes()).hexdigest(),reference_npz_sha=hashlib.sha256((P/'Q-52'/f'{site}-reference.npz').read_bytes()).hexdigest())
(Path(__file__).parent/'native-fixture.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print(out)
