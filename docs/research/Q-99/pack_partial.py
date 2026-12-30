"""Lossless compact pieces of the actual partial year before fail-closed."""
from pathlib import Path
import numpy as np,json,hashlib,sys
P=Path(__file__).parent;keys=('Ls','columns')
def sha(x):return hashlib.sha256(x).hexdigest()
def pack():
 src=P/'failure-accepted-series.npz';d=np.load(src);m=dict(originalArchiveSha=sha(src.read_bytes()),arrays={k:dict(shape=list(d[k].shape),dtype=str(d[k].dtype),sha=sha(d[k].tobytes(order='C'))) for k in keys},chunks=[])
 for j,i in enumerate(np.array_split(np.arange(len(d['Ls'])),3),1):
  p=P/f'failure-series-part{j:02d}.npz';np.savez_compressed(p,**{k:d[k][i] for k in keys});assert p.stat().st_size<800000
  m['chunks'].append(dict(name=p.name,start=int(i[0]),endExclusive=int(i[-1]+1),bytes=p.stat().st_size,sha=sha(p.read_bytes())))
 (P/'failure-series-manifest.json').write_text(json.dumps(m,indent=2));v=verify();assert all(np.array_equal(v[k],d[k]) for k in keys);d.close();src.unlink()
def verify():
 m=json.loads((P/'failure-series-manifest.json').read_text());a={k:[] for k in keys};at=0
 for c in m['chunks']:
  p=P/c['name'];assert p.stat().st_size==c['bytes']<800000 and sha(p.read_bytes())==c['sha'] and c['start']==at
  with np.load(p) as d:
   for k in keys:a[k].append(d[k])
   assert len(d['Ls'])==c['endExclusive']-at
  at=c['endExclusive']
 d={k:np.concatenate(a[k]) for k in keys}
 for k in keys:
  s=m['arrays'][k];assert list(d[k].shape)==s['shape'] and str(d[k].dtype)==s['dtype'] and sha(d[k].tobytes(order='C'))==s['sha']
 print('verified partial exact rows',at);return d
if __name__=='__main__':
 if '--verify' in sys.argv:verify()
 else:pack()
