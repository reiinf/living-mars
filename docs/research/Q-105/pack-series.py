"""Lossless compact archive of actual no-eddy trajectory. Selection explicit:
full model result -> final year's Ls-sorted rows; failure -> actual partial year
chronological rows; checkpoint -> actual completed prefix only."""
from pathlib import Path
import numpy as np,json,hashlib,sys
P=Path(__file__).parent
def sha(x):return hashlib.sha256(x).hexdigest()
def pack(mode):
 mapping={'complete':'adjusted-series.npz','failure':'failure-accepted-series.npz','checkpoint':'checkpoint-series.npz'}
 src=P/mapping[mode]
 with np.load(src) as z:
  keys=tuple(z.files);d={k:z[k] for k in keys}
 m=dict(mode=mode,ordering='Ls sorted' if mode=='complete' else 'chronological',originalArchiveSha=sha(src.read_bytes()),arrays={k:dict(shape=list(d[k].shape),dtype=str(d[k].dtype),sha=sha(d[k].tobytes(order='C'))) for k in keys},chunks=[])
 for j,i in enumerate(np.array_split(np.arange(len(d['Ls'])),int(np.ceil(len(d['Ls'])/200))),1):
  p=P/f'season-series-part{j:02d}.npz';np.savez_compressed(p,**{k:d[k][i] for k in keys});assert p.stat().st_size<800000
  m['chunks'].append(dict(name=p.name,start=int(i[0]),endExclusive=int(i[-1]+1),bytes=p.stat().st_size,sha=sha(p.read_bytes())))
 (P/'season-series-manifest.json').write_text(json.dumps(m,indent=2));v=verify();assert all(np.array_equal(v[k],d[k]) for k in keys)
 print('Packed',mode,len(v['Ls']),'exact rows')
def verify():
 m=json.loads((P/'season-series-manifest.json').read_text());keys=tuple(m['arrays']);a={k:[] for k in keys};at=0
 for c in m['chunks']:
  p=P/c['name'];assert p.stat().st_size==c['bytes']<800000 and sha(p.read_bytes())==c['sha'] and c['start']==at
  with np.load(p) as d:
   for k in keys:a[k].append(d[k])
   assert len(d['Ls'])==c['endExclusive']-at
  at=c['endExclusive']
 d={k:np.concatenate(a[k]) for k in keys}
 for k in keys:
  s=m['arrays'][k];assert list(d[k].shape)==s['shape'] and str(d[k].dtype)==s['dtype'] and sha(d[k].tobytes(order='C'))==s['sha']
 print('verified exact rows',at);return d
if __name__=='__main__':
 if '--verify' in sys.argv:verify()
 else:pack(sys.argv[1])
