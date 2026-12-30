"""Lossless compact chunks of asymmetric Q81 series; verify array identity."""
from pathlib import Path
import hashlib,json,sys
import numpy as np
P=Path(__file__).resolve().parent
KEYS=('Ls','columns','capE15','globalPressurePa')
def sha(x):return hashlib.sha256(x).hexdigest()
def pack():
 src=P/'asymmetric-series.npz';raw=src.read_bytes();data=np.load(src);manifest=dict(originalArchiveSha=sha(raw),arrays={k:dict(shape=list(data[k].shape),dtype=str(data[k].dtype),sha=sha(data[k].tobytes(order='C'))) for k in KEYS},chunks=[])
 rows=len(data['Ls']);blocks=np.array_split(np.arange(rows),6)
 for i,ix in enumerate(blocks,1):
  path=P/f'asymmetric-series-part{i:02d}.npz';np.savez_compressed(path,**{k:data[k][ix] for k in KEYS});assert path.stat().st_size<800000
  manifest['chunks'].append(dict(name=path.name,start=int(ix[0]),endExclusive=int(ix[-1]+1),firstLs=float(data['Ls'][ix[0]]),lastLs=float(data['Ls'][ix[-1]]),bytes=path.stat().st_size,sha=sha(path.read_bytes())))
 (P/'asymmetric-series-manifest.json').write_text(json.dumps(manifest,indent=2));rest=verify()
 assert all(np.array_equal(rest[k],data[k]) for k in KEYS);data.close();src.unlink();print('Lossless split',len(blocks),'parts')
def verify():
 j=json.loads((P/'asymmetric-series-manifest.json').read_text());all={k:[] for k in KEYS};at=0
 for c in j['chunks']:
  path=P/c['name'];assert path.stat().st_size==c['bytes']<800000 and sha(path.read_bytes())==c['sha'];assert c['start']==at
  with np.load(path) as a:
   assert len(a['Ls'])==c['endExclusive']-at
   for k in KEYS:all[k].append(a[k])
  at=c['endExclusive']
 out={k:np.concatenate(all[k]) for k in KEYS}
 for k in KEYS:
  a=out[k];o=j['arrays'][k];assert list(a.shape)==o['shape'] and str(a.dtype)==o['dtype'] and sha(a.tobytes(order='C'))==o['sha']
 print('Verified exact arrays',at,'rows');return out
if __name__=='__main__':
 if '--verify' in sys.argv:verify()
 else:pack()
