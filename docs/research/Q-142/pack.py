"""Lossless fixture packaging, deterministic gzip; per-array identities retained."""
from pathlib import Path
import gzip,json,hashlib
P=Path(__file__).resolve().parent
def sha(x):return hashlib.sha256(x).hexdigest()
M=json.loads((P/'manifest.json').read_text())
def pack(name,meta,compress=True):
 raw=bytearray()
 for row in meta:
  p=P/row['file'];b=p.read_bytes();assert len(b)==row['bytes'] and sha(b)==row['sha256'];row['pack']=name;row['offset']=len(raw);raw.extend(b)
 p=P/name;p.write_bytes(gzip.compress(raw,compresslevel=9,mtime=0) if compress else raw);assert p.stat().st_size<800000
 for row in meta:(P/row['file']).unlink()
 return dict(file=name,bytes=p.stat().st_size,sha256=sha(p.read_bytes()),rawBytes=len(raw),gzip=compress)
if 'packs' not in M:
 M['packs']=[pack('tables.bin',list(M['table'].values()),False)]
 for c in M['cases']:M['packs'].append(pack(c['name']+'-fixture.gz',[c[k]for k in ('input','output','diagnostic')if k in c]))
 (P/'manifest.json').write_text(json.dumps(M,indent=2,allow_nan=False)+'\n')
R=[]
for c in M['cases']:
 rows=[]
 for kind in ('js','jsdiag') if 'diagnostic'in c else ('js',):
  p=P/(c['name']+'-'+kind+'.bin');b=p.read_bytes();rows.append(dict(file=p.name,bytes=len(b),sha256=sha(b)))
 R.append(dict(name=c['name'],arrays=rows,pack=pack(c['name']+'-worker.gz',rows)))
(P/'worker-packs.json').write_text(json.dumps(R,indent=2)+'\n')
