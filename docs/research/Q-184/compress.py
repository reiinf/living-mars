"""Lossless compress test fixtures; production derived binary unchanged."""
from pathlib import Path
import gzip,hashlib,json
P=Path(__file__).resolve().parent
def sha(x):return hashlib.sha256(x).hexdigest()
def compress(r):
 if r.get('gzip'):return
 p=P/r['file'];raw=p.read_bytes();assert len(raw)==r['bytes']and sha(raw)==r['sha256'];b=gzip.compress(raw,compresslevel=9,mtime=0);q=p.with_suffix(p.suffix+'.gz');q.write_bytes(b);assert gzip.decompress(b)==raw;r.update(file=q.name,rawBytes=len(raw),rawSHA=sha(raw),bytes=len(b),sha256=sha(b),gzip=True);p.unlink()
m=json.load(open(P/'manifest.json'))
for c in m['cases']:
 compress(c['input'])
 for r in c['refs']:compress(r)
(P/'manifest.json').write_text(json.dumps(m,indent=2)+'\n')
f=json.load(open(P/'fallback.json'))
for r in f:compress(r)
(P/'fallback.json').write_text(json.dumps(f,indent=2)+'\n')
