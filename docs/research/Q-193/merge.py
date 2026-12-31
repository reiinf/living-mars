"""Combine independently executed cases, with durable per-case provenance."""
from pathlib import Path
import json,sys,hashlib
P=Path(__file__).resolve().parent
def read(p):return json.loads(Path(p).read_text())
if __name__=='__main__':
 # Explicit lists permit independently parallel runs, then immutable result.
 files=sys.argv[1].split(',');qa=sys.argv[2].split(',');out={};checks=0;worst=0.;metrics={}
 for f in files:
  r=read(f)
  for c in r['cases']:
   if c['name'] in out:assert c==out[c['name']]
   out[c['name']]=c
 for f in qa:
  r=read(f);checks+=r['assertions'];worst=max(worst,r['maxScaledDifference'])
  for k,v in r['cases'].items():assert k not in metrics;metrics[k]=v
 assert set(out)==set(metrics),(out.keys(),metrics.keys())
 for c in out.values():
  for f in c['files']:
   z=P/f['name'];assert z.stat().st_size==f['bytes']<=800000;assert hashlib.sha256(z.read_bytes()).hexdigest()==f['sha256']
 for f,h in read(P/'sources.json').items():assert hashlib.sha256((P.parent/f).read_bytes()).hexdigest()==h
 (P/'results.json').write_text(json.dumps(dict(cases=list(out.values()),modelSHA=hashlib.sha256((P/'model.py').read_bytes()).hexdigest()),indent=2,allow_nan=False)+'\n')
 (P/'verification.json').write_text(json.dumps(dict(assertions=checks,maxScaledDifference=worst,cases=metrics),indent=2)+'\n')
