"""Read-only final package/source SHA verification."""
from pathlib import Path
import json,hashlib
P=Path(__file__).parent.resolve();root=P.parents[2];sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
m=json.loads((P/'manifest.json').read_text());s=json.loads((P/'sources.json').read_text());n=0
assert set(m)=={p.name for p in P.iterdir()if p.is_file()and p.name!='manifest.json'and p.suffix not in('.tmp','.pyc')};n+=1
for k,h in m.items():assert sha(P/k)==h and (P/k).stat().st_size<800000;n+=2
for k,h in s.items():assert sha(root/k)==h;n+=1
print('PASS',n,'manifest and source SHA checks')
