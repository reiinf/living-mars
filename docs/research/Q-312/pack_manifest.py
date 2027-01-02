from pathlib import Path
import json,hashlib
P=Path(__file__).parent.resolve();root=P.parents[2];sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
src=P.parent/'Q-303';old=json.loads((src/'sources.json').read_text())
for path,h in old.items():assert sha(root/path)==h,path
for name in ['manifest.json','sources.json','continue-index.json','continue-sol12.npz','dip-sensitivity.json','dip-sensitivity.npz']:
 p=src/name;old[str(p.relative_to(root))]=sha(p)
(P/'sources.json').write_text(json.dumps(old,indent=2,sort_keys=True))
manifest={p.name:sha(p)for p in P.iterdir()if p.is_file()and p.name!='manifest.json'and p.suffix not in('.tmp','.pyc')}
assert all((P/k).stat().st_size<800000 for k in manifest),[(k,(P/k).stat().st_size)for k in manifest if (P/k).stat().st_size>=800000]
(P/'manifest.json').write_text(json.dumps(manifest,indent=2,sort_keys=True))
print('manifest',len(manifest)+1)
