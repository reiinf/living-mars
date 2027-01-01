from pathlib import Path
import hashlib,json
P=Path(__file__).parent.resolve();root=P.parents[2]
def sh(p):return hashlib.sha256(p.read_bytes()).hexdigest()
old=json.loads((P.parent/'Q-263/sources.json').read_text())
for k,v in old.items():assert sh(root/k)==v,k
for p in (P.parent/'Q-263').iterdir():
 if p.is_file():old[str(p.relative_to(root))]=sh(p)
(P/'sources.json').write_text(json.dumps(old,indent=2,sort_keys=True))
manifest={p.name:sh(p) for p in P.iterdir() if p.is_file() and p.name!='manifest.json' and p.suffix not in ('.tmp','.pyc')}
assert all((P/k).stat().st_size<800000 for k in manifest),[(k,(P/k).stat().st_size)for k in manifest if (P/k).stat().st_size>=800000]
(P/'manifest.json').write_text(json.dumps(manifest,indent=2,sort_keys=True))
