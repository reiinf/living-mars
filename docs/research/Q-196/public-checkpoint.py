"""Read-only public existing Q21 checkpoint artifact; verify bounded bytes and digest.
Used for local research only; no publication, no remote writes."""
from pathlib import Path
import urllib.request,json,hashlib,re
P=Path(__file__).resolve().parent;root=P.parent.parent.parent;url='https://reiinf.github.io/living-mars/data/checkpoints/';out=Path('/tmp/q196-public-checkpoint');out.mkdir(exist_ok=True);(out/'shards').mkdir(exist_ok=True)
def get(name,maxbytes):
 with urllib.request.urlopen(url+name,timeout=12) as r:b=r.read(maxbytes+1);assert r.status==200 and len(b)<=maxbytes
 return b
b=get('index.json',128*1024);v=json.loads(b);local=json.load(open(root/'data/checkpoints/index.json'));assert v['schema']=='living-mars-checkpoints-v1' and all(v[k]==local[k]for k in ('worldSha256','clockSha256','engineSha256','mathSha256')) and len(v['shards'])<=288
for d in v['shards']:
 assert re.fullmatch(r'shards/[0-9]+-[0-9a-f]{64}\.json',d['href']) and d['href']==f"shards/{d['day']}-{d['sha256']}.json" and d['bytes']<=65536
 bb=get(d['href'],65536);assert len(bb)==d['bytes'] and hashlib.sha256(bb).hexdigest()==d['sha256'];(out/d['href']).write_bytes(bb)
(out/'index.json').write_bytes(b);report=dict(url=url+'index.json',publicSHA=hashlib.sha256(b).hexdigest(),localSHA=hashlib.sha256((root/'data/checkpoints/index.json').read_bytes()).hexdigest(),generatedUtc=v['generatedUtc'],lastCompletedDay=v['lastCompletedDay'],mathSha256=v['mathSha256'],sameIdentity=True,shards=v['shards'],validatedBytes=sum(x['bytes']for x in v['shards']))
(P/'public-checkpoint.json').write_text(json.dumps(report,indent=2)+'\n');print(report)
