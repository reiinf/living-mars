"""Read-only actual repository Q286->Q295->Q308 fixture retention oracle.
Usage: verify-reference.py REPO SITE PRIME_POINTER. Local fixture only, not current production.
"""
import importlib.util,sys,json,tempfile,hashlib,datetime
from pathlib import Path
repo,site,pointer=map(Path,sys.argv[1:]);sys.path.insert(0,str(repo/'docs/research/Q-310'));import stage as st;from candidate import verify_release
spec=importlib.util.spec_from_file_location('retain',Path(__file__).with_name('retain-runtime.py'));m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);b=pointer.read_bytes();p,desc,inv,pool=verify_release(site,pointer,m.sha(b));base=site/'docs/research/Q-295'
# Treat actual exact fixture graph as read-only server; candidate chronology is a test control.
class Source:
 def __init__(self):self.received=0;self.paths=[]
 def get(self,k,cap,absent=False):
  x=b if k=='active.json' else (base/k).read_bytes();assert len(x)<=cap
  self.received+=len(x);self.paths.append(k);return x
s=Source();n=dict(p);n['generatedUtc']=(datetime.datetime.fromisoformat(p['generatedUtc'])+datetime.timedelta(days=1)).isoformat(timespec='milliseconds').replace('+00:00','Z');n['end']+=86400000
with tempfile.TemporaryDirectory() as td:
 target=Path(td);prior,pp,i,q=m.materialize(s,m.get_pointer(s),target,st,verify_release,n);assert pp==p and i==inv and q==pool
 dst=target/'docs/research/Q-295';expected={p['release']+'/'+k:v for k,v in inv.items()}|{'pool/'+k:v for k,v in pool.items()};assert st.files(dst)==expected
 for k,v in expected.items():assert (dst/k).read_bytes()==(base/k).read_bytes()
 print(json.dumps({'status':'PASS','scope':'actual committed Q286 normalized local reference; not deployed, new chronology test control','sourceCommit':desc['sourceCommit'],'release':p['release'],'pointerSHA':m.sha(b),'retainedDescriptorFiles':len(inv),'retainedPoolFiles':len(pool),'retainedBytes':sum(v['bytes'] for v in expected.values()),'uniquePathsFetched':len(set(s.paths)),'exactInventory':st.metrics(expected)},indent=2))
