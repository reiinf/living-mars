"""Small fault-injection fixtures in addition to full exact HEAD experiment."""
import json,tempfile,pathlib,os,shutil
import stage as s
from pathlib import Path
N=0;failures=[]
def ok(v,m):
 global N
 assert v,m;N+=1
def reject(fn,m):
 try:fn()
 except (ValueError,OSError,RuntimeError):ok(True,m);failures.append(m)
 else:raise AssertionError(m)
def fault(name):
 def h(x):
  if x==name:raise OSError('injected '+name)
 return h
with tempfile.TemporaryDirectory() as td:
 p=Path(td);old=p/'old';old.mkdir();src=p/'src';src.mkdir();gens=p/'gens';gens.mkdir()
 for k,b in {'index.html':b'original','style.css':b'asset','docs/research/old/raw.npz':b'proof'}.items():
  f=old/k;f.parent.mkdir(parents=True,exist_ok=True);f.write_bytes(b)
 oi=s.files(old)
 for k,b in {'index.html':b'new','legacy-index.html':b'original','docs/research/Q-308/view/index.html':b'candidate'}.items():
  f=src/k;f.parent.mkdir(parents=True,exist_ok=True);f.write_bytes(b)
 si=s.files(src)
 for n,r,z in [(719999999,False,False),(720000000,True,False),(900000000,True,False),(900000001,True,True)]:
  m=s.metrics({'x':{'bytes':n}});ok(m['review']==r and m['stop']==z,'budget boundary')
 ptr={'generatedUtc':'2027-01-03T05:24:00.000Z','end':1799059020000}
 ok(s.clock_ready(ptr,ptr['generatedUtc'])==1798953840000,'current boundary')
 reject(lambda:s.clock_ready(ptr,'2027-01-02T05:24:00.000Z'),'future candidate not ready')
 reject(lambda:s.clock_ready(ptr,'2027-01-05T05:24:00.000Z'),'expired candidate not ready')
 for name in ['after_overlay_file','before_seal','after_seal']:
  target=p/'fault';reject(lambda:s.overlay(old,oi,src,si,target,fault(name)),name);ok(not target.exists() and s.files(old)==oi,'atomic stage cleanup')
 changed=dict(si);changed['style.css']={'bytes':1,'sha256':'x'};reject(lambda:s.overlay(old,oi,src,changed,p/'fault'),'old asset mutation')
 changed=dict(si);changed.pop('legacy-index.html');reject(lambda:s.overlay(old,oi,src,changed,p/'fault'),'missing legacy')
 changed=dict(si);changed['../x']={'bytes':1,'sha256':'x'};reject(lambda:s.overlay(old,oi,src,changed,p/'fault'),'path traversal')
 changed=dict(si);changed['index.html']={'bytes':1,'sha256':'x'};reject(lambda:s.overlay(old,oi,src,changed,p/'fault'),'bad source pin')
 sy=p/'sy';sy.mkdir();(sy/'link').symlink_to(old/'index.html');reject(lambda:s.files(sy),'symlink')
 (sy/'link').unlink();os.link(old/'index.html',sy/'hard');reject(lambda:s.files(sy),'hardlink');(sy/'hard').unlink()
 new=p/'new';ni=s.overlay(old,oi,src,si,new);ok(s.files(new)==ni,'new all bytes')
 oldp=s.seal(gens,old,oi,{'type':'old'});newp=s.seal(gens,new,ni,{'type':'new'})
 active=p/'current.json';s.atomic(active,s.canonical(oldp))
 ok(s.switch(active,gens,newp,fault('before_replace'))=='retained-old' and json.loads(active.read_bytes())==oldp,'before rename retained')
 ok(s.switch(active,gens,newp,fault('after_replace'))=='committed-after-reconcile' and json.loads(active.read_bytes())==newp,'after rename reconciled')
 ok(s.switch(active,gens,oldp,fault('after_dirsync'))=='committed-after-reconcile' and json.loads(active.read_bytes())==oldp,'after fsync reconciled')
 real=s.fsync_dir
 try:
  s.fsync_dir=lambda p: (_ for _ in ()).throw(OSError('persistent actual dirsync failure'))
  ok(s.switch(active,gens,newp)=='durability-uncertain-new-visible' and json.loads(active.read_bytes())==newp,'persistent directory fsync ambiguous visible')
 finally:s.fsync_dir=real
 ok(s.switch(active,gens,oldp)=='committed' and json.loads(active.read_bytes())==oldp,'rollback')
 # Simulate candidate lost/corrupt, must retain old exact pointer.
 bad=gens/newp['generation']/'site/index.html';before=bad.read_bytes();bad.write_bytes(b'changed')
 reject(lambda:s.switch(active,gens,newp),'corrupt candidate');ok(json.loads(active.read_bytes())==oldp,'old on corrupt')
 bad.write_bytes(before);ok(s.verify_generation(gens,newp,ni)['inventory']==s.metrics(ni),'restored verified')
 manifest=gens/newp['generation']/'manifest.json';manifest.write_bytes(b'{}')
 reject(lambda:s.switch(active,gens,newp),'corrupt immutable descriptor');ok(json.loads(active.read_bytes())==oldp,'old on descriptor corruption')
 print(json.dumps({'checks':N,'rejections':failures},indent=2))
