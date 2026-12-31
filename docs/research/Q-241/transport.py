#!/usr/bin/env python3
"""Inactive GitHub transport; injection seams only for local harness, no calls on import."""
import base64,json,os,subprocess,tempfile
from pathlib import Path as P
import catalog as C
A=C.A;req=C.req
REPO='reiinf/living-mars';REF='heads/lm09-packed-confirmed'
# Reuse reviewed Q229 transport for actual endpoint and HTTP budgets.
import importlib.util,sys
sys.path.insert(0,str(C.H.parent/'Q-229'))
spec=importlib.util.spec_from_file_location('q229remote',C.H.parent/'Q-229/remote.py');G=importlib.util.module_from_spec(spec);spec.loader.exec_module(G)
class GitHub:
 def __init__(self,api=G.api,command=subprocess.run,get=G.get_page):self.api=api;self.command=command;self.get=get
 def matching(self,ref):
  a=[x for x in self.api('git/matching-refs/'+ref) if x['ref']=='refs/'+ref];req(len(a)<=1,'ambiguous git ref');return a[0]['object']['sha'] if a else None
 def gitref(self,ref):return self.api('git/ref/'+ref)['object']['sha']
 def ledger(self):
  h=self.matching(REF)
  if not h:return None,None
  x=self.api('contents/confirmed.json?ref='+h);req(x['encoding']=='base64' and x['size']<=32768,'ledger bytes')
  b=base64.b64decode(x['content']);req(len(b)==x['size'],'ledger length')
  v=json.loads(b);req(set(v)=={'schema','current','previous'} and v['schema']=='living-mars-packed-confirmed-v1','ledger shape')
  C.validate_marker(v['current']);
  if v['previous']:C.validate_marker(v['previous'])
  return h,v
 def cas(self,expected,old,m):
  req(self.ledger()==(expected,old),'ledger changed before commit')
  x={'schema':'living-mars-packed-confirmed-v1','current':m,'previous':old['current'] if old else None}
  blob=self.api('git/blobs','POST',{'content':base64.b64encode(C.pack(x)).decode(),'encoding':'base64'})['sha']
  tree=self.api('git/trees','POST',{'tree':[{'path':'confirmed.json','mode':'100644','type':'blob','sha':blob}]})['sha']
  commit=self.api('git/commits','POST',{'message':'Confirm observed LM09 packed archive '+m['catalogSha256'],'tree':tree,'parents':[expected] if expected else []})['sha']
  if expected:self.api('git/refs/'+REF,'PATCH',{'sha':commit,'force':False})
  else:self.api('git/refs','POST',{'ref':'refs/'+REF,'sha':commit})
  req(self.ledger()==(commit,x),'CAS confirmation');return commit
 def tag(self,kind,h):return 'lm09-'+kind+'-'+h
 def asset(self,kind,h,n,source,out):
  req(kind in ('pack','catalog') and C.HEX.fullmatch(h) and type(n)==int and 0<n<=(C.PACK_MAX if kind=='pack' else C.CAT_MAX) and not out.exists(),'asset request')
  tag=self.tag(kind,h);ref=self.api('git/ref/tags/'+tag)['object'];req(C.GIT.fullmatch(ref['sha']) and (source is None or ref['sha']==source),'exact catalog source tag')
  # Pack bytes are source-independent: catalogue rather than pack tag binds source.
  v=self.api('releases/tags/'+tag);req(v['tag_name']==tag and not v['draft'],'release shape')
  name='lm09-pack.zip' if kind=='pack' else 'lm09-catalog.json.gz'
  assets=[a for a in v['assets'] if a['name']==name];req(len(assets)==1,'unique named asset')
  a=assets[0];req(a['state']=='uploaded' and a['size']==n and a.get('digest')=='sha256:'+h,'remote asset metadata digest')
  self.command(['gh','release','download',tag,'--repo',REPO,'--pattern',name,'--output',str(out)],check=True,timeout=180)
  req(out.is_file() and out.stat().st_size==n and A.digest(out)==h,'remote asset exact length/digest')
 def upload(self,kind,h,path,source):
  n=path.stat().st_size;req(A.digest(path)==h,'local immutable asset digest')
  tag=self.tag(kind,h);name='lm09-pack.zip' if kind=='pack' else 'lm09-catalog.json.gz'
  if self.matching('tags/'+tag) is None:
   # gh '#label' does not rename asset; copy canonical filename in private scratch.
   with tempfile.TemporaryDirectory() as td:
    import shutil
    p=P(td)/name;shutil.copyfile(path,p)
    self.command(['gh','release','create',tag,str(p),'--repo',REPO,'--target',source,'--title',tag,'--notes','LM-09 immutable recovery asset, not a publication confirmation.','--prerelease','--latest=false'],check=True,timeout=180)
  # No clobber and no automatic deletion.
 def download_catalog(self,m,out):
  C.validate_marker(m);self.asset('catalog',m['catalogSha256'],m['catalogBytes'],m['sourceCommit'],out);return C.parse(out,m)
 def get_pack(self,h,d,out):self.asset('pack',h,d['bytes'],None,out)
 def validate_remote(self,m):
  with tempfile.TemporaryDirectory() as td:
   t=P(td);c=self.download_catalog(m,t/'catalog.json.gz');seen=set()
   for h,d in c['packs'].items():
    p=t/(h+'.zip');self.get_pack(h,d,p);needed={o for o,v in c['objects'].items() if v['pack']==h}
    got={o for o,b in C.pack_objects(p,h,d,needed)};req(got==needed,'missing object readback');seen|=got;p.unlink()
   req(seen==set(c['objects']),'remote catalog pack binding')
  return True
 def publish(self,local):
  m=C.read_marker(local/'marker.json');c=C.parse(local/'catalog.json.gz',m)
  with tempfile.TemporaryDirectory() as td:
   t=P(td)
   # Every pack connected to this catalog is read back before the catalog becomes available.
   for h,d in c['packs'].items():
    p=local/'packs'/(h+'.zip')
    if p.exists():self.upload('pack',h,p,m['sourceCommit'])
    read=t/(h+'.zip');self.get_pack(h,d,read)
    needed={o for o,v in c['objects'].items() if v['pack']==h};req({o for o,b in C.pack_objects(read,h,d,needed)}==needed,'pack readback');read.unlink()
   self.upload('catalog',m['catalogSha256'],local/'catalog.json.gz',m['sourceCommit'])
   self.download_catalog(m,t/'catalog.json.gz')
  return m
 def live(self):
  b=self.get(A.MARK,32768,True)
  if b is None:return None
  m=C.validate_marker(json.loads(b));req(C.pack(m)==b,'public packed marker canonical');return m
 def verify_live(self,m):
  req(self.live()==m,'public marker not target');d=m['detail']
  def check(n,h,limit):
   b=self.get(n,limit);req(C.sha(b)==h,'public digest '+n);return b
  p=json.loads(check(A.V+'active.json',d['pointerSha256'],4096));req(p['active']==d['active'],'active pointer')
  rel=A.V+'releases/'+d['active']+'/'
  desc=json.loads(check(rel+'release.json',d['active'],768*1024));req(desc['sourceCommit']==m['sourceCommit'] and desc['identity']==d['identity'],'public source identity')
  for n in ('index.html','src/static-adapter.js','data/snapshots/manifest.json','data/snapshots/rollups/manifest.json'):
   v=desc['files'][n];check(rel+n,v['sha256'],v['bytes'])
  x=json.loads(check(A.Q+'index.json',d['checkpoint']['indexSha256'],131072))
  for f in x['shards']:check(A.Q+f['href'],f['sha256'],f['bytes'])
  req(self.live()==m,'public marker changed midread')
  return True
 def preflight(self,expected,prior,m,operation,source,now,bootstrap=False):
  h,ld=self.ledger();req(h==expected and (ld['current'] if ld else None)==prior,'ledger lease')
  req(bootstrap==(prior is None),'explicit first bootstrap or existing confirmed state')
  lm=self.live();finger=C.sha(C.pack(lm)) if lm else None
  req(self.api('pages')['build_type']=='workflow' and self.gitref('heads/main')==source,'Pages/source changed')
  if prior:self.verify_live(prior)
  else:
   req(lm is None and self.get(A.V+'active.json',4096,True) is None,'bootstrap only empty preview')
   ix=json.loads(self.get(A.Q+'index.json',131072));c=m['detail']['checkpoint']
   req(ix['schema']=='living-mars-checkpoints-v1' and ix['worldSha256']==c['worldSha256'] and ix['lastCompletedDay']<=c['lastCompletedDay'] and A.ms(ix['generatedUtc'])<=A.ms(c['generatedUtc']),'bootstrap legacy regression')
  r=C.guard(m,prior,source,now,finger,operation)
  if operation=='rollback':req(ld and ld['previous']==m,'rollback must be confirmed previous')
  req(self.ledger()[0]==expected and self.gitref('heads/main')==source and self.live()==lm,'lease changed while checking')
  return r
 def confirm(self,expected,old,m,operation,source):
  prior=old['current'] if old else None
  req(self.ledger()==(expected,old) and self.gitref('heads/main')==source,'confirmation lease')
  if operation=='rollback' or operation=='reconcile' and old and m==old['previous']:
   req(old and old['previous']==m and prior['predecessor']==C.sha(C.pack(m)),'explicit immediate rollback')
  elif operation=='reconcile' and m==prior:
   pass
  elif operation in ('advance','reconcile'):
   # Already deployed: chronological/source checks, but not freshness (confirmation may be delayed).
   req(m['predecessor']==(C.sha(C.pack(prior)) if prior else None) and (operation=='reconcile' or m['sourceCommit']==source),'confirmation source/predecessor')
   if prior:
    a=prior['detail'];b=m['detail'];req(a['identity']==b['identity'] and a['checkpoint']['worldSha256']==b['checkpoint']['worldSha256'] and A.ms(b['generatedUtc'])>A.ms(a['generatedUtc']) and b['coverageEndMs']>=a['coverageEndMs'] and b['checkpoint']['lastCompletedDay']>=a['checkpoint']['lastCompletedDay'] and A.ms(b['checkpoint']['generatedUtc'])>=A.ms(a['checkpoint']['generatedUtc']),'confirmation identity/history')
  else:raise ValueError(operation)
  self.verify_live(m);self.validate_remote(m);self.verify_live(m)
  req(self.gitref('heads/main')==source,'source moved during confirmation')
  return expected if m==prior else self.cas(expected,old,m)
