#!/usr/bin/env python3
"""Independent malformed input and legacy-catalogue migration tests, no live writes."""
import gzip,importlib.util,json,shutil,tempfile,warnings,zipfile
from pathlib import Path as P
import catalog as C,transport as T
A=C.A;R=C.R
def main(work,out):
 checks=[]
 def ok(name,fn):
  v=fn();checks.append({'check':name,'result':'PASS'});return v
 def no(name,fn):
  try:fn()
  except Exception as e:checks.append({'check':name,'result':'REJECTED','reason':str(e)[:200]});return
  raise AssertionError(name)
 p=work/'catalog1';m=C.read_marker(p/'marker.json');c=C.parse(p/'catalog.json.gz',m)
 last=work/'catalog8';lm=C.read_marker(last/'marker.json');lc=C.parse(last/'catalog.json.gz',lm)
 with tempfile.TemporaryDirectory(dir=work,prefix='.supplement-') as td:
  s=P(td)
  # Convert a real Q229 full ZIP into packed backup with absolutely identical Q234 payload and source.
  src=s/'old';shutil.copytree(work/'site1',src);(src/A.MARK).unlink()
  full=s/'old-full.zip';fm=A.seal(src,m['sourceCommit'],None,full);restored=s/'legacy-restored';rep=A.restore(full,fm,work/'old-base',restored)
  assert A.inventory(src)=={n:v for n,v in A.inventory(restored).items() if n!=A.MARK}
  (restored/A.MARK).unlink();converted=s/'converted';cm,report=C.seal(restored,m['sourceCommit'],None,None,converted)
  assert cm==m and (converted/'catalog.json.gz').read_bytes()==(p/'catalog.json.gz').read_bytes()
  assert {x.name:A.digest(x) for x in (converted/'packs').iterdir()}=={x.name:A.digest(x) for x in (p/'packs').iterdir()}
  ok('offline Q229 full ZIP import exactly reproduces packed catalogue and every pack',lambda:True)
  migration={'legacyArchiveBytes':full.stat().st_size,'packedBytes':report['newPackBytes']+report['catalogBytes'],'sameMarker':cm==m,'fullRestoreLeaves':rep['leafCount']}
  # Real day8 already-built site must retain exact prior day7 pins and overlap.
  p7=work/'catalog7';m7=C.read_marker(p7/'marker.json')
  p6=work/'catalog6';m6=C.read_marker(p6/'marker.json')
  latest=work/'site8';same=s/'same-latest';mm,rr=C.seal_inventory(latest,lm['sourceCommit'],m7,p7/'catalog.json.gz',same,lm['detail'],lc['inventory'])
  assert mm==lm
  ok('actual previous edition lease and exact historical overlap',lambda:True)
  no('stale earlier catalogue cannot replace current predecessor',lambda:C.seal_inventory(latest,lm['sourceCommit'],m6,p6/'catalog.json.gz',s/'bad-predecessor',lm['detail'],lc['inventory']))
  # Canonical rehashed malformed metadata must still fail schema/path/limits.
  def variant(name,mut):
   v=json.loads(json.dumps(lc));mut(v);b=gzip.compress(C.pack(v),compresslevel=6,mtime=0);q=s/(name+'.gz');q.write_bytes(b);mm=C.marker(v,C.sha(b),len(b));return q,mm
  q,mm=variant('traversal',lambda v:v['inventory'].__setitem__('../bad',{'bytes':1,'sha256':'a'*64}))
  no('rehash catalogue path traversal',lambda:C.parse(q,mm))
  def unmapped(v):v['objects'].pop(next(iter(v['objects'])))
  q,mm=variant('no-map',unmapped);no('rehash catalogue missing object mapping',lambda:C.parse(q,mm))
  def unused(v):v['packs']['f'*64]=next(iter(v['packs'].values()))
  q,mm=variant('unused',unused);no('rehash catalogue unreferenced pack',lambda:C.parse(q,mm))
  def switchlane(v):
   h=next(h for h,o in v['objects'].items() if o['lane']=='assets');v['objects'][h]['pack']=next(k for k,d in v['packs'].items() if d['lane']=='dynamic')
  q,mm=variant('lane',switchlane);no('rehash catalogue cross-lane object mapping',lambda:C.parse(q,mm))
  q=s/'bomb.gz';b=gzip.compress(b'x'*(C.CAT_RAW+1),mtime=0);q.write_bytes(b);mm={**lm,'catalogSha256':C.sha(b),'catalogBytes':len(b)}
  no('catalog decompression bound before parsing',lambda:C.parse(q,mm))
  # Forged but content-addressed malformed ZIPs (metadata and outer digest both match bytes).
  def zp(name,items):
   q=s/(name+'.zip')
   with warnings.catch_warnings():
    warnings.simplefilter('ignore')
    with zipfile.ZipFile(q,'w') as z:
     for n,b in items:A.fixedzip(z,n,b)
   return q,A.digest(q),{'bytes':q.stat().st_size,'rawBytes':sum(len(b) for _,b in items),'count':len(items),'lane':'dynamic'}
  q,h,d=zp('traversal-zip',[('../escaped',b'a')]);no('pack unsafe path with valid outer digest',lambda:list(C.pack_objects(q,h,d)))
  n='objects/'+C.sha(b'x')+'.bin';q,h,d=zp('duplicate',[(n,b'x'),(n,b'x')]);no('pack duplicate ZIP members',lambda:list(C.pack_objects(q,h,d)))
  q,h,d=zp('wrong-hash',[(n,b'y')]);no('pack object SHA mismatch despite valid outer digest',lambda:list(C.pack_objects(q,h,d)))
 # Local remote populated from exact previously created durable packs/catalogs.
 spec=importlib.util.spec_from_file_location('q241harness',C.H/'harness.py');M=importlib.util.module_from_spec(spec);spec.loader.exec_module(M)
 with tempfile.TemporaryDirectory(dir=work,prefix='.reconcile-') as td:
  remote=M.Remote(P(td)/'assets');g=T.GitHub(remote.api,remote.command,remote.get)
  for h,d in c['packs'].items():
   path=work/'remote-assets'/(h+'.zip');remote.assets[h]=path;remote.assetnames[h]='lm09-pack.zip';remote.tags[g.tag('pack',h)]=m['sourceCommit']
  remote.assets[m['catalogSha256']]=work/'remote-assets'/(m['catalogSha256']+'.gz');remote.assetnames[m['catalogSha256']]='lm09-catalog.json.gz';remote.tags[g.tag('catalog',m['catalogSha256'])]=m['sourceCommit']
  legacy=P(td)/'bootstrap-legacy';shutil.copytree(C.H.parent/'Q-210/public-checkpoint',legacy/A.Q);remote.site=legacy;remote.main=m['sourceCommit']
  ts=A.ms(m['detail']['generatedUtc'])+60000
  no('implicit empty ledger bootstrap forbidden',lambda:g.preflight(None,None,m,'advance',remote.main,ts))
  ok('explicit bootstrap verified on empty preview and exact legacy Q21',lambda:g.preflight(None,None,m,'advance',remote.main,ts,bootstrap=True))
  remote.site=work/'site1';remote.main=lm['sourceCommit']
  no('ordinary confirmation with moved production source refused',lambda:g.confirm(None,None,m,'advance',remote.main))
  k=ok('explicit reconcile already visible exact old source after main moved',lambda:g.confirm(None,None,m,'reconcile',remote.main));assert g.ledger()[1]['current']==m
  h,ld=g.ledger();ok('reconcile idempotent current confirmation',lambda:g.confirm(h,ld,m,'reconcile',remote.main));assert g.ledger()[0]==k
  # Different archive protocol cannot silently become packed live marker.
  remote.site=P(td)/'legacy-marker';remote.site.mkdir();(remote.site/A.MARK).write_bytes(C.pack(fm))
  no('old Q229 public marker needs deliberate migration',lambda:g.live())
  remote.server.shutdown()
 out.write_text(json.dumps({'status':'PASS','checks':checks,'legacyImport':migration,'realGitHubWrites':0},indent=2)+'\n')
if __name__=='__main__':
 import sys;main(P(sys.argv[1]).resolve(),P(sys.argv[2]).resolve())
