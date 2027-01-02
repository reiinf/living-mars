"""Build the minimal Q308 shell + Q295 immutable runtime overlay from trusted
local receipt pins, retaining both release packet sets. No raw proof bytes."""
from stage import *
import gzip
def verify_release(site,pointer,expected_sha):
 b=raw(pointer);need(sha(b)==expected_sha,'pointer receipt pin');p=json.loads(b)
 need(p['schema']=='living-mars-active-release-v1' and re.fullmatch('ed-[0-9a-f]{64}',p['release']) and p['release']=='ed-'+p['descriptorSha256'],'pointer identity')
 base=site/'docs/research/Q-295';dpath=base/p['release'];rawdesc=raw(dpath/'release.json');need(sha(rawdesc)==p['descriptorSha256'],'release descriptor pin');d=json.loads(rawdesc)
 need(d['schema']=='living-mars-rollover-release-v1' and d['workerProtocol']=='living-mars-current-prime-v1' and d['identity']==p['identity'] and d['generatedUtc']==p['generatedUtc'] and d['coverage']['endUtcMs']==p['end'],'release semantic pin')
 inv={}
 for f in d['files']:
  k=name(f['path']);need(k not in inv,'duplicate descriptor path');v=pin(dpath/k);need(v==dict(bytes=f['bytes'],sha256=f['sha256']),'descriptor file pin '+k);inv[k]=v
 inv['release.json']=pin(dpath/'release.json');need(files(dpath)==inv,'release unexpected file')
 # Transport exact bytes are descriptor-pinned and its literal JSON is also
 # independently linked by SHA. Validate all referenced shared pool bytes.
 r=raw(dpath/'src/transport-pin.mjs');prefix=b'export const TRANSPORT=Object.freeze(';suffix=b');\n'
 need(r.startswith(prefix) and r.endswith(suffix),'transport literal form');tb=r[len(prefix):-len(suffix)];need(sha(tb)==d['transportSha256'],'transport pin');t=json.loads(tb)
 need(t['poolSchema']=='living-mars-shared-pool-v1' and t['identity']==p['identity'] and t['sourceCommit']==d['sourceCommit'] and t['projectedRowsSha256']==d['projectedRowsSha256'] and t['end']==p['end'],'transport structure')
 pool={}
 for a in [t['boot'],*t['shards'],*t['groups']]:
  k=name(a['file']);need(bool(re.fullmatch(r'(?:boot|daily|group)-[a-f0-9]{64}\.bin',k)) and k.split('-',1)[1][:-4]==a['sha256'],'pool path/digest');v=pin(base/'pool'/k);need(v==dict(bytes=a['bytes'],sha256=a['sha256']),'pool byte pin');need(k not in pool or pool[k]==v,'pool collision');pool[k]=v
 bp=t['boot'];need(type(bp['rawBytes']) is int and 0<bp['rawBytes']<=16_000_000,'boot raw cap')
 with gzip.open(base/'pool'/bp['file'],'rb') as z:boot=z.read(bp['rawBytes']+1)
 need(len(boot)==bp['rawBytes'],'boot decoded length');m=json.loads(boot)['meta']
 need(m['identitySha256']==p['identity'] and m['sourceCommit']==d['sourceCommit'] and m['generatedUtc']==p['generatedUtc'] and m['coverage']==d['coverage'] and m['presentationProjection']['projectedRowsSha256']==d['projectedRowsSha256'],'boot provenance')
 d=dict(d);d['verifiedBootSourceManifests']=m['sourceManifests'];d['verifiedRows']=t['rows']
 return p,d,inv,pool
def prepare(site,pointers,sha_pins,shell_dir,shell_pin,old,overlay,active_number=-1):
 need(len(pointers)==len(sha_pins) and len(pointers)>0,'pointer count')
 shell=files(shell_dir);need(metrics(shell)['sha256']==shell_pin and 'index.html' in shell,'shell receipt pin')
 overlay.mkdir()
 try:
  pins={}
  def cp(src,k,v):
   name(k);need(k not in pins or pins[k]==v,'overlay collision');d=overlay/k;d.parent.mkdir(parents=True,exist_ok=True)
   if not d.exists():shutil.copyfile(src,d)
   need(pin(d)==v,'overlay pin');pins[k]=v
  pr=[]
  for ptr,pinsha in zip(pointers,sha_pins):
   p,d,inv,pool=verify_release(site,ptr,pinsha);base=site/'docs/research/Q-295';pr.append((p,d))
   for k,v in inv.items():cp(base/p['release']/k,'docs/research/Q-295/'+p['release']+'/'+k,v)
   for k,v in pool.items():cp(base/'pool'/k,'docs/research/Q-295/pool/'+k,v)
  need(all(d['identity']==pr[0][1]['identity'] and re.fullmatch('[a-f0-9]{40}',d['sourceCommit']) for p,d in pr),'release identity changed')
  for k,v in shell.items():cp(shell_dir/k,'docs/research/Q-308/view/'+k,v)
  active=Path(pointers[active_number]);cp(active,'docs/research/Q-295/active.json',pin(active))
  cp(old/'index.html','legacy-index.html',pin(old/'index.html'))
  # Only in disposable stage; relative redirect works under a Pages project
  # directory. Explicit fallback avoids loss of access if new loader fails.
  b=b'<!doctype html><html lang="ru"><meta charset="utf-8"><title>Living Mars</title><meta http-equiv="refresh" content="0;url=docs/research/Q-308/view/"><body><a href="docs/research/Q-308/view/">Living Mars</a> | <a href="legacy-index.html">Legacy live version</a></body></html>\n'
  (overlay/'index.html').write_bytes(b);pins['index.html']=pin(overlay/'index.html')
  need(files(overlay)==pins,'overlay inventory');return pins,dict(pointerPins=sha_pins,shellInventory=shell_pin,releaseIds=[p['release']for p,d in pr],active=pr[active_number][0],transportPins=[d['transportSha256']for p,d in pr],sourceCommits=[d['sourceCommit']for p,d in pr],bootSourceManifests=[d['verifiedBootSourceManifests']for p,d in pr],projectedRows=[d['verifiedRows']for p,d in pr])
 except BaseException:shutil.rmtree(overlay,ignore_errors=True);raise
