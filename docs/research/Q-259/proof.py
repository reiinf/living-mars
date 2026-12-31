#!/usr/bin/env python3
"""Independent actual root inventory and overlap evidence, no repo modifications."""
from pathlib import Path as P
import argparse,json,gzip,hashlib,subprocess
import project as Q
def build(root,demo,canonical,prior,producer,site):
 proof=Q.validate(demo,root,canonical);i=Q.R.pointer(canonical)['active'];d=Q.R.read_edition(canonical,i);r=Q.R.rows_of(canonical,i)
 oldid=Q.R.pointer(prior)['active'];a=Q.R.rows_of(prior,oldid);cc=set(r[0])&set(a[0]);daily=[k for k in a[1] if (k-min(a[1]))%86400000==0]
 assert all(r[0][k]==a[0][k] and r[2][k]==a[2][k] for k in cc);assert all(k in r[0] and r[0][k]==a[0][k] for k in daily)
 head=Q.HEAD;A=Q.A;git=lambda *args:subprocess.check_output(['git','-C',str(root),*args]);source={}
 for e in git('ls-tree','-r','-z',head).split(b'\0'):
  if not e:continue
  meta,name=e.decode().split('\t');mode,typ,h=meta.split(' ')
  if name.split('/')[0] not in A.ROOTS or name.startswith(A.Q):continue
  assert mode in ('100644','100755') and typ=='blob';source[name]=h
 inv=A.inventory(site);orig={n:v for n,v in inv.items() if not n.startswith(Q.MOUNT)}
 assert set(orig)-{n for n in orig if n.startswith(A.Q)}==set(source)
 for n,h in source.items():
  b=(site/n).read_bytes();assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==h,n
 index=A.checked_index(site)
 assert {n.removeprefix(Q.MOUNT):v for n,v in inv.items() if n.startswith(Q.MOUNT)}==proof['inventory']
 rootproof={'source':head,'trackedLeaves':len(source),'existingPaths':len(orig),'existingBytes':sum(v['bytes'] for v in orig.values()),'existingSha256':A.sha(A.pack(orig)),'sourceGitBlobMapSha256':A.sha(A.pack(source)),'siteBytes':sum(v['bytes'] for v in inv.values()),'sitePaths':len(inv),'siteSha256':A.sha(A.pack(inv)),'q21':index}
 prod=json.loads(producer.read_bytes())
 return {'demo':proof,'producer':prod,'canonicalDescriptor':d,'canonicalEdition':i,'prior':{'source':Q.R.read_edition(prior,oldid)['sourceCommit'],'edition':oldid,'frames':len(a[0]),'exactCommonFramesAndRollups':len(cc),'preservedDaily':len(daily)},'root':rootproof,'rootTrees':{p:git('rev-parse',head+':'+p).decode().strip() for p in ('src','assets','data','scripts','index.html','style.css','docs/research/Q-252','docs/research/Q-253')},'liveChanged':False,'IXChanged':False}
if __name__=='__main__':
 p=argparse.ArgumentParser()
 for n in ('root','demo','canonical','prior','producer','site','out'):p.add_argument(n,type=P)
 a=p.parse_args();x=build(a.root,a.demo,a.canonical,a.prior,a.producer,a.site);a.out.write_bytes(gzip.compress(Q.pack(x),compresslevel=9,mtime=0));print(json.dumps({'demo':{k:v for k,v in x['demo'].items() if k not in ('descriptor','inventory')},'root':x['root'],'prior':x['prior'],'evidence':a.out.stat().st_size},indent=2))
