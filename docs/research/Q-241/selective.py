#!/usr/bin/env python3
"""Alternative bounded merge of smallest needed packs; actual archived payload, not synthetic."""
import json,shutil,tempfile,time
from pathlib import Path as P
import catalog as C
A=C.A;R=C.R
def mutable_materialize(c,remote,dst):
 dst.mkdir();paths={}
 for n,v in c['inventory'].items():
  if C.mutable(n):paths.setdefault(v['sha256'],[]).append(n)
 got=set()
 for h,d in c['packs'].items():
  need={o for o,v in c['objects'].items() if v['pack']==h}
  for oh,b in C.pack_objects(remote/(h+'.zip'),h,d,need):
   assert oh not in got and len(b)==c['objects'][oh]['bytes'];got.add(oh)
   for n in paths[oh]:
    p=dst/n;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b)
 assert got==set(c['objects']) and A.inventory(dst)=={n:v for n,v in c['inventory'].items() if C.mutable(n)}
 p,ds,_=R.validate_store(dst/A.V);r,a,v=R.rows_of(dst/A.V,p['active'])
 return {'frames':len(r),'archiveRows':len(a),'rollups':len(v),'rowDigest':C.sha(C.pack([[k,r[k],v[k]] for k in sorted(r)]))}
def main(source,work,out):
 work.mkdir();remote=work/'packs';remote.mkdir();prev=None;prevdir=None;proof=[];count=0
 for n in range(1,9):
  orig=source/f'catalog{n}'
  for _ in range(180):
   if (orig/'marker.json').exists():
    m=C.read_marker(orig/'marker.json');c=C.parse(orig/'catalog.json.gz',m)
    if all((source/'remote-assets'/(h+'.zip')).exists() and (source/'remote-assets'/(h+'.zip')).stat().st_size==d['bytes'] for h,d in c['packs'].items()):break
   time.sleep(2)
  else:raise RuntimeError('missing original verified catalog/pack')
  with tempfile.TemporaryDirectory(dir=work,prefix='.selective-') as td:
   t=P(td);current=t/'original';before=mutable_materialize(c,source/'remote-assets',current)
   target=work/f'catalog{n}';nm,stats=C.seal_inventory(current,m['sourceCommit'],prev,prevdir/'catalog.json.gz' if prev else None,target,m['detail'],c['inventory'],'smallest')
   nc=C.parse(target/'catalog.json.gz',nm);assert nc['inventory']==c['inventory'] and nc['detail']==c['detail'];count+=2
   for f in (target/'packs').glob('*.zip'):
    dest=remote/f.name
    if dest.exists():assert A.digest(dest)==A.digest(f)
    else:shutil.copyfile(f,dest)
   after=mutable_materialize(nc,remote,t/'new');assert before==after;count+=1
   proof.append({'generation':n,'marker':nm,'stats':stats,'records':after,'packDescriptors':nc['packs']})
   prev=nm;prevdir=target
   print(n,stats['newPackBytes']+stats['catalogBytes'],stats['lanes'],stats['compacted'],flush=True)
 # Full independent pinned source and catalogue reconstruction both endpoints.
 restored=[]
 for n,base in ((1,source/'old-base'),(8,source/'new-base')):
  p=work/f'catalog{n}';m=C.read_marker(p/'marker.json')
  r=work/f'restored{n}';rep=C.restore(p/'catalog.json.gz',m,base,r,lambda h,d,dst:shutil.copyfile(remote/(h+'.zip'),dst))
  o=source/f'site{n}';a=A.inventory(r);b=A.inventory(o);a.pop(A.MARK);b.pop(A.MARK);assert a==b;count+=1
  restored.append(rep)
 actual=sum(p.stat().st_size for p in remote.glob('*.zip'))+sum(v['stats']['catalogBytes'] for v in proof)
 baseline=sum(v['stats']['newPackBytes']+v['stats']['catalogBytes'] for v in proof);assert actual<=baseline
 origbytes=sum((source/f'catalog{i}'/'catalog.json.gz').stat().st_size+sum(p.stat().st_size for p in (source/f'catalog{i}'/'packs').glob('*.zip')) for i in range(1,9))
 out.write_text(json.dumps({'status':'PASS','checks':count,'runs':proof,'totalBytes':actual,'fullLaneStrategyBytes':origbytes,'savingsFraction':1-actual/origbytes,'maxPacks':max(v['stats']['referencedPacks'] for v in proof),'restoredEndpoints':restored,'remoteWrites':0,'physicalDeletion':0},indent=2)+'\n')
if __name__=='__main__':
 import sys;main(*(P(x).resolve() for x in sys.argv[1:]))
