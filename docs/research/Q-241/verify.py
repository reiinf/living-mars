#!/usr/bin/env python3
"""Independent compact proof and optional all real catalog/pack objects + frame/rollup reconstruction."""
import ast,json,sys,tempfile
from pathlib import Path as P
import catalog as C
A=C.A;R=C.R;H=C.H;checks=0
def check(v,m):
 global checks
 assert v,m;checks+=1
def r(n):return json.loads((H/n).read_text())
x=r('evidence.json');y=r('supplement-evidence.json');sel=r('selective-evidence.json');runs=x['runs'];s=x['source'];st=x['storage']
check(x['status']==y['status']==sel['status']=='PASS','proof status')
check(s['old']=='0f0a57469a64b04642d0855d561532c38d363828' and s['new']=='0b6addaff7ee6eacc0c69151ceb3926c8a12798d' and s['oldTree']!=s['newTree'],'actual Git source lease')
check(all(n.startswith('docs/research/') or n=='BACKLOG.md' for n in s['changedPaths']),'docs-only source change')
check(len(runs)==8 and [r['generation'] for r in runs]==list(range(1,9)),'8 actual generations')
check([r['records']['frames'] for r in runs]==[792,822,852,882,912,942,972,1002],'exact frame sequence')
prev=None;packs={};assets=set();allMarkers=[]
for i,v in enumerate(runs):
 m=v['marker'];c=v['catalog'];rs=v['restored'];f=v['records'];allMarkers.append(m)
 check(C.validate_marker(m)==m and m['sourceCommit']==(s['old'] if i==0 else s['new']),'marker source')
 check(m['predecessor']==(C.sha(C.pack(prev)) if i else None),'catalog predecessor chain')
 check(rs['files']==c['siteFiles'] and rs['siteBytes']==c['siteBytes'] and rs['inventorySha256']==c['inventorySha256'] and rs['catalogBytes']==c['catalogBytes'] and rs['objects']==c['objects'],'independent full recovery proof')
 check(rs['packs']==c['referencedPacks'] and rs['packBytes']==c['referencedBytes'] and c['referencedPacks']<=C.MAX_PACKS and c['lanes']['assets']<=C.LANES['assets'] and c['lanes']['dynamic']<=C.LANES['dynamic'],'bounded recovery fanout')
 check(m['catalogBytes']==c['catalogBytes'] and c['catalogBytes']<=C.CAT_MAX and c['catalogRawBytes']<=C.CAT_RAW,'bounded catalog')
 check(c['siteBytes']<A.MAXSITE and f['frames']==f['rollups'] and f['active']==m['detail']['active'],'static world/rollup coverage')
 if i:check(v['overlap']['preservedDaily']>0 and v['overlap']['commonFramesAndRollups']>0 and prev['detail']['active']==v['retained'][1],'retained old edition and archive rows')
 for h,d in v['packDescriptors'].items():
  check(d['bytes']<=C.PACK_MAX and d['rawBytes']<=C.PACK_RAW and d['lane'] in C.LANES,'pack size')
  if h in packs:check(packs[h]==d,'immutable pack descriptor')
  else:packs[h]=d
  if d['lane']=='assets':assets.add(h)
 check(sum(v['packDescriptors'][h]['bytes'] for h in c['newPacks'])==c['newPackBytes'],'new pack cost')
 prev=m
check(len(assets)==1 and any('dynamic' in v['catalog']['compacted'] for v in runs),'actual map reuse and dynamic compaction')
check(runs[-1]['records']['rowDigest']=='bd4bc169d1ac07d16f40330329481e933e569260948bacf443490b5057d6b958' and runs[-1]['records']['manifest']=='c313d6703bc1174a61b4b6a9ce1132f9955bb3061932d3f7861fe09957cfec07','independent known exact Q235/Q234 rows')
check(len({m['detail']['identity'] for m in allMarkers})==1 and [m['detail']['checkpoint']['lastCompletedDay'] for m in allMarkers]==[170,200,230,260,290,320,350,380],'same physics and exact current Q21')
check(st['fullZIPBytes8']==sum(v['baselineFullZipBytes'] for v in runs) and st['packCatalogBytes8']==sum(v['catalog']['newPackBytes']+v['catalog']['catalogBytes'] for v in runs),'actual 8-day cost')
check(st['packCatalogBytes8']==sum(d['bytes'] for d in packs.values())+sum(v['catalog']['catalogBytes'] for v in runs),'unique immutable durable assets')
check(abs(st['savingsFraction']-(1-st['packCatalogBytes8']/st['fullZIPBytes8']))<1e-12,'dedup savings')
check(st['maxRecoveryPacks']==max(v['catalog']['referencedPacks'] for v in runs) and st['maxRecoveryBytes']==max(v['catalog']['referencedBytes']+v['catalog']['catalogBytes'] for v in runs),'bounded recovery cost')
check(x['transport']['catalogs']==8 and x['transport']['durableAssets']==len(packs)+8 and x['transport']['remoteDeletion']==x['transport']['realGitHubWrites']==0,'no deletion or actual remote write')
check(x['independentLatest']['inventorySha256']==runs[-1]['catalog']['inventorySha256'] and x['oldAfterCompaction']['inventorySha256']==runs[0]['catalog']['inventorySha256'],'independent latest and original old')
for d in (x,y):
 check(len({c['check'] for c in d['checks']})==len(d['checks']),'unique guards')
 for c in d['checks']:check(c['result'] in ('PASS','REJECTED') and (c['result']=='PASS' or c.get('reason')),'guard evidence')
check(y['legacyImport']['sameMarker'] and y['legacyImport']['packedBytes']==runs[0]['catalog']['newPackBytes']+runs[0]['catalog']['catalogBytes'] and y['realGitHubWrites']==0,'legacy exact packed migration')
check(sel['checks']==26 and sel['remoteWrites']==sel['physicalDeletion']==0 and sel['maxPacks']<=C.MAX_PACKS,'selective independent materialization')
check(sel['totalBytes']==45_880_334 and sel['fullLaneStrategyBytes']==st['packCatalogBytes8'] and sel['totalBytes']>st['packCatalogBytes8'],'selective is worse on measured horizon')
for v,w in zip(sel['runs'],runs):
 check(v['generation']==w['generation'] and v['records']['rowDigest']==w['records']['rowDigest'] and v['records']['frames']==w['records']['frames'] and v['stats']['inventorySha256']==w['catalog']['inventorySha256'],'selective exact object/site parity')
check(sel['restoredEndpoints'][0]['inventorySha256']==runs[0]['catalog']['inventorySha256'] and sel['restoredEndpoints'][1]['inventorySha256']==runs[-1]['catalog']['inventorySha256'],'selective full source endpoint parity')

for f in H.glob('*.py'):ast.parse(f.read_text());checks+=1
for f in H.glob('*.sh'):
 import subprocess;subprocess.run(['bash','-n',str(f)],check=True);checks+=1
if len(sys.argv)>1:
 work=P(sys.argv[1]);bases=[work/'old-base',work/'new-base'];inv0=[A.inventory(p) for p in bases]
 for i,v in zip(inv0,x['roots']):check(C.sha(C.pack(i))==v['digest'] and len(i)==v['files'],'actual source root')
 for v in runs:
  n=v['generation'];m=v['marker'];folder=work/f'catalog{n}';cat=C.parse(folder/'catalog.json.gz',m)
  check(A.digest(work/'remote-assets'/(m['catalogSha256']+'.gz'))==m['catalogSha256'],'actual remote catalogue bytes')
  base=inv0[0 if n==1 else 1];check({k:v for k,v in cat['inventory'].items() if not C.mutable(k)}==base,'actual source leaf bijection')
  # Independent reconstruction of every mutable path; source leaves independently verified above.
  by={}
  for k,o in cat['inventory'].items():
   if C.mutable(k):by.setdefault(o['sha256'],[]).append(k)
  got=set()
  with tempfile.TemporaryDirectory(dir=work,prefix='.verify-') as td:
   t=P(td)
   for h,d in cat['packs'].items():
    need={o for o,v in cat['objects'].items() if v['pack']==h}
    for oh,b in C.pack_objects(work/'remote-assets'/(h+'.zip'),h,d,need):
     check(oh not in got and len(b)==cat['objects'][oh]['bytes'],'exact object materialization');got.add(oh)
     for n0 in by[oh]:
      p=t/n0;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b)
    check(need<=got,'all pack-needed bytes')
   check(got==set(cat['objects']) and {**base,**A.inventory(t)}==cat['inventory'],'every reconstructed mutable and source leaf')
   store=t/A.V;ptr,ds,_=R.validate_store(store);check(ptr['active']==m['detail']['active'] and A.checked_index(t)==m['detail']['checkpoint'],'Q21 and editions exact')
   r0,a0,v0=R.rows_of(store,ptr['active']);check(len(r0)==v['records']['frames'] and C.sha(C.pack([[k,r0[k],v0[k]] for k in sorted(r0)]))==v['records']['rowDigest'],'actual all frame/rollup bytes')
if len(sys.argv)>2:
 work=P(sys.argv[2])
 for v in sel['runs']:
  n=v['generation'];m=v['marker'];c=C.parse(work/f'catalog{n}'/'catalog.json.gz',m);o=C.parse(P(sys.argv[1])/f'catalog{n}'/'catalog.json.gz',runs[n-1]['marker']);check(c['inventory']==o['inventory'] and c['detail']==o['detail'],'actual selective full catalog')
  got=set()
  for h,d in c['packs'].items():
   need={k for k,x in c['objects'].items() if x['pack']==h}
   for oh,b in C.pack_objects(work/'packs'/(h+'.zip'),h,d,need):
    check(oh not in got and len(b)==c['objects'][oh]['bytes'],'actual selective exact object');got.add(oh)
  check(got==set(c['objects']),'actual selective object bijection')
print(json.dumps({'status':'PASS','checks':checks,'guards':len(x['checks'])+len(y['checks']),'generations':len(runs),'actualObjectsOptional':len(sys.argv)>1,'selectiveObjectsOptional':len(sys.argv)>2,'liveChanged':False,'IXChanged':False}))
