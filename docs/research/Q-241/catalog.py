#!/usr/bin/env python3
"""Immutable content-addressed recovery packs. No live files, no deletion or physics."""
import argparse,gzip,hashlib,importlib.util,io,json,os,re,shutil,stat,tempfile,zipfile
from pathlib import Path as P
H=P(__file__).resolve().parent
s=importlib.util.spec_from_file_location('q229archive',H.parent/'Q-229/archive.py');A=importlib.util.module_from_spec(s);s.loader.exec_module(A)
R=A.R;req=A.req;sha=A.sha;pack=A.pack
HEX=re.compile('[a-f0-9]{64}');GIT=re.compile('[a-f0-9]{40}')
SCHEMA='living-mars-pack-catalog-v1';MARKER='living-mars-packed-publication-v1'
PACK_MAX=64_000_000;PACK_RAW=60_000_000;CAT_MAX=1_500_000;CAT_RAW=7_000_000;OBJECT_MAX=35_000_000
LANES={'assets':2,'dynamic':4};MAX_OBJECTS=6000;MAX_PACKS=sum(LANES.values())
def lane(name):return 'assets' if name.startswith(A.V+'shared-assets/') else 'dynamic'
def mutable(n):return n.startswith((A.V,A.Q))
def marker(c,h,n):return {'schema':MARKER,'catalogSha256':h,'catalogBytes':n,'sourceCommit':c['sourceCommit'],'predecessor':c['predecessor'],'detail':c['detail']}
def validate_marker(m):
 req(set(m)=={'schema','catalogSha256','catalogBytes','sourceCommit','predecessor','detail'} and m['schema']==MARKER,'catalog marker shape')
 req(HEX.fullmatch(m['catalogSha256']) and type(m['catalogBytes'])==int and 0<m['catalogBytes']<=CAT_MAX and GIT.fullmatch(m['sourceCommit']) and (m['predecessor'] is None or HEX.fullmatch(m['predecessor'])),'catalog marker fields')
 # Use Q229 checked detail shape without pretending this is a full-Q229 ZIP.
 A.validate_marker({'schema':'living-mars-durable-publication-v1','archiveSha256':m['catalogSha256'],'archiveBytes':m['catalogBytes'],'sourceCommit':m['sourceCommit'],'predecessor':m['predecessor'],'detail':m['detail']})
 return m
def read_marker(p):return validate_marker(json.loads(p.read_bytes()))
def unique_inventory(inv):
 obj={};paths={}
 for n,v in inv.items():
  if not mutable(n):continue
  h=v['sha256'];b=v['bytes'];l=lane(n)
  req(0<b<=OBJECT_MAX,'object size')
  if h in obj:req(obj[h]['bytes']==b,'object hash-size collision')
  else:obj[h]={'bytes':b,'lane':l};paths[h]=n
  if l=='assets':obj[h]['lane']='assets';paths[h]=n # rare cross-lane hash belongs to assets
 return obj,paths
def validate_catalog(c,m):
 validate_marker(m);req(set(c)=={'schema','sourceCommit','predecessor','detail','inventory','objects','packs'} and c['schema']==SCHEMA and marker(c,m['catalogSha256'],m['catalogBytes'])==m,'catalog marker binding')
 inv=c['inventory'];req(isinstance(inv,dict) and len(inv)<=A.MAXFILES,'inventory count')
 for n,v in inv.items():
  req(A.pathok(n) and n!=A.MARK and (mutable(n) or n.split('/')[0] in A.ROOTS) and set(v)=={'bytes','sha256'} and type(v['bytes'])==int and 0<=v['bytes']<=OBJECT_MAX and HEX.fullmatch(v['sha256']),'catalog leaf')
 req(sum(v['bytes'] for v in inv.values())<=A.MAXSITE and sum(v['bytes'] for n,v in inv.items() if mutable(n))<=A.MAXRAW,'catalog byte bound')
 obj,_=unique_inventory(inv);pks=c['packs'];obs=c['objects'];req(set(obj)==set(obs) and 0<len(obs)<=MAX_OBJECTS and 0<len(pks)<=MAX_PACKS,'object/pack inventory')
 seen=set()
 for h,o in obs.items():
  req(set(o)=={'bytes','lane','pack'} and {k:o[k] for k in ('bytes','lane')}==obj[h] and HEX.fullmatch(o['pack']) and o['pack'] in pks and o['lane']==pks[o['pack']]['lane'],'object mapping')
  seen.add(o['pack'])
 req(seen==set(pks),'unreferenced pack in catalog')
 for h,d in pks.items():
  req(HEX.fullmatch(h) and set(d)=={'bytes','rawBytes','count','lane'} and all(type(d[k])==int for k in ('bytes','rawBytes','count')) and 0<d['bytes']<=PACK_MAX and 0<d['rawBytes']<=PACK_RAW and 0<d['count']<=MAX_OBJECTS and d['lane'] in LANES,'pack descriptor')
  need=[v for v in obs.values() if v['pack']==h];req(len(need)<=d['count'] and sum(v['bytes'] for v in need)<=d['rawBytes'],'pack needed subset')
 for l,cap in LANES.items():req(sum(d['lane']==l for d in pks.values())<=cap,'lane fanout')
 return c
def parse(path,m):
 req(path.is_file() and not path.is_symlink() and path.stat().st_size==m['catalogBytes'] and A.digest(path)==m['catalogSha256'],'catalog immutable digest')
 with gzip.open(path,'rb') as z:raw=z.read(CAT_RAW+1)
 req(0<len(raw)<=CAT_RAW,'catalog raw bound');c=json.loads(raw);req(pack(c)==raw,'canonical catalog')
 return validate_catalog(c,m)
def split(hashes,objects):
 groups=[];group=[];n=0
 for h in sorted(hashes):
  b=objects[h]['bytes'];req(b<=PACK_RAW,'single object pack cap')
  if group and n+b>PACK_RAW:groups.append(group);group=[];n=0
  group.append(h);n+=b
 if group:groups.append(group)
 return groups
def create_pack(site,objects,paths,hashes,l,source,dir):
 with tempfile.TemporaryDirectory(dir=dir,prefix='.pack-') as td:
  p=P(td)/'pack.zip';raw=0
  with zipfile.ZipFile(p,'x',allowZip64=False) as z:
   for h in sorted(hashes):
    b=(site/paths[h]).read_bytes();req(len(b)==objects[h]['bytes'] and sha(b)==h,'site object changed');raw+=len(b);A.fixedzip(z,'objects/'+h+'.bin',b)
  req(raw<=PACK_RAW and p.stat().st_size<=PACK_MAX,'pack budget');h=A.digest(p);out=dir/(h+'.zip')
  if out.exists():req(A.digest(out)==h,'immutable local pack conflict')
  else:os.rename(p,out)
  return h,{'bytes':out.stat().st_size,'rawBytes':raw,'count':len(hashes),'lane':l}
def plan_lane(allh,reuse,objects,cap,strategy):
 missing=allh-set(reuse);groups=split(missing,objects)
 if len(set(reuse.values()))+len(groups)<=cap:return reuse,groups,False
 if strategy=='smallest':
  units=[(pk,{h for h,v in reuse.items() if v==pk}) for pk in sorted(set(reuse.values()))]+[(None,set(g)) for g in groups]
  while len(units)>cap:
   choices=[]
   for i,(_,a) in enumerate(units):
    for j in range(i+1,len(units)):
     z=a|units[j][1];weight=sum(objects[h]['bytes'] for h in z)
     if weight<=PACK_RAW:choices.append((weight,sorted(z),i,j))
   if not choices:break
   _,z,i,j=min(choices);units=[u for k,u in enumerate(units) if k not in (i,j)]+[(None,set(z))]
  if len(units)<=cap:
   return {h:pk for pk,g in units if pk is not None for h in g},[sorted(g) for pk,g in units if pk is None],True
 # Full compaction fallback. Never rewrite a pack or silently drop a record.
 return {},split(allh,objects),True
def seal(site,source,previous_marker,previous_catalog,out,strategy='full'):
 req(GIT.fullmatch(source) and not (site/A.MARK).exists() and not out.exists(),'fresh stage and source')
 detail=A.verified(site);inv=A.inventory(site)
 return seal_inventory(site,source,previous_marker,previous_catalog,out,detail,inv,strategy)
def seal_inventory(site,source,previous_marker,previous_catalog,out,detail,inv,strategy='full'):
 # The low-level seam is for a previously independently verified complete inventory.
 req(GIT.fullmatch(source) and not out.exists() and strategy in ('full','smallest'),'fresh stage and strategy')
 req((previous_marker is None)==(previous_catalog is None),'paired prior catalog marker')
 prior=parse(previous_catalog,previous_marker) if previous_marker else None
 req(detail['editionSource']==source,'source commit vs active edition')
 pred=sha(pack(previous_marker)) if previous_marker else None;objects,paths=unique_inventory(inv)
 if prior:
  p=prior['detail'];req(p['identity']==detail['identity'] and p['checkpoint']['worldSha256']==detail['checkpoint']['worldSha256'] and A.ms(detail['generatedUtc'])>A.ms(p['generatedUtc']) and detail['coverageEndMs']>=p['coverageEndMs'] and detail['checkpoint']['lastCompletedDay']>=p['checkpoint']['lastCompletedDay'] and A.ms(detail['checkpoint']['generatedUtc'])>=A.ms(p['checkpoint']['generatedUtc']),'history/identity regression')
  # Prior pinned document must still exist by identical path and bytes; only data advances.
  ptr=R.pointer(site/A.V);req(ptr['previous']==p['active'] and ptr['active']==detail['active'],'prior edition lease')
  prefix=A.V+'releases/'+p['active']+'/'
  req({n:v for n,v in prior['inventory'].items() if n.startswith(prefix)}=={n:v for n,v in inv.items() if n.startswith(prefix)},'prior pinned edition changed')
  R.overlap(site/A.V,p['active'],detail['active'])
 out.mkdir();pdir=out/'packs';pdir.mkdir();allocated={};packs={};newids=[];compacted=[]
 for l,cap in LANES.items():
  allh={h for h,o in objects.items() if o['lane']==l};reuse={}
  if prior:
   for h in allh:
    v=prior['objects'].get(h)
    if v and v['bytes']==objects[h]['bytes'] and v['lane']==l:reuse[h]=v['pack']
  reuse,groups,comp=plan_lane(allh,reuse,objects,cap,strategy)
  if comp:compacted.append(l)
  req(len(set(reuse.values()))+len(groups)<=cap,'lane capacity exceeded; fail closed, no data omitted')
  for h,pk in reuse.items():allocated[h]={**objects[h],'pack':pk};packs[pk]=prior['packs'][pk]
  for group in groups:
   pk,d=create_pack(site,objects,paths,group,l,source,pdir)
   # Identical object packs are source-independent and never overwritten.
   if prior and pk in prior['packs']:
    old=prior['packs'][pk];req(old==d,'pack hash conflict');d=old
    (pdir/(pk+'.zip')).unlink() # scratch-only duplicate, never remote deletion
   else:newids.append(pk)
   packs[pk]=d
   for h in group:allocated[h]={**objects[h],'pack':pk}
 c={'schema':SCHEMA,'sourceCommit':source,'predecessor':pred,'detail':detail,'inventory':inv,'objects':allocated,'packs':packs}
 raw=pack(c);req(len(raw)<=CAT_RAW,'catalog raw cap');b=gzip.compress(raw,compresslevel=6,mtime=0);m=marker(c,sha(b),len(b));validate_catalog(c,m)
 (out/'catalog.json.gz').write_bytes(b);(out/'marker.json').write_bytes(pack(m));parse(out/'catalog.json.gz',m)
 return m,{'objects':len(objects),'uniqueBytes':sum(v['bytes'] for v in objects.values()),'logicalMutableBytes':sum(v['bytes'] for n,v in inv.items() if mutable(n)),'newPacks':newids,'newPackBytes':sum(packs[h]['bytes'] for h in newids),'catalogBytes':len(b),'catalogRawBytes':len(raw),'referencedPacks':len(packs),'referencedBytes':sum(d['bytes'] for d in packs.values()),'lanes':{l:sum(d['lane']==l for d in packs.values()) for l in LANES},'compacted':compacted,'siteBytes':sum(v['bytes'] for v in inv.values())+len(pack(m)),'siteFiles':len(inv)+1,'inventorySha256':sha(pack(inv))}
def pack_objects(path,h,d,needed=None):
 req(path.is_file() and not path.is_symlink() and path.stat().st_size==d['bytes'] and A.digest(path)==h,'pack immutable digest')
 with zipfile.ZipFile(path) as z:
  ll=z.infolist();names=[v.filename for v in ll]
  req(len(ll)==d['count'] and len(set(names))==len(ll) and sum(v.file_size for v in ll)==d['rawBytes']<=PACK_RAW,'pack declared inventory')
  for x in ll:
   ma=re.fullmatch(r'objects/([a-f0-9]{64})\.bin',x.filename);req(ma and stat.S_ISREG(x.external_attr>>16) and not x.flag_bits&1 and x.compress_type in (0,8) and 0<x.file_size<=OBJECT_MAX,'pack unsafe object')
   oh=ma.group(1);b=z.read(x);req(len(b)==x.file_size and sha(b)==oh,'object digest mismatch')
   if needed is None or oh in needed:yield oh,b
def restore(catalog,m,base,out,get_pack):
 req(not out.exists(),'fresh recovery stage');c=parse(catalog,m);inv=c['inventory'];baseinv=A.inventory(base)
 req(baseinv=={n:v for n,v in inv.items() if not mutable(n)},'incorrect pinned Git source')
 byhash={}
 for n,v in inv.items():
  if mutable(n):byhash.setdefault(v['sha256'],[]).append(n)
 got=set();count=0;download=0
 with tempfile.TemporaryDirectory(dir=out.parent,prefix='.q241-restore-') as td:
  temp=P(td);stage=temp/'site';shutil.copytree(base,stage)
  for h,d in sorted(c['packs'].items()):
   path=temp/(h+'.zip');get_pack(h,d,path);count+=1;download+=path.stat().st_size
   needed={k for k,v in c['objects'].items() if v['pack']==h}
   for oh,b in pack_objects(path,h,d,needed):
    req(oh not in got and len(b)==c['objects'][oh]['bytes'],'object reuse/size');got.add(oh)
    for n in byhash[oh]:
     p=stage/n;p.parent.mkdir(parents=True,exist_ok=True);req(not p.exists(),'path collision');p.write_bytes(b)
   req(needed<=got,'missing object from pack')
   path.unlink() # only local scratch received pack
  req(got==set(c['objects']) and A.inventory(stage)==inv and A.verified(stage)==m['detail'],'independent full recovery inventory')
  (stage/A.MARK).write_bytes(pack(m));os.rename(stage,out)
 return {'files':len(inv)+1,'packs':count,'packBytes':download,'catalogBytes':m['catalogBytes'],'inventorySha256':sha(pack(inv)),'objects':len(got),'siteBytes':sum(v['bytes'] for v in inv.values())+len(pack(m))}
def guard(candidate,prior,head,now,live,operation='advance'):
 validate_marker(candidate);expected=sha(pack(prior)) if prior else None;req(live==expected,'stale public marker/lease');c=candidate['detail']
 if operation=='advance':
  req(candidate['sourceCommit']==head and candidate['predecessor']==expected,'stale source/predecessor')
  req(0<=now-A.ms(c['generatedUtc'])<6*3600000 and now<=c['coverageEndMs']<=A.ms(c['generatedUtc'])+2*86400000 and 0<=now-A.ms(c['checkpoint']['generatedUtc'])<6*3600000,'candidate freshness/coverage')
  if prior:
   p=prior['detail'];req(c['identity']==p['identity'] and c['checkpoint']['worldSha256']==p['checkpoint']['worldSha256'] and A.ms(c['generatedUtc'])>A.ms(p['generatedUtc']) and c['coverageEndMs']>=p['coverageEndMs'] and c['checkpoint']['lastCompletedDay']>=p['checkpoint']['lastCompletedDay'] and A.ms(c['checkpoint']['generatedUtc'])>=A.ms(p['checkpoint']['generatedUtc']),'identity/history regression')
 elif operation=='rollback':req(prior and prior['predecessor']==sha(pack(candidate)),'rollback only exact immediate predecessor')
 else:raise ValueError(operation)
 return {'operation':operation,'coverageExhausted':now>c['coverageEndMs'],'candidateMarker':sha(pack(candidate))}
if __name__=='__main__':
 a=argparse.ArgumentParser();sub=a.add_subparsers(dest='op',required=True)
 p=sub.add_parser('seal');p.add_argument('site',type=P);p.add_argument('source');p.add_argument('out',type=P);p.add_argument('--previous',type=P);p.add_argument('--strategy',choices=['full','smallest'],default='full')
 p=sub.add_parser('restore');p.add_argument('catalog_dir',type=P);p.add_argument('base',type=P);p.add_argument('packs',type=P);p.add_argument('out',type=P)
 x=a.parse_args()
 if x.op=='seal':
  prior=read_marker(x.previous/'marker.json') if x.previous else None;print(json.dumps(seal(x.site,x.source,prior,x.previous/'catalog.json.gz' if prior else None,x.out,x.strategy)[1]))
 else:print(json.dumps(restore(x.catalog_dir/'catalog.json.gz',read_marker(x.catalog_dir/'marker.json'),x.base,x.out,lambda h,d,p:shutil.copyfile(x.packs/(h+'.zip'),p))))
