#!/usr/bin/env python3
"""Inactive durable archive protocol. Exact site reconstruction; no deployment or physics."""
import argparse, datetime as dt, hashlib, importlib.util, io, json, os, re, shutil, stat, subprocess, sys, tempfile, zipfile
from pathlib import Path as P
H=P(__file__).resolve().parent
s=importlib.util.spec_from_file_location('q210',H.parent/'Q-210/release.py');R=importlib.util.module_from_spec(s);s.loader.exec_module(R)
Q='data/checkpoints/'; V='preview/lm09-full/'; MARK='lm09-publication.json'
MAXZIP=180_000_000; MAXRAW=260_000_000; MAXSITE=900_000_000; MAXFILES=25_000
ROOTS=set('.nojekyll index.html style.css src assets data docs scripts tests README.md CHANGELOG.md GDD.md package.json CNAME 404.html favicon.ico robots.txt sitemap.xml LICENSE'.split())
req=R.req; sha=R.sha; pack=R.pack
def nowms():return int(dt.datetime.now(dt.UTC).timestamp()*1000)
def ms(s):return int(dt.datetime.fromisoformat(s.replace('Z','+00:00')).timestamp()*1000)
def digest(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def pathok(n):
 return isinstance(n,str) and len(n)<=512 and bool(re.fullmatch(r'[A-Za-z0-9_./-]+',n)) and all(x and (not x.startswith('.') or n=='.nojekyll') for x in n.split('/'))
def record(p):
 req(p.is_file() and not p.is_symlink() and p.stat().st_nlink==1,'regular unlinked file');return {'bytes':p.stat().st_size,'sha256':digest(p)}
def inventory(root):
 out={}
 for p in sorted(root.rglob('*')):
  req(not p.is_symlink(),'symlink site')
  if p.is_file():
   n=p.relative_to(root).as_posix();req(pathok(n),'unsafe path '+n);out[n]=record(p)
  else:req(p.is_dir(),'nonregular site entry')
 req(len(out)<=MAXFILES and sum(v['bytes'] for v in out.values())<=MAXSITE,'site bound')
 return out
def checked_index(site):
 b=(site/Q/'index.json').read_bytes();req(len(b)<=131072,'Q21 index cap');x=json.loads(b);req(x['schema']=='living-mars-checkpoints-v1' and 0<=x['lastCompletedDay']<=36525,'Q21 index')
 want={Q+'index.json'}
 for d in x['shards']:
  n=Q+d['href'];req(pathok(n) and re.fullmatch(r'data/checkpoints/shards/[0-9]+-[a-f0-9]{64}\.json',n),'Q21 shard path');req(record(site/n)=={'bytes':d['bytes'],'sha256':d['sha256']},'Q21 shard integrity');want.add(n)
 req(want=={Q+p.relative_to(site/Q).as_posix() for p in (site/Q).rglob('*') if p.is_file()},'Q21 inventory')
 return {'generatedUtc':x['generatedUtc'],'lastCompletedDay':x['lastCompletedDay'],'worldSha256':x['worldSha256'],'indexSha256':sha(b)}
def verified(site):
 p,ds,_=R.validate_store(site/V); d=ds[0]; ix=checked_index(site)
 req(set(x for x in inventory(site) if x.split('/')[0] not in ROOTS and not x.startswith(V) and x!=MARK)==set(),'unexpected root')
 # Independent data archive coverage and per-record exact decompressed integrity.
 for i in p['retained']:R.rows_of(site/V,i)
 return {'pointerSha256':sha((site/V/'active.json').read_bytes()),'active':p['active'],'identity':d['identity'],'editionSource':d['sourceCommit'],'generatedUtc':d['generatedUtc'],'coverageEndMs':d['coverage']['endUtcMs'],'checkpoint':ix}
def fixedzip(z,name,data):
 t=zipfile.ZipInfo(name,(1980,1,1,0,0,0));t.compress_type=zipfile.ZIP_DEFLATED;t.external_attr=(stat.S_IFREG|0o644)<<16
 z.writestr(t,data,compresslevel=3)
def seal(site,source,predecessor,out):
 req(re.fullmatch('[a-f0-9]{40}',source) and (predecessor is None or re.fullmatch('[a-f0-9]{64}',predecessor)),'source/predecessor')
 req(not (site/MARK).exists() and not out.exists(),'fresh stage and archive')
 detail=verified(site);req(detail['editionSource']==source,'active edition source vs archive')
 inv=inventory(site);mutable={n:v for n,v in inv.items() if n.startswith((Q,V))}
 req(sum(v['bytes'] for v in mutable.values())<=MAXRAW,'mutable archive cap')
 meta={'schema':'living-mars-durable-archive-v1','sourceCommit':source,'predecessor':predecessor,'detail':detail,'inventory':inv}
 with zipfile.ZipFile(out,'x',allowZip64=False) as z:
  fixedzip(z,'archive.json',pack(meta))
  for n in sorted(mutable):fixedzip(z,n,(site/n).read_bytes())
 req(out.stat().st_size<=MAXZIP,'archive cap')
 return marker(meta,digest(out),out.stat().st_size)
def marker(meta,hash_,size):
 return {'schema':'living-mars-durable-publication-v1','archiveSha256':hash_,'archiveBytes':size,'sourceCommit':meta['sourceCommit'],'predecessor':meta['predecessor'],'detail':meta['detail']}
def validate_marker(m):
 req(set(m)=={'schema','archiveSha256','archiveBytes','sourceCommit','predecessor','detail'} and m['schema']=='living-mars-durable-publication-v1','marker shape')
 req(re.fullmatch('[a-f0-9]{64}',m['archiveSha256']) and type(m['archiveBytes'])==int and 0<m['archiveBytes']<=MAXZIP and re.fullmatch('[a-f0-9]{40}',m['sourceCommit']) and (m['predecessor'] is None or re.fullmatch('[a-f0-9]{64}',m['predecessor'])),'marker digest/size/source')
 d=m['detail'];req(set(d)=={'pointerSha256','active','identity','editionSource','generatedUtc','coverageEndMs','checkpoint'} and d['editionSource']==m['sourceCommit'] and all(re.fullmatch('[a-f0-9]{64}',d[k]) for k in ('pointerSha256','active','identity')) and type(d['coverageEndMs'])==int and ms(d['generatedUtc'])<d['coverageEndMs'],'marker detail')
 return m
def read_marker(p):return validate_marker(json.loads(p.read_bytes()))
def parse(zip_,m):
 validate_marker(m);req(zip_.stat().st_size==m['archiveBytes'] and digest(zip_)==m['archiveSha256'],'archive immutable digest')
 with zipfile.ZipFile(zip_) as z:
  ll=z.infolist();names=[x.filename for x in ll];req(0<len(ll)<=MAXFILES and len(names)==len(set(names)) and 'archive.json' in names and sum(x.file_size for x in ll)<=MAXRAW+5_000_000,'zip cap/duplicates')
  for x in ll:req(pathok(x.filename) and stat.S_ISREG(x.external_attr>>16) and not x.flag_bits&1 and x.compress_type in (0,8),'unsafe zip member')
  req(z.getinfo('archive.json').file_size<=5_000_000,'metadata cap')
  a=json.loads(z.read('archive.json'));req(a['schema']=='living-mars-durable-archive-v1' and marker(a,m['archiveSha256'],m['archiveBytes'])==m,'archive/marker binding')
  inv=a['inventory'];req(len(inv)<=MAXFILES and sum(v['bytes'] for v in inv.values())<=MAXSITE,'inventory bounds')
  for n,v in inv.items():req(pathok(n) and type(v['bytes'])==int and 0<=v['bytes']<=35_000_000 and re.fullmatch('[a-f0-9]{64}',v['sha256']) and (n.startswith(V) or n.split('/')[0] in ROOTS),'inventory member')
  mutable={n for n in inv if n.startswith((Q,V))}
  req(set(names)==mutable|{'archive.json'},'archive inventory mismatch')
  for n in mutable:req(z.getinfo(n).file_size==inv[n]['bytes'],'size declaration mismatch')
 return a
def restore(zip_,m,sourcebase,out):
 req(not out.exists(),'fresh restore');a=parse(zip_,m);inv=a['inventory']
 baseinv=inventory(sourcebase); req(baseinv=={n:v for n,v in inv.items() if not n.startswith((Q,V))},'wrong pinned Git source content')
 with tempfile.TemporaryDirectory(dir=out.parent,prefix='.q229-restore-') as td:
  s=P(td)/'site';shutil.copytree(sourcebase,s)
  with zipfile.ZipFile(zip_) as z:
   for n in sorted(set(inv)-set(baseinv)):
    b=z.read(n);req(sha(b)==inv[n]['sha256'],'archive member mismatch');p=s/n;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b)
  req(inventory(s)==inv and verified(s)==m['detail'],'complete site verification')
  (s/MARK).write_bytes(pack(m));os.rename(s,out)
 return {'leafCount':len(inv)+1,'siteBytes':sum(v['bytes'] for v in inv.values())+len(pack(m)),'inventorySha256':sha(pack(inv)),'archiveBytes':m['archiveBytes'],'active':m['detail']['active']}
def gitbase(repo,commit,out):
 req(re.fullmatch('[a-f0-9]{40}',commit) and not out.exists(),'fresh git base')
 # Trusted GitHub checkout objects; allowlist matches historical Q21 public roots.
 def git(*args):return subprocess.check_output(['git','-C',str(repo),*args])
 req(git('rev-parse',commit+'^{commit}').decode().strip()==commit,'exact git commit')
 files={}
 for entry in git('ls-tree','-r','-z',commit).split(b'\0'):
  if not entry:continue
  meta,name=entry.decode().split('\t'); mode,typ,h=meta.split(' ')
  if name.split('/')[0] not in ROOTS or name.startswith(Q):continue
  req(pathok(name) and mode in ('100644','100755') and typ=='blob','git leaf mode/path');files[name]=h
 req('index.html' in files and '.nojekyll' in files,'source root files')
 out.mkdir()
 with tempfile.TemporaryDirectory(dir=out.parent) as td:
  tar=P(td)/'source.tar';rootset=sorted({n.split('/')[0] for n in files})
  subprocess.run(['git','-C',str(repo),'archive','--format=tar','--output='+str(tar),commit,'--',*rootset,':(exclude)data/checkpoints'],check=True)
  subprocess.run(['tar','-xf',str(tar),'-C',str(out),'--no-same-owner'],check=True)
 req(set(inventory(out))==set(files),'git archive inventory')
 for n,h in files.items():
  b=(out/n).read_bytes();req(hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==h,'Git blob identity')
def recovery_guard(candidate,prior,head,now,live,operation='advance'):
 validate_marker(candidate); c=candidate['detail'];expected=sha(pack(prior)) if prior else None
 req(live==expected,'stale public marker/lease')
 if operation=='advance':
  req(candidate['sourceCommit']==head and candidate['predecessor']==expected,'stale source/predecessor')
  req(0<=now-ms(c['generatedUtc'])<6*3600000 and now<=c['coverageEndMs']<=ms(c['generatedUtc'])+2*86400000,'candidate freshness/coverage')
  req(0<=now-ms(c['checkpoint']['generatedUtc'])<6*3600000,'legacy checkpoint freshness')
  if prior:
   p=prior['detail'];req(c['identity']==p['identity'] and c['checkpoint']['worldSha256']==p['checkpoint']['worldSha256'],'world/physics migration prohibited')
   req(ms(c['generatedUtc'])>ms(p['generatedUtc']) and c['coverageEndMs']>=p['coverageEndMs'] and c['checkpoint']['lastCompletedDay']>=p['checkpoint']['lastCompletedDay'] and ms(c['checkpoint']['generatedUtc'])>=ms(p['checkpoint']['generatedUtc']),'history regressed')
 elif operation=='rollback':
  req(prior is not None and prior['predecessor']==sha(pack(candidate)),'rollback only immediate confirmed predecessor')
 else:raise ValueError('operation')
 return {'operation':operation,'coverageExhausted':now>c['coverageEndMs'],'candidateMarker':sha(pack(candidate))}
def main():
 a=argparse.ArgumentParser();sub=a.add_subparsers(dest='op',required=True)
 p=sub.add_parser('seal');p.add_argument('site',type=P);p.add_argument('source');p.add_argument('predecessor');p.add_argument('archive',type=P);p.add_argument('marker',type=P)
 p=sub.add_parser('restore');p.add_argument('archive',type=P);p.add_argument('marker',type=P);p.add_argument('base',type=P);p.add_argument('out',type=P)
 p=sub.add_parser('gitbase');p.add_argument('repo',type=P);p.add_argument('commit');p.add_argument('out',type=P)
 x=a.parse_args()
 if x.op=='seal':
  m=seal(x.site,x.source,None if x.predecessor=='absent' else x.predecessor,x.archive);x.marker.write_bytes(pack(m));(x.site/MARK).write_bytes(pack(m));print(json.dumps(m))
 elif x.op=='restore':print(json.dumps(restore(x.archive,read_marker(x.marker),x.base,x.out)))
 else:gitbase(x.repo,x.commit,x.out)
if __name__=='__main__':main()
