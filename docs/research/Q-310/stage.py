"""Research-only local disposable staging with atomic generation selection.
No remote publication; no workflows or checkout edits. Python 3.12/Linux."""
from pathlib import Path,PurePosixPath
import os,json,hashlib,subprocess,shutil,tempfile,stat,re,fcntl,datetime
ROOTS={'.nojekyll','index.html','style.css','src','assets','data','docs','scripts','tests','README.md','CHANGELOG.md','GDD.md','package.json','CNAME','404.html','favicon.ico','robots.txt','sitemap.xml','LICENSE'}
HEAD='d2040ae6da47ac5e7ebac74bd1bee737a50ab243'
REVIEW=720_000_000;STOP=900_000_000
def need(v,m):
 if not v:raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def raw(p):return Path(p).read_bytes()
def canonical(x):return json.dumps(x,sort_keys=True,separators=(',',':'),ensure_ascii=False).encode()
def name(x):
 a=PurePosixPath(x)
 need(x==str(a) and not a.is_absolute() and all(v not in ('.','..','') and (not v.startswith('.') or v=='.nojekyll') for v in a.parts) and not re.search(r'[\\\x00-\x1f]',x),'unsafe path')
 return x
def pin(p):
 st=p.lstat();need(stat.S_ISREG(st.st_mode) and st.st_nlink==1,'unsupported file/link '+str(p));b=raw(p)
 return dict(bytes=len(b),sha256=sha(b))
def files(root):
 out={}
 for base,ds,fs in os.walk(root,followlinks=False):
  for d in ds:need(not (Path(base)/d).is_symlink(),'directory symlink')
  for f in fs:
   p=Path(base)/f;k=name(p.relative_to(root).as_posix());out[k]=pin(p)
 return out
def metrics(inv):
 size=sum(p['bytes'] for p in inv.values());return dict(files=len(inv),bytes=size,review=size>=REVIEW,stop=size>STOP,sha256=sha(canonical(inv)))
def git(root,*args):return subprocess.check_output(['git','-C',str(root),*args])
def tracked(root):
 need(git(root,'rev-parse','HEAD').decode().strip()==HEAD,'unexpected HEAD')
 out={}
 for rec in git(root,'ls-tree','-r','-z',HEAD).split(b'\0'):
  if not rec:continue
  meta,k=rec.decode().split('\t')
  if k.split('/')[0] not in ROOTS or k.startswith('data/checkpoints/'):continue
  k=name(k)
  mode,typ,h=meta.split();need(mode in ('100644','100755') and typ=='blob','unsupported git entry');out[k]=h
 need(all(x in out for x in ('index.html','style.css','data/world.json','data/observation-clock.json','.nojekyll')),'old required paths');return out
def assert_git(stage,expected):
 f=files(stage);need(set(f)==set(expected),'old inventory paths')
 for k,h in expected.items():
  b=raw(stage/k);need(hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==h,'old blob mismatch '+k)
 return f
def checkpoint(src,expected_sha):
 # An external trusted index hash is mandatory, not a local self-signed receipt.
 p=Path(src)/'index.json';b=raw(p);need(sha(b)==expected_sha,'canonical index pin');j=json.loads(b);out={'index.json':pin(p)}
 for d in j['shards']:
  k=name(d['href']);need(bool(re.fullmatch(r'shards/[0-9]+-[a-f0-9]{64}\.json',k)) and k not in out,'bad/duplicate checkpoint path');f=Path(src)/k;v=pin(f);need(v==dict(bytes=d['bytes'],sha256=d['sha256']),'canonical shard pin');out[k]=v
 need(files(Path(src))==out,'checkpoint inventory extra');return out
def fsync_dir(p):
 fd=os.open(p,os.O_RDONLY|os.O_DIRECTORY)
 try:os.fsync(fd)
 finally:os.close(fd)
def sync_tree(root):
 for base,ds,fs in os.walk(root,topdown=False):
  for f in fs:
   fd=os.open(Path(base)/f,os.O_RDONLY|os.O_NOFOLLOW)
   try:os.fsync(fd)
   finally:os.close(fd)
  fsync_dir(base)
def atomic(p,b,hook=lambda _:None):
 # Never overwrite an immutable release. Used only for mutable pointer.
 p=Path(p);fd,tmp=tempfile.mkstemp(prefix='.pending-',dir=p.parent)
 try:
  with os.fdopen(fd,'wb') as f:f.write(b);f.flush();os.fsync(f.fileno())
  hook('before_replace');os.replace(tmp,p);hook('after_replace')
  fsync_dir(p.parent);hook('after_dirsync')
 finally:
  if os.path.exists(tmp):os.unlink(tmp)
def export_old(repo,scratch,cpdir,cpsha):
 expect=tracked(repo);out=Path(scratch)/'old';out.mkdir()
 # git archive only the actual old published list; no working-tree extras.
 paths=sorted({k.split('/')[0] for k in expect})
 a=subprocess.Popen(['git','-C',str(repo),'archive','--format=tar',HEAD,'--',*paths,':(exclude)data/checkpoints'],stdout=subprocess.PIPE)
 try:subprocess.run(['tar','-x','-C',str(out),'--no-same-owner'],stdin=a.stdout,check=True)
 finally:a.stdout.close();need(a.wait()==0,'git archive failed')
 inv=assert_git(out,expect)
 if cpdir:
  verified=checkpoint(cpdir,cpsha);d=out/'data/checkpoints';d.mkdir(parents=True,exist_ok=False)
  for k,v in verified.items():
   (d/k).parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(Path(cpdir)/k,d/k);need(pin(d/k)==v,'checkpoint copy')
 else:raise ValueError('canonical old checkpoint receipt required')
 old=files(out);need(not metrics(old)['stop'],'old site too large');return out,old
def allowed(k):
 # Explicitly bounded new viewer and immutable data locations, with old root alias.
 return k in ('index.html','legacy-index.html') or k.startswith('docs/research/Q-308/view/') or k=='docs/research/Q-295/active.json' or bool(re.fullmatch(r'docs/research/Q-295/(?:pool/[a-zA-Z0-9._-]+|ed-[0-9a-f]{64}/.+)',k))
def overlay(old,oldinv,source,sourceinv,out,hook=lambda _:None,allow_review=False):
 # Inputs are independently pinned exact source paths, not arbitrary bulk copy.
 need(not out.exists(),'candidate must not exist')
 try:
  shutil.copytree(old,out,copy_function=shutil.copyfile)
  need(files(out)==oldinv,'old copy mismatch')
  expected=dict(oldinv)
  for k,v in sorted(sourceinv.items()):
   name(k);need(allowed(k),'overlay path not authorized: '+k)
   need(k=='index.html' or k not in oldinv or oldinv[k]==v,'old path mutation: '+k)
   f=source/k;need(pin(f)==v,'overlay source pin')
   d=out/k;d.parent.mkdir(parents=True,exist_ok=True)
   shutil.copyfile(f,d);need(pin(d)==v,'overlay copied pin');expected[k]=v;hook('after_overlay_file')
  need(sourceinv.get('legacy-index.html')==oldinv['index.html'],'exact old root alias missing')
  need(set(oldinv)<=set(expected),'old path deletion')
  need(all(expected[k]==v for k,v in oldinv.items() if k!='index.html'),'old direct path changed')
  met=metrics(expected);need(not met['stop'],'900MB cap');need(not met['review'] or allow_review,'720MB explicit review required')
  need(files(out)==expected,'actual candidate inventory');hook('before_seal')
  sync_tree(out);hook('after_seal');return expected
 except BaseException:
  shutil.rmtree(out,ignore_errors=True);raise
def seal(gens,stage,inv,receipt):
 # Manifest is outside website; includes trusted receipt hash, no raw scientific archive copy.
 need(files(stage)==inv,'seal inventory changed');met=metrics(inv);need(not met['stop'],'stage limit')
 descriptor=dict(schema='q310-local-stage-v1',inventory=met,receipt=receipt,head=HEAD)
 b=canonical(descriptor);rid=sha(b);folder=gens/rid
 need(not folder.exists(),'immutable release already exists')
 folder.mkdir()
 try:
  os.rename(stage,folder/'site')
  with (folder/'manifest.json').open('xb') as f:f.write(b);f.flush();os.fsync(f.fileno())
  fsync_dir(folder);fsync_dir(gens)
 except BaseException:
  shutil.rmtree(folder,ignore_errors=True);raise
 return {'schema':'q310-local-active-v1','generation':rid,'manifestSha256':rid}
def verify_generation(gens,p,expected=None):
 need(p['schema']=='q310-local-active-v1' and re.fullmatch('[a-f0-9]{64}',p['generation']) and p['generation']==p['manifestSha256'],'pointer')
 d=gens/p['generation'];b=raw(d/'manifest.json');need(sha(b)==p['manifestSha256'],'manifest pin')
 obj=json.loads(b);need(obj['schema']=='q310-local-stage-v1' and obj['head']==HEAD,'descriptor contract')
 inv=files(d/'site');need(metrics(inv)==obj['inventory'],'generation inventory changed');need(not obj['inventory']['stop'],'generation size cap')
 if expected is not None:need(inv==expected,'generation expected identity')
 return obj
def _switch(active,gens,new,hook=lambda _:None):
 old=json.loads(raw(active));verify_generation(gens,old);verify_generation(gens,new)
 try:
  atomic(active,canonical(new),hook);return 'committed'
 except OSError:
  # rename can succeed and dir fsync fail: don't blindly retry/rollback/change data.
  observed=json.loads(raw(active))
  if observed==old:
   verify_generation(gens,old);return 'retained-old'
  if observed==new:
   verify_generation(gens,new)
   try:fsync_dir(active.parent)
   except OSError:return 'durability-uncertain-new-visible'
   return 'committed-after-reconcile'
  raise RuntimeError('pointer unknown: stop, manual recovery')

def switch(active,gens,new,hook=lambda _:None):
 # Serialize local writers. A concurrent caller cannot silently clobber an
 # in-flight pointer replacement. This lock does NOT coordinate remote Pages.
 with (Path(active).parent/'writer.lock').open('ab') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX)
  return _switch(active,gens,new,hook)

def clock_ready(pointer,test_utc):
 def utc(x):
  need(isinstance(x,str) and re.fullmatch(r'\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}\.\d{3}Z',x),'canonical UTC')
  return round(datetime.datetime.fromisoformat(x.replace('Z','+00:00')).timestamp()*1000)
 now=utc(test_utc);generated=utc(pointer['generatedUtc'])
 need(type(pointer['end']) is int and generated<=now<=pointer['end'],'candidate not current at test clock')
 return now
