"""Q319 production-only finalization; retain previous visible immutable release.
No external writes. Q318 source recipe is unchanged; the cold solver never consumes public state.
"""
import argparse, datetime, gzip, hashlib, json, os, re, shutil, sys, urllib.request, urllib.error
from pathlib import Path
BASE='https://reiinf.github.io/living-mars/docs/research/Q-295/'
LIMIT=90_000_000
HEX=re.compile(r'[a-f0-9]{64}')
class NoRedirect(urllib.request.HTTPRedirectHandler):
 def redirect_request(self,*a,**kw): return None
class Public:
 def __init__(self):self.left=LIMIT;self.opener=urllib.request.build_opener(NoRedirect())
 def get(self,k,cap,absent=False):
  # Only paths validated by pointer/descriptor/transport; no query from payload.
  req=urllib.request.Request(BASE+k,headers={'Accept-Encoding':'identity','Cache-Control':'no-cache','Pragma':'no-cache'})
  try:
   with self.opener.open(req,timeout=25) as r:
    if r.status!=200 or r.geturl()!=BASE+k:raise ValueError('unexpected HTTP status/url')
    n=min(cap,self.left);b=r.read(n+1)
    if len(b)>n:raise ValueError('public runtime cap')
    self.left-=len(b);return b
  except urllib.error.HTTPError as ex:
   if absent and ex.code==404 and ex.geturl()==BASE+k:return None
   raise

def need(v,m):
 if not v:raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def canonical_time(x):
 need(isinstance(x,str) and re.fullmatch(r'\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d\.\d{3}Z',x),'UTC string')
 return round(datetime.datetime.fromisoformat(x.replace('Z','+00:00')).timestamp()*1000)
def prop(path,value):
 path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(value)
def get_pointer(public):return public.get('active.json',16384,absent=True)
def materialize(public,raw,site,st,verify_release,active):
 """Fetch only complete immutable graph, never raw simulation checkpoint. Fail closed."""
 p=json.loads(raw);need(p['schema']=='living-mars-active-release-v1' and HEX.fullmatch(p['descriptorSha256']) and p['release']=='ed-'+p['descriptorSha256'],'pointer identity')
 need(p['identity']==active['identity'],'previous world identity differs: migration review required')
 need(canonical_time(p['generatedUtc'])<canonical_time(active['generatedUtc']) and type(p['end']) is int and p['end']>=canonical_time(p['generatedUtc']),'previous chronology')
 base=site/'docs/research/Q-295';ep=p['release'];desc=public.get(ep+'/release.json',1_000_000);need(sha(desc)==p['descriptorSha256'],'descriptor pin');d=json.loads(desc)
 need(d['schema']=='living-mars-rollover-release-v1' and d['workerProtocol']=='living-mars-current-prime-v1' and d['identity']==p['identity'] and d['generatedUtc']==p['generatedUtc'],'previous descriptor')
 need(isinstance(d['files'],list) and 0<len(d['files'])<=64,'descriptor entries cap')
 def pinned(k,a,maxbytes):
  n=a['bytes'];h=a['sha256'];need(type(n) is int and 0<n<=maxbytes and HEX.fullmatch(h),'object pin/cap');b=public.get(k,n);need(len(b)==n and sha(b)==h,'object exact digest');return b
 prop(base/ep/'release.json',desc);seen=set()
 for a in d['files']:
  k=st.name(a['path']);need(k not in seen and re.fullmatch(r'(?:src/)?[A-Za-z0-9._-]+',k) and k!='release.json','descriptor path');seen.add(k);prop(base/ep/k,pinned(ep+'/'+k,a,8_000_000))
 b=(base/ep/'src/transport-pin.mjs').read_bytes();prefix=b'export const TRANSPORT=Object.freeze(';suffix=b');\n';need(b.startswith(prefix) and b.endswith(suffix),'transport literal');t=b[len(prefix):-len(suffix)];need(sha(t)==d['transportSha256'],'transport pin');q=json.loads(t)
 refs=[q['boot'],*q['shards'],*q['groups']];need(0<len(refs)<=4096,'pool entries cap')
 for a in refs:
  k=a['file'];need(re.fullmatch(r'(?:boot|daily|group)-[a-f0-9]{64}\.bin',k) and k.split('-',1)[1][:-4]==a['sha256'],'pool path/digest');dest=base/'pool'/k
  if dest.exists():need(st.pin(dest)=={'bytes':a['bytes'],'sha256':a['sha256']},'duplicate object conflict')
  else:prop(dest,pinned('pool/'+k,a,16_000_000))
 ptr=site/'prior-pointer.json';ptr.write_bytes(raw);pr,dd,inv,pool=verify_release(site,ptr,sha(raw));need(pr==p,'verified previous pointer');return ptr,pr,inv,pool

def finalize(repo,workspace,public):
 sys.path.insert(0,str(repo/'docs/research/Q-310'));import stage as st;from candidate import verify_release
 st.HEAD=os.environ['Q318_SOURCE_COMMIT'];need(HEX.fullmatch(st.HEAD+'0'*24) is not None,'source SHA')
 w=workspace/'stage';report=json.loads((w/'stage-receipt.json').read_bytes());need(report['status']=='PASS-local-preview' and report['head']==st.HEAD and report['browser']['status']=='PASS','verified stage');gens=w/'generations';p=report['candidatePointer'];g=st.verify_generation(gens,p);site=gens/p['generation']/'site';inv=st.files(site);need(st.metrics(inv)==report['candidate'] and not report['candidate']['review'] and not report['candidate']['stop'],'sealed inventory/cap')
 base=site/'docs/research/Q-295';newraw=(base/'active.json').read_bytes();active,_,_,_=verify_release(site,base/'active.json',sha(newraw));need(active==report['receipt']['active'],'new release pointer')
 raw=get_pointer(public);prior_sha=sha(raw) if raw is not None else 'absent';prior=None;added=0
 if raw is not None:
  scratch=workspace/'retained-public';scratch.mkdir();ptr,prior,oldinv,pool=materialize(public,raw,scratch,st,verify_release,active)
  fresh=workspace/'retained-stage';shutil.copytree(site,fresh,copy_function=shutil.copyfile);expected=dict(inv)
  rel='docs/research/Q-295/';src=scratch/rel
  for srcdir,destdir,entries in [(src/prior['release'],rel+prior['release']+'/',oldinv),(src/'pool',rel+'pool/',pool)]:
   for k,v in entries.items():
    n=destdir+k;st.name(n);need(st.allowed(n),'retained path not allowed');dest=fresh/n
    if n in expected:need(expected[n]==v,'immutable collision')
    else:dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(srcdir/k,dest);expected[n]=v;added+=v['bytes']
    need(st.pin(dest)==v,'retained bytes')
  need(st.files(fresh)==expected,'retained inventory');met=st.metrics(expected);need(not met['review'] and not met['stop'],'site cap after retention')
  verify_release(fresh,ptr,prior_sha);verify_release(fresh,fresh/rel/'active.json',sha(newraw));st.sync_tree(fresh)
  p=st.seal(gens,fresh,expected,{'q318':report['candidatePointer'],'active':active,'retained':prior,'priorPointerSHA':prior_sha});st.verify_generation(gens,p,expected);site=gens/p['generation']/'site';inv=expected
 need(get_pointer(public)==raw,'live pointer moved during stage, retry fresh')
 return {'schema':'q319-final-production-stage-v1','sourceCommit':st.HEAD,'mode':'cold-no-shadow-initial' if prior is None else 'cold-no-shadow-retain-previous','active':active,'activePointerSHA':sha(newraw),'prior':prior,'priorPointerSHA':prior_sha,'retainedBytesAdded':added,'generation':p,'site':str(site),'inventory':st.metrics(inv)}
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('repo',type=Path);a.add_argument('workspace',type=Path);args=a.parse_args();r=finalize(args.repo.resolve(),args.workspace.resolve(),Public());path=args.workspace/'production-receipt.json';path.write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2))
