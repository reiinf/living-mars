#!/usr/bin/env python3
"""Real Q223 archive and Q21 shards; fault-injected local remote and Git ledger."""
import argparse, contextlib, copy, hashlib, http.server, json, os, shutil, subprocess, sys, threading, time, urllib.request
from pathlib import Path as P
import archive as A, build as B, remote as G
ROOT=A.R.ROOT;R=A.R
ORIG_GET=G.get_page
def git(repo,*args):
 return subprocess.check_output(['git','-C',str(repo),*args],stderr=subprocess.DEVNULL).decode().strip()
def rebind(store,head):
 p=R.pointer(store);old=p['active'];t=store/'releases'/old;d=R.read(t/'release.json');d['sourceCommit']=head;b=A.pack(d);new=A.sha(b);(t/'release.json').write_bytes(b);t.rename(t.with_name(new));p['active']=new;p['retained'][0]=new;(store/'active.json').write_bytes(A.pack(p));R.validate_store(store)
class Remote:
 def __init__(self):
  self.site=None;self.assets={};self.tags={};self.refs={};self.objects={};self.fault=None;self.requests=0;self.bytes=0;self.artifacts={};self.main=None
  r=self
  class Handler(http.server.BaseHTTPRequestHandler):
   def log_message(self,*a):pass
   def do_GET(self):
    n=self.path.split('?')[0].lstrip('/')
    r.requests+=1
    if n.startswith('archive/'):
     asset=r.assets.get(n.split('/')[1]);f=asset
    elif n.startswith('living-mars/'):
     n=n[len('living-mars/'):];f=r.site/n if r.site else None
    else:f=None
    if r.fault=='503':self.send_error(503);return
    if r.fault=='missing-marker' and n==A.MARK:self.send_error(404);return
    if not f or not f.is_file():self.send_error(404);return
    b=f.read_bytes()
    if r.fault=='corrupt-asset' and self.path.startswith('/archive/'):b=bytes([b[0]^1])+b[1:]
    if r.fault=='corrupt-index' and n==A.Q+'index.json':b=bytes([b[0]^1])+b[1:]
    if r.fault=='corrupt-descriptor' and n.endswith('/release.json'):b=bytes([b[0]^1])+b[1:]
    self.send_response(200);self.send_header('Content-Length',str(len(b)));self.end_headers();self.wfile.write(b);r.bytes+=len(b)
  self.server=http.server.ThreadingHTTPServer(('127.0.0.1',0),Handler);threading.Thread(target=self.server.serve_forever,daemon=True).start();self.url='http://127.0.0.1:'+str(self.server.server_address[1])+'/'
 def get(self,n,limit,missing=False):return ORIG_GET(n,limit,missing,base=self.url+'living-mars/')
 def release(self,m,z):
  self.assets[m['archiveSha256']]=z;self.tags[G.tag(m)]=m['sourceCommit']
 def obj(self,b):
  k=hashlib.sha1(A.pack(b)).hexdigest();self.objects[k]=copy.deepcopy(b);return k
 def api(self,e,method='GET',body=None):
  if e=='pages':return {'build_type':'workflow'}
  if e=='git/ref/heads/main':return {'object':{'sha':self.main}}
  if e.startswith('git/ref/tags/'):return {'object':{'sha':self.tags[e.split('/')[-1]]}}
  if e.startswith('git/matching-refs/'):
   ref=e.removeprefix('git/matching-refs/');v=self.refs.get(ref)
   if ref.startswith('tags/'):v=self.tags.get(ref.removeprefix('tags/'))
   return [{'ref':'refs/'+ref,'object':{'sha':v}}] if v else []
  if e.startswith('contents/confirmed.json?ref='):
   v=self.objects[e.split('=')[1]];t=self.objects[v['tree']];b=self.objects[t['tree'][0]['sha']]['content'];import base64;return {'encoding':'base64','content':b,'size':len(base64.b64decode(b))}
  if e.startswith('releases/tags/'):
   t=e.split('/')[-1];h=t.removeprefix('lm09-archive-');f=self.assets[h];return {'tag_name':t,'draft':False,'assets':[{'name':'lm09-archive.zip','state':'uploaded','size':f.stat().st_size,'digest':'sha256:'+h}]}
  if e in ('git/blobs','git/trees','git/commits'):return {'sha':self.obj(body)}
  if e=='git/refs':
   ref=body['ref'].removeprefix('refs/');A.req(ref not in self.refs,'ref exists');self.refs[ref]=body['sha'];return {'ref':body['ref']}
  if e.startswith('git/refs/'):
   ref=e.removeprefix('git/refs/');commit=self.objects[body['sha']];A.req(body['force'] is False and commit['parents']==[self.refs[ref]],'nonfastforward CAS');self.refs[ref]=body['sha'];return {'ref':'refs/'+ref}
  raise ValueError(e)
 def download(self,m,out):
  z=self.assets[m['archiveSha256']];orig=subprocess.run
  def run(args,*a,**k):
   if args[:3]==['gh','release','download']:
    u=self.url+'archive/'+m['archiveSha256'];p=P(args[args.index('--output')+1])
    with urllib.request.urlopen(u,timeout=20) as res,p.open('xb') as f:shutil.copyfileobj(res,f)
    return subprocess.CompletedProcess(args,0)
   return orig(args,*a,**k)
  G.subprocess.run=run
  try:G.download(m,out)
  finally:G.subprocess.run=orig
 def expire(self):self.artifacts.clear()
def main(work,base,stages,checkpoints,runtime):
 out=work/'result.json';work.mkdir(exist_ok=True);checks=[];proof={}
 def passed(name,fn):
  v=fn();checks.append({'check':name,'result':'PASS'});return v
 def rejected(name,fn):
  try:fn()
  except Exception as e:checks.append({'check':name,'result':'REJECTED','reason':str(e)[:250]});return
  raise AssertionError('NOT rejected '+name)
 # Full exact source tree verified separately against real public Git commit.
 spec=__import__('importlib.util').util.spec_from_file_location('tree',A.H.parent/'Q-210/source-tree.py');T=__import__('importlib.util').util.module_from_spec(spec);spec.loader.exec_module(T)
 proof['publicTree']=T.verify_base(base)
 gitrepo=work/'git';shutil.copytree(base,gitrepo);git(gitrepo,'init','-q');git(gitrepo,'config','user.name','Q229 local research');git(gitrepo,'config','user.email','q229@example.invalid');git(gitrepo,'add','-A');git(gitrepo,'commit','-qm','Exact public tree as local test source');h1=git(gitrepo,'rev-parse','HEAD')
 # Only docs change; new Git source identity and root bytes, no physics change.
 (gitrepo/'docs/q229-source-transition.md').write_text('Q229 local source transition test only.\n');git(gitrepo,'add','docs/q229-source-transition.md');git(gitrepo,'commit','-qm','Local next source');h2=git(gitrepo,'rev-parse','HEAD')
 newer=work/'new-base';A.gitbase(gitrepo,h2,newer);proof['sourceTransition']={'old':h1,'new':h2,'changedOnly':git(gitrepo,'diff','--name-only',h1,h2).splitlines()}
 assert proof['sourceTransition']['changedOnly']==['docs/q229-source-transition.md']
 def rawsite(n,sourcebase,head,predecessor):
  site=work/f'site{n}';shutil.copytree(sourcebase,site);shutil.copytree(checkpoints/f'cp{n}',site/A.Q);(site/A.V).parent.mkdir();shutil.copytree(stages/('candidate' if n==2 else 'gen'+str(n)),site/A.V);rebind(site/A.V,head)
  z=work/f'archive{n}.zip';m=A.seal(site,head,A.sha(A.pack(predecessor)) if predecessor else None,z);(site/A.MARK).write_bytes(A.pack(m));return site,z,m
 s2,z2,m2=rawsite(2,base,h1,None);s3,z3,m3=rawsite(3,newer,h2,m2)
 r=Remote()
 G.api=r.api;G.get_page=r.get
 # Explicit injected get used by all public methods (default args bound pre-mock).
 orig_live=G.live;orig_verify=G.verify_live
 G.live=lambda:orig_live(r.get);G.verify_live=lambda m: (verify_via(m,r.get))
 def verify_via(m,get):
  temporarily=G.live;G.live=lambda _get=None:orig_live(get)
  try:return orig_verify(m,get)
  finally:G.live=temporarily
 r.main=h1
 legacy=work/'legacy-before-bootstrap';shutil.copytree(checkpoints/'cp2',legacy/A.Q);r.site=legacy
 t2=A.ms(m2['detail']['generatedUtc'])+60000;t3=A.ms(m3['detail']['generatedUtc'])+60000
 passed('explicit bootstrap exact current source',lambda:G.preflight(None,None,m2,'advance',h1,t2))
 r.release(m2,z2);r.artifacts['run2']=z2;r.site=s2;passed('postdeployment verification all marker/index/shards/key modules',lambda:G.verify_live(m2));l2=passed('first confirmed ledger CAS',lambda:G.cas(None,None,m2));state2=G.ledger()[1]
 # Simulate fresh runner after one day artifact retention and no public page reliance for recovery.
 r.expire();assert not r.artifacts;remote2=work/'download2.zip';passed('release recovery after Pages artifact expiry',lambda:r.download(m2,remote2))
 b1=work/'old-base';A.gitbase(gitrepo,h1,b1);assert A.inventory(b1)==A.inventory(base)
 recovered2=work/'restored2';proof['restoreOld']=passed('exact old site reconstruct all leaves from remote',lambda:A.restore(remote2,m2,b1,recovered2));assert A.inventory(recovered2)==A.inventory(s2)
 rejected('old archive cannot use newer Git source',lambda:A.restore(remote2,m2,newer,work/'invalid-source'))
 shutil.rmtree(b1);shutil.rmtree(recovered2)
 r.main=h2
 passed('new source commit, same world and newer checkpoint',lambda:G.preflight(l2,m2,m3,'advance',h2,t3))
 rejected('stale main commit',lambda:G.preflight(l2,m2,m3,'advance',h1,t3))
 rejected('stale ledger lease',lambda:G.preflight('f'*40,m2,m3,'advance',h2,t3))
 rejected('coverage expired cannot advance',lambda:G.preflight(l2,m2,m3,'advance',h2,m3['detail']['coverageEndMs']+1))
 r.release(m3,z3);r.artifacts['run3']=z3
 # Uploaded durable release, deployment failed. Ledger and public site remain m2.
 rejected('failed deployment cannot confirm candidate',lambda:G.verify_live(m3));assert G.ledger()[0]==l2 and G.live()==m2
 r.expire();assert not r.artifacts
 passed('prior durable release unaffected by failed deployment',lambda:r.download(m2,work/'download2-after-failure.zip'))
 r.fault='corrupt-asset';rejected('same-size remote archive corruption',lambda:r.download(m3,work/'corrupt-download.zip'));r.fault=None
 r.fault='503';rejected('temporary service error fail closed',lambda:G.preflight(l2,m2,m3,'advance',h2,t3));r.fault=None
 r.fault='corrupt-index';rejected('corrupt public daily checkpoint blocks advance',lambda:G.preflight(l2,m2,m3,'advance',h2,t3));r.fault=None
 r.fault='corrupt-descriptor';rejected('corrupt public descriptor blocks advance',lambda:G.preflight(l2,m2,m3,'advance',h2,t3));r.fault=None
 # Deploy completed but confirmation didn't run. Old ledger cannot advance until explicit reconciliation.
 r.site=s3;rejected('public ahead of ledger prevents next deployment',lambda:G.preflight(l2,m2,m3,'advance',h2,t3))
 passed('recover exact already deployed target for reconcile',lambda:G.verify_live(m3));remote3=work/'download3.zip';passed('durable candidate readback',lambda:r.download(m3,remote3));l3=passed('reconcile commit prior lease',lambda:G.cas(l2,state2,m3));state3=G.ledger()[1]
 rejected('late CAS cannot replace newer confirmed',lambda:G.cas(l2,state2,m3))
 # Rollback exact previous source, older data, explicit only. Normal advance refuses history regression.
 rejected('normal advance refuses rollback',lambda:G.preflight(l3,m3,m2,'advance',h2,t3))
 proof['rollbackGuard']=passed('explicit rollback to exact confirmed predecessor',lambda:G.preflight(l3,m3,m2,'rollback',h2,t3))
 r.site=s2;passed('rollback live verification',lambda:G.verify_live(m2));lr=passed('rollback ledger CAS',lambda:G.cas(l3,state3,m2))
 # Reuse actual m3 as deployed state for delayed-run experiment; never fabricate dates.
 r.site=s3;stateR=G.ledger()[1];l3=G.cas(lr,stateR,m3)
 # Lost all temporary workflow artifacts and >24 h exhausted old coverage.
 r.expire();r.fault='missing-marker';passed('explicit repair guard with absent marker and matching confirmed pointer',lambda:G.preflight(l3,m3,m3,'repair',h2,t3+5*86400000));r.fault=None
 restored3=work/'restored3';proof['restoreNew']=passed('fresh restore new source exact remote artifact',lambda:A.restore(remote3,m3,newer,restored3));assert A.inventory(restored3)==A.inventory(s3)
 # Copy prior snapshot chunks only, reconstruct original producer tip from current validated Q21, then calculate missing days server-side.
 prior=work/'prior-snapshots';R.unpack_for_producer(restored3/A.V,prior)
 env=dict(os.environ,NODE_PATH=str(runtime/'node_modules'),MARS_CHECKPOINT_CHROMIUM=str(runtime/'chrome-headless-shell-linux64/chrome-headless-shell'))
 date='2027-01-07T09:36:34.000Z';producer=work/'late-producer'
 with (work/'producer.log').open('w') as f:subprocess.run(['node',str(A.H.parent/'Q-210/produce.mjs'),str(producer),date,str(prior),str(checkpoints/'cp8')],env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
 prod=json.loads((producer/'proof.json').read_bytes());proof['lateProducer']=prod
 site8=work/'site8';shutil.copytree(newer,site8);shutil.copytree(checkpoints/'cp8',site8/A.Q);(site8/A.V).parent.mkdir()
 proof['lateAppend']=B.append(ROOT,producer/'snapshots',producer/'rollups',restored3/A.V,site8/A.V,h2)
 z8=work/'archive8.zip';m8=A.seal(site8,h2,A.sha(A.pack(m3)),z8);(site8/A.MARK).write_bytes(A.pack(m8))
 # Compare actual independent sequential archive day8 incl all rows and rollups, not only manifest hash.
 expected=R.rows_of(stages/'gen8',R.pointer(stages/'gen8')['active']);actual=R.rows_of(site8/A.V,R.pointer(site8/A.V)['active']);assert actual==expected
 proof['lateExact']={'records':len(actual[0]),'archiveRows':len(actual[1]),'rollups':len(actual[2]),'rowDigest':A.sha(A.pack([[k,actual[0][k],actual[2][k]] for k in sorted(actual[0])])),'coverageGapHours':(A.ms(date)-m3['detail']['coverageEndMs'])/3600000}
 t8=A.ms(date)+60000
 passed('advance after five missed days and expired old coverage',lambda:G.preflight(l3,m3,m8,'advance',h2,t8));r.release(m8,z8);r.site=site8;passed('late deployed exact marker',lambda:G.verify_live(m8))
 proof['archiveSizes']=[m['archiveBytes'] for m in (m2,m3,m8)];proof['markers']=[m2,m3,m8];proof['remote']={'requests':r.requests,'bytes':r.bytes,'expiredArtifacts':len(r.artifacts),'durableReleases':len(r.assets)}
 proof['checks']=checks;proof['status']='PASS';out.write_text(json.dumps(proof,indent=2)+'\n');print(json.dumps({'checks':len(checks),'archiveSizes':proof['archiveSizes'],'lateExact':proof['lateExact']}))
 r.server.shutdown()
if __name__=='__main__':
 p=argparse.ArgumentParser()
 for n in ('work','base','stages','checkpoints','runtime'):p.add_argument(n,type=P)
 x=p.parse_args();main(x.work.resolve(),x.base.resolve(),x.stages.resolve(),x.checkpoints.resolve(),x.runtime.resolve())
