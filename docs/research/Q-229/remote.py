#!/usr/bin/env python3
"""GitHub transport for inactive workflow. No calls on import; no secrets archived."""
import argparse, base64, json, os, re, subprocess, tempfile, time, urllib.error, urllib.request, uuid
from pathlib import Path as P
import archive as A
REPO='reiinf/living-mars';PREFIX='repos/'+REPO;REF='heads/lm09-published';PAGE='https://reiinf.github.io/living-mars/'
def api(endpoint,method='GET',body=None):
 args=['gh','api','--method',method,PREFIX+'/'+endpoint]
 if body is not None:args+=['--input','-']
 p=subprocess.run(args,input=json.dumps(body).encode() if body is not None else None,capture_output=True,timeout=60)
 if p.returncode:raise RuntimeError('GitHub API failed '+endpoint+' '+p.stderr.decode()[-300:])
 return json.loads(p.stdout)
def matching(ref):
 rows=api('git/matching-refs/'+ref);rows=[x for x in rows if x['ref']=='refs/'+ref];A.req(len(rows)<=1,'ambiguous ref');return rows[0]['object']['sha'] if rows else None
def gitref(ref):return api('git/ref/'+ref)['object']['sha']
def tag(m):return 'lm09-archive-'+m['archiveSha256']
def ld_validate(x):
 A.req(set(x)=={'schema','current','previous'} and x['schema']=='living-mars-confirmed-v1','ledger shape')
 A.validate_marker(x['current'])
 if x['previous']:A.validate_marker(x['previous'])
 return x
def ledger():
 h=matching(REF)
 if not h:return None,None
 c=api('contents/confirmed.json?ref='+h);A.req(c['encoding']=='base64' and c['size']<=32768,'ledger bytes');v=base64.b64decode(c['content']);A.req(len(v)==c['size'],'ledger length')
 return h,ld_validate(json.loads(v))
def cas(expected,old,m):
 now,existing=ledger();A.req(now==expected and existing==old,'ledger changed before commit')
 x={'schema':'living-mars-confirmed-v1','current':m,'previous':old['current'] if old else None}
 blob=api('git/blobs','POST',{'content':base64.b64encode(A.pack(x)).decode(),'encoding':'base64'})['sha']
 tree=api('git/trees','POST',{'tree':[{'path':'confirmed.json','mode':'100644','type':'blob','sha':blob}]})['sha']
 commit=api('git/commits','POST',{'message':'Confirm observed LM09 archive '+m['archiveSha256'],'tree':tree,'parents':[expected] if expected else []})['sha']
 if expected:api('git/refs/'+REF,'PATCH',{'sha':commit,'force':False})
 else:api('git/refs','POST',{'ref':'refs/'+REF,'sha':commit})
 A.req(ledger()==(commit,x),'ledger CAS confirmation');return commit
class NoRedirect(urllib.request.HTTPRedirectHandler):
 def redirect_request(self,*a,**k):return None
def get_page(path,limit,missing=False,base=PAGE):
 A.req(A.pathok(path) and 0<limit<=35_000_000,'public fetch bound')
 u=base+path+'?q229='+uuid.uuid4().hex;op=urllib.request.build_opener(NoRedirect())
 try:
  with op.open(urllib.request.Request(u,headers={'Accept-Encoding':'identity','Cache-Control':'no-cache','User-Agent':'LM09-Q229'}),timeout=15) as r:
   A.req(r.status==200 and r.geturl()==u,'public response')
   n=r.headers.get('Content-Length');A.req(n is None or n.isdigit() and int(n)<=limit,'HTTP declared budget')
   b=r.read(limit+1);A.req(0<len(b)<=limit,'HTTP actual budget');return b
 except urllib.error.HTTPError as e:
  if missing and e.code in (404,410):return None
  raise
def live(get=get_page):
 b=get(A.MARK,32768,True)
 if b is None:return None
 m=A.validate_marker(json.loads(b));A.req(A.pack(m)==b,'noncanonical marker');return m
def verify_live(m,get=get_page):
 A.req(live(get)==m,'public marker not target');d=m['detail']
 def check(n,h,limit):
  b=get(n,limit);A.req(A.sha(b)==h,'public digest '+n);return b
 p=json.loads(check(A.V+'active.json',d['pointerSha256'],4096));A.req(p['active']==d['active'],'active pointer')
 rel=A.V+'releases/'+d['active']+'/'
 desc=json.loads(check(rel+'release.json',d['active'],768*1024))
 A.req(desc['sourceCommit']==m['sourceCommit'] and desc['identity']==d['identity'],'public source identity')
 for n in ('index.html','src/static-adapter.js','data/snapshots/manifest.json','data/snapshots/rollups/manifest.json'):
  x=desc['files'][n];check(rel+n,x['sha256'],x['bytes'])
 # Each Q21 shard must be publicly exact, not only index.
 x=json.loads(check(A.Q+'index.json',d['checkpoint']['indexSha256'],131072))
 for f in x['shards']:check(A.Q+f['href'],f['sha256'],f['bytes'])
 A.req(live(get)==m,'public marker changed during verification');return True
def observed(m,attempts=25):
 for i in range(attempts):
  try:return verify_live(m)
  except Exception:
   if i==attempts-1:raise
   time.sleep(12)
def download(m,out):
 A.validate_marker(m);A.req(not out.exists(),'fresh remote download')
 t=tag(m);A.req(gitref('tags/'+t)==m['sourceCommit'],'archive source tag')
 v=api('releases/tags/'+t);A.req(v['tag_name']==t and not v['draft'],'archive release')
 assets=[x for x in v['assets'] if x['name']=='lm09-archive.zip']
 A.req(len(assets)==1,'unique archive asset');a=assets[0];A.req(a['state']=='uploaded' and a['size']==m['archiveBytes'] and a.get('digest')=='sha256:'+m['archiveSha256'],'remote asset metadata digest')
 subprocess.run(['gh','release','download',t,'--repo',REPO,'--pattern','lm09-archive.zip','--output',str(out)],check=True,timeout=180)
 A.parse(out,m)
def upload(m,z):
 A.parse(z,m);A.req(z.name=='lm09-archive.zip','canonical asset filename');t=tag(m)
 if matching('tags/'+t) is None:
  subprocess.run(['gh','release','create',t,str(z)+'#lm09-archive.zip','--repo',REPO,'--target',m['sourceCommit'],'--title',t,'--notes','LM-09 durable recovery archive; not a deployment confirmation.','--prerelease','--latest=false'],check=True,timeout=180)
 # Never clobber an asset, and never trust upload metadata without readback.
 with tempfile.TemporaryDirectory() as td:download(m,P(td)/'readback.zip')
def preflight(expected,prior,candidate,op,source,now=None):
 h,ld=ledger();A.req(h==expected and (ld['current'] if ld else None)==prior,'ledger lease')
 lm=live();lf=A.sha(A.pack(lm)) if lm else None
 A.req(api('pages')['build_type']=='workflow' and gitref('heads/main')==source,'Pages/source changed')
 if not prior:
  A.req(lm is None and get_page(A.V+'active.json',4096,True) is None,'bootstrap only empty preview')
  # Bootstrap must not overwrite newer live legacy Q21 checkpoint.
  ix=json.loads(get_page(A.Q+'index.json',131072));c=candidate['detail']['checkpoint']
  A.req(ix['schema']=='living-mars-checkpoints-v1' and ix['worldSha256']==c['worldSha256'] and ix['lastCompletedDay']<=c['lastCompletedDay'] and A.ms(ix['generatedUtc'])<=A.ms(c['generatedUtc']),'bootstrap legacy checkpoint regression')
 elif op=='repair':
  A.req(lm is None or lm==prior,'repair would replace changed public marker')
  b=get_page(A.V+'active.json',4096,True)
  A.req(b is None or A.sha(b)==prior['detail']['pointerSha256'],'repair active pointer differs')
 else:verify_live(prior)
 result={'operation':'repair','coverageExhausted':(now or A.nowms())>candidate['detail']['coverageEndMs']} if op=='repair' and candidate==prior else A.recovery_guard(candidate,prior,source,now or A.nowms(),lf,op)
 if op=='rollback':A.req(ld and ld['previous']==candidate,'rollback target not previous confirmed')
 # Check again *after* network verification. GitHub concurrency is required too.
 A.req(ledger()[0]==expected and gitref('heads/main')==source and live()==lm,'lease changed while checking')
 return result
def main():
 a=argparse.ArgumentParser();sub=a.add_subparsers(dest='op',required=True)
 p=sub.add_parser('state');p.add_argument('out',type=P)
 p=sub.add_parser('live');p.add_argument('out',type=P)
 for name in ('download','upload'):
  p=sub.add_parser(name);p.add_argument('marker',type=P);p.add_argument('archive',type=P)
 for name in ('guard','confirm'):
  p=sub.add_parser(name);p.add_argument('state',type=P);p.add_argument('candidate',type=P);p.add_argument('operation',choices=['advance','rollback','repair','reconcile']);p.add_argument('head')
 x=a.parse_args()
 if x.op=='live':
  m=live();A.req(m is not None,'missing public marker');x.out.write_bytes(A.pack(m));return
 if x.op=='state':
  h,l=ledger();x.out.write_bytes(A.pack({'ref':h,'ledger':l}));return
 if x.op in ('download','upload'):globals()[x.op](A.read_marker(x.marker),x.archive);return
 s=json.loads(x.state.read_bytes());old=s['ledger'];prior=old['current'] if old else None;m=A.read_marker(x.candidate)
 if x.op=='guard':print(json.dumps(preflight(s['ref'],prior,m,x.operation,x.head)));return
 A.req(gitref('heads/main')==x.head and ledger()==(s['ref'],old),'source/ledger changed before confirmation')
 if x.operation=='reconcile' and (m==prior or old and m==old['previous']):
  # Crash after an explicitly authorized rollback or repair, not another deployment.
  if m!=prior:A.req(prior['predecessor']==A.sha(A.pack(m)),'reconcile rollback relationship')
 elif x.operation in ('advance','reconcile'):
  A.req(m['predecessor']==(A.sha(A.pack(prior)) if prior else None),'confirmation predecessor')
  if x.operation=='advance':A.req(m['sourceCommit']==x.head,'candidate source changed')
  if prior:
   p=prior['detail'];c=m['detail']
   A.req(c['identity']==p['identity'] and c['checkpoint']['worldSha256']==p['checkpoint']['worldSha256'] and A.ms(c['generatedUtc'])>A.ms(p['generatedUtc']) and c['coverageEndMs']>=p['coverageEndMs'] and c['checkpoint']['lastCompletedDay']>=p['checkpoint']['lastCompletedDay'] and A.ms(c['checkpoint']['generatedUtc'])>=A.ms(p['checkpoint']['generatedUtc']),'reconcile identity/history changed')
 elif x.operation=='repair':A.req(prior==m,'repair must use exact confirmed marker')
 else:A.req(old and old['previous']==m,'rollback not confirmed predecessor')
 # Reconcile is manually authorized, using the exact *currently observed* marker.
 observed(m)
 with tempfile.TemporaryDirectory() as td:download(m,P(td)/'archive.zip')
 observed(m,attempts=1)
 A.req(gitref('heads/main')==x.head,'source moved during confirmation')
 if x.operation=='repair' or m==prior:print(s['ref'])
 else:print(cas(s['ref'],old,m))
if __name__=='__main__':main()
