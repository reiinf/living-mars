#!/usr/bin/env python3
"""Exercise final guarded bootstrap and reconcile CLI with real archived payloads."""
import json,sys,shutil,tempfile
from pathlib import Path as P
import archive as A,remote as G
from harness import Remote
def run(work,checkpoint,out):
 m2,m3,m8=[A.read_marker(work/f'site{n}'/A.MARK) for n in (2,3,8)];r=Remote();G.api=r.api;G.get_page=r.get;orig_live=G.live;orig_verify=G.verify_live
 G.live=lambda _get=None:orig_live(r.get);G.verify_live=lambda m:orig_verify(m,r.get)
 G.observed=lambda m,attempts=25:G.verify_live(m)
 G.download=lambda m,p:r.download(m,p) # wrapper must retain actual download, see below
 # Remote.download internally calls G.download; bind original function instead of recursion.
 G.download=ORIG_DOWNLOAD
 checks=[]
 def ok(name,fn):
  fn();checks.append({'check':name,'result':'PASS'})
 def no(name,fn):
  try:fn()
  except Exception as e:checks.append({'check':name,'result':'REJECTED','reason':str(e)[:200]});return
  raise AssertionError(name)
 with tempfile.TemporaryDirectory() as td:
  s=P(td);legacy=s/'legacy';shutil.copytree(checkpoint/'cp2',legacy/A.Q);r.site=legacy;r.main=m2['sourceCommit'];t=A.ms(m2['detail']['generatedUtc'])+60000
  ok('bootstrap current legacy day verified',lambda:G.preflight(None,None,m2,'advance',r.main,t))
  shutil.rmtree(legacy/A.Q);shutil.copytree(checkpoint/'cp8',legacy/A.Q)
  no('bootstrap cannot erase newer public Q21 tip',lambda:G.preflight(None,None,m2,'advance',r.main,t))
  for n,m in ((2,m2),(3,m3),(8,m8)):r.release(m,work/f'archive{n}.zip')
  r.site=work/'site2';l2=G.cas(None,None,m2);r.main=m3['sourceCommit'];r.site=work/'site3'
  state=s/'state.json';marker=s/'marker.json'
  def confirm(mode,m):
   h,ld=G.ledger();state.write_bytes(A.pack({'ref':h,'ledger':ld}));marker.write_bytes(A.pack(m))
   a=sys.argv;sys.argv=['remote.py','confirm',str(state),str(marker),mode,r.main]
   G.download=lambda x,p:download_real(r,x,p)
   try:G.main()
   finally:G.download=ORIG_DOWNLOAD;sys.argv=a
  ok('actual reconcile CLI after forward deploy crash',lambda:confirm('reconcile',m3));assert G.ledger()[1]['current']==m3
  r.site=work/'site2'
  ok('actual reconcile CLI after rollback deploy crash',lambda:confirm('reconcile',m2));assert G.ledger()[1]['current']==m2
  h,_=G.ledger();ok('actual repair confirmation no ledger change',lambda:confirm('repair',m2));assert G.ledger()[0]==h
  r.site=work/'site8';no('reconcile unexpected predecessor',lambda:confirm('reconcile',m8))
  r.site=work/'site2';r.fault='corrupt-index';no('repair confirmation requires actual repaired public bytes',lambda:confirm('repair',m2));r.fault=None
  r.site=work/'site3'
  no('stale ledger cannot repair a different observed marker',lambda:G.preflight(G.ledger()[0],m2,m2,'repair',r.main,t))
 r.server.shutdown();out.write_text(json.dumps({'status':'PASS','checks':checks,'requests':r.requests},indent=2)+'\n')
def download_real(r,m,p):
 w=G.download;G.download=ORIG_DOWNLOAD
 try:r.download(m,p)
 finally:G.download=w
ORIG_DOWNLOAD=G.download
if __name__=='__main__':run(*map(P,sys.argv[1:]))
