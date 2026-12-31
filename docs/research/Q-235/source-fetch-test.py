#!/usr/bin/env python3
"""Actual shallow source fetch against a scratch Git remote; no live tags or refs."""
import argparse,json,subprocess,tempfile
from pathlib import Path as P
H=P(__file__).resolve().parent
def run(repo,*a,expect=0):
 p=subprocess.run(['git','-C',str(repo),*a],capture_output=True,text=True);assert p.returncode==expect,(a,p.stderr);return p.stdout.strip()
def main(root,work,out,old,new):
 work.mkdir(exist_ok=True);remote=work/'remote.git';subprocess.run(['git','init','--bare','-q',str(remote)],check=True)
 obj=P(run(root,'rev-parse','--git-path','objects'));obj=(root/obj).resolve() if not obj.is_absolute() else obj
 (remote/'objects/info/alternates').write_text(str(obj)+'\n');tag='lm09-archive-'+'a'*64
 run(remote,'update-ref','refs/tags/'+tag,old)
 results=[]
 for name,want in [('exact',old),('moved-tag',new)]:
  client=work/name;subprocess.run(['git','init','-q',str(client)],check=True);run(client,'remote','add','origin',remote.as_uri())
  p=subprocess.run(['git','-C',str(client),'cat-file','-e',want+'^{commit}'],capture_output=True);assert p.returncode!=0
  r=subprocess.run(['bash',str(H/'fetch-source.sh'),want,tag],cwd=client,capture_output=True,text=True)
  got=run(client,'rev-parse','FETCH_HEAD');assert got==old and run(client,'rev-parse','--is-shallow-repository')=='true';assert not run(client,'for-each-ref','--format=%(refname)')
  assert (r.returncode==0)==(name=='exact')
  results.append({'name':name,'expected':want,'actual':got,'result':'PASS' if r.returncode==0 else 'REJECTED','shallow':True,'refWrites':0})
 out.write_text(json.dumps({'status':'PASS','checks':results,'realRemoteWrites':0},indent=2)+'\n')
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('repo',type=P);p.add_argument('work',type=P);p.add_argument('out',type=P);p.add_argument('old');p.add_argument('new');x=p.parse_args();main(x.repo.resolve(),x.work.resolve(),x.out.resolve(),x.old,x.new)
