#!/usr/bin/env python3
"""Inactive Q229 durable protocol with the unmodified tested Q228 renderer."""
import argparse, importlib.util, shutil, tempfile, os, json
from pathlib import Path as P
H=P(__file__).resolve().parent;ROOT=H.parents[2]
def module(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
A=module('q229archive',H.parent/'Q-229/archive.py');Q=module('q228integration',H.parent/'Q-228/integrate.py')
R=Q.q210;req=R.req
def reviewed_shell():
 with tempfile.TemporaryDirectory() as td:
  s=P(td)
  shutil.copyfile(H.parent/'Q-205/index.html',s/'index.html')
  z=(H.parent/'Q-205/switcher.mjs').read_text().replace("must(d.schema==='living-mars-static-edition-v1'","must(d.poolSchema==='q210-shared-v1'&&d.schema==='living-mars-static-edition-v1'")
  (s/'switcher.mjs').write_text(z);Q.q222.shell_patch(s)
  return {n:(s/n).read_bytes() for n in ('index.html','switcher.mjs')}
def check_shell(s):
 for n,b in reviewed_shell().items():req((s/n).read_bytes()==b,'unsupported Q228 shell migration: '+n)
def annotate(d,t):
 Q.q222.annotate(d,t)
 for group,names in {'Q-223':['patch.py','resource-cache.mjs'],'Q-228':['integrate.py']}.items():
  for n in names:d['researchSourceSha256'][group+'/'+n]=R.sha((H.parent/group/n).read_bytes())
def append(root,fixture,rollups,prior,stage,head,git_required=True):
 req(not stage.exists() and root not in stage.resolve().parents and stage.resolve()!=root,'fresh stage outside checkout')
 if prior:
  p,ds,_=R.validate_store(prior);check_shell(prior);ph=R.sha((prior/'active.json').read_bytes());R.copy_tree_checked(prior,stage)
 else:p=None;stage.mkdir();ph=None
 report=R.create_release(root,fixture,rollups,stage,head,ph,not prior,git_required)
 id_=report['edition'];t=stage/'releases'/id_;d=R.read(t/'release.json');(t/'release.json').unlink()
 Q.q222.patch_edition(t,'adaptive');Q.q223.patch_edition(t);annotate(d,t)
 if prior:
  non=lambda d:{k:v for k,v in d['files'].items() if not k.startswith('data/snapshots/')}
  req(non(ds[0])==non(d) and ds[0]['sharedAssets']['bundle']==d['sharedAssets']['bundle'],'exact same render shell/pin/asset only')
 b=R.pack(d);new=R.sha(b);(t/'release.json').write_bytes(b);t.rename(t.with_name(new))
 if not prior:Q.q222.shell_patch(stage)
 check_shell(stage)
 ptr=R.pointer(stage);ids=[new]+ptr['retained'][1:];tmp=stage/'.pointer.incoming'
 tmp.write_bytes(R.pack({'schema':ptr['schema'],'active':new,'previous':ids[1] if len(ids)>1 else None,'retained':ids}));os.replace(tmp,stage/'active.json')
 R.validate_store(stage)
 if prior:
  for i in ids[1:]:req(R.inv(prior/'releases'/i)==R.inv(stage/'releases'/i),'mutated retained edition')
  req(R.sha((prior/'active.json').read_bytes())==ph,'prior lease changed')
 return {'active':new,'retained':ids,'sourceCommit':head,'overlap':report['history'],'shellDigest':R.sha((stage/'switcher.mjs').read_bytes())}
def build(root,base,fixture,rollups,prior,out,head,git_required=True):
 req(not out.exists() and root not in out.resolve().parents,'fresh stage')
 with tempfile.TemporaryDirectory(dir=out.parent,prefix='.q235-build-')as td:
  s=P(td)/'site';R.copy_tree_checked(base,s);v=s/A.V;v.parent.mkdir(parents=True)
  result=append(root,fixture,rollups,prior,v,head,git_required);A.verified(s)
  os.rename(s,out)
 return result
if __name__=='__main__':
 a=argparse.ArgumentParser()
 for n in ('base','fixture','rollups','out'):a.add_argument(n,type=P)
 a.add_argument('--prior',type=P);a.add_argument('--head',required=True);a.add_argument('--git-required',action='store_true',required=True);x=a.parse_args()
 print(json.dumps(build(ROOT,x.base,x.fixture,x.rollups,x.prior,x.out,x.head,x.git_required)))
