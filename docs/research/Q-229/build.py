#!/usr/bin/env python3
"""Fresh whole-site composition using reviewed Q217/Q223 static preview, not Q228."""
import argparse, importlib.util, shutil, tempfile, os, json
from pathlib import Path as P
import archive as A
H=A.H;R=A.R;ROOT=R.ROOT
s=importlib.util.spec_from_file_location('q223',H.parent/'Q-223/patch.py');P223=importlib.util.module_from_spec(s);s.loader.exec_module(P223)
def append(root,fixture,rollups,prior,stage,head,git_required=False):
 assert not stage.exists()
 if prior:
  p,ds,_=R.validate_store(prior);ph=A.sha((prior/'active.json').read_bytes());R.copy_tree_checked(prior,stage)
 else:p=None;stage.mkdir();ph=None
 report=R.create_release(root,fixture,rollups,stage,head,ph,not prior,git_required)
 id_=report['edition'];t=stage/'releases'/id_;d=R.read(t/'release.json');(t/'release.json').unlink()
 P223.q217.patch_edition(t,True);P223.patch_edition(t)
 d['researchSourceSha256'].update({f'Q-211/{n}':A.sha((H.parent/'Q-211'/n).read_bytes()) for n in ('state-patch.py','q211-state.js')});d['researchSourceSha256']['Q-217/patch.py']=A.sha((H.parent/'Q-217/patch.py').read_bytes())
 for n in ('patch.py','resource-cache.mjs'):d['researchSourceSha256']['Q-223/'+n]=A.sha((H.parent/'Q-223'/n).read_bytes())
 d['files']=R.inv(t);b=A.pack(d);new=A.sha(b);(t/'release.json').write_bytes(b);t.rename(t.with_name(new))
 if not prior:P223.q217.shell_patch(stage,True)
 else:
  nondata=lambda d:{k:v for k,v in d['files'].items() if not k.startswith('data/snapshots/')}
  A.req(nondata(ds[0])==nondata(d) and ds[0]['sharedAssets']['bundle']==d['sharedAssets']['bundle'],'changed render shell or assets; separate migration review')
  A.req((prior/'index.html').read_bytes()==(stage/'index.html').read_bytes() and (prior/'switcher.mjs').read_bytes()==(stage/'switcher.mjs').read_bytes(),'shell mismatch')
 ptr=R.pointer(stage);ids=[new]+ptr['retained'][1:];(stage/'active.json').write_bytes(A.pack({'schema':ptr['schema'],'active':new,'previous':ids[1] if len(ids)>1 else None,'retained':ids}))
 R.validate_store(stage)
 if prior:
  for i in ids[1:]:A.req(R.inv(prior/'releases'/i)==R.inv(stage/'releases'/i),'retained changes')
  A.req(ph==A.sha((prior/'active.json').read_bytes()),'prior lease changed')
 return {'active':new,'retained':ids,'sourceCommit':head,'overlap':report['history']}
if __name__=='__main__':
 a=argparse.ArgumentParser()
 for n in ('base','fixture','rollups','out'):a.add_argument(n,type=P)
 a.add_argument('--prior',type=P);a.add_argument('--head',required=True);a.add_argument('--git-required',action='store_true');x=a.parse_args()
 assert not x.out.exists()
 with tempfile.TemporaryDirectory(dir=x.out.parent,prefix='.q229-build-') as td:
  s=P(td)/'site';R.copy_tree_checked(x.base,s);v=s/A.V;v.parent.mkdir(parents=True)
  result=append(ROOT,x.fixture,x.rollups,x.prior,v,x.head,x.git_required)
  A.verified(s);os.rename(s,x.out)
 print(json.dumps(result))
