#!/usr/bin/env python3
"""Incremental Q217 release in fresh scratch, preserving existing IDs.
Proof path only: no deployment, no edits to active Git workflow."""
import argparse,concurrent.futures,tempfile,shutil,os,json
from pathlib import Path as P
from patch import H,ROOT,q210,req,sha,pack,read,patch_edition,shell_patch,module

def shell_bytes():
 with tempfile.TemporaryDirectory() as td:
  s=P(td);shutil.copyfile(H.parent/'Q-205/index.html',s/'index.html');ss=(H.parent/'Q-205/switcher.mjs').read_text().replace("must(d.schema==='living-mars-static-edition-v1'","must(d.poolSchema==='q210-shared-v1'&&d.schema==='living-mars-static-edition-v1'");(s/'switcher.mjs').write_text(ss);shell_patch(s,True)
  return {n:(s/n).read_bytes() for n in ('index.html','switcher.mjs')}
def checked_shell(store):
 for n,b in shell_bytes().items():req((store/n).read_bytes()==b,'unsupported shell migration')
def bind(root,fixture,rollups,prior,out,head,expected=None):
 req(not out.exists() and root not in out.resolve().parents and out.resolve()!=root,'fresh scratch output')
 if prior:
  ph,ds,_=q210.validate_store(prior);checked_shell(prior);req(expected==sha((prior/'active.json').read_bytes()),'stale prior lease');previous=ph['retained']
 else:req(expected is None,'bootstrap only empty output');previous=[]
 with tempfile.TemporaryDirectory(dir=out.parent,prefix='.q217-build-') as td:
  stage=P(td)/'preview'
  if prior:q210.copy_tree_checked(prior,stage)
  else:stage.mkdir()
  report=q210.create_release(root,fixture,rollups,stage,head,expected,not prior);pid=report['edition'];t=stage/'releases'/pid;d=read(t/'release.json');(t/'release.json').unlink();patch_edition(t,True)
  d['researchSourceSha256'].update({f'Q-211/{n}':sha((H.parent/'Q-211'/n).read_bytes()) for n in ('state-patch.py','q211-state.js')});d['researchSourceSha256']['Q-217/patch.py']=sha((H/'patch.py').read_bytes());d['files']=q210.inv(t)
  non=lambda q:{k:v for k,v in q['files'].items() if not k.startswith('data/snapshots/')}
  if prior:
   old=ds[0];req(non(old)==non(d) and old['sharedAssets']['bundle']==d['sharedAssets']['bundle'],'data-only continuation requires exact common shell and assets')
  b=pack(d);new=sha(b);(t/'release.json').write_bytes(b);t.rename(t.with_name(new));
  if not prior:shell_patch(stage,True)
  checked_shell(stage)
  retained=[new]+previous[:q210.KEEP-1]
  # The last pointer in the completely private validated stage names only sealed Q217 editions.
  tmp=stage/'.pointer.incoming';tmp.write_bytes(pack({'schema':'living-mars-static-head-v1','active':new,'previous':previous[0] if previous else None,'retained':retained}));os.replace(tmp,stage/'active.json')
  p,_,_=q210.validate_store(stage)
  if prior:
   for i in retained[1:]:req(q210.inv(stage/'releases'/i)==q210.inv(prior/'releases'/i),'mutated retained edition')
   req(sha((prior/'active.json').read_bytes())==expected,'prior lease changed')
  req(not out.exists(),'output appeared');os.rename(stage,out)
  return {'edition':new,'previous':p['previous'],'retained':retained,'headSha256':sha((out/'active.json').read_bytes()),'overlap':report['history'],'bytes':sum(x.stat().st_size for x in out.rglob('*') if x.is_file())}
def restore(out,get,root=ROOT):
 req(not out.exists() and root not in out.resolve().parents and out.resolve()!=root,'fresh scratch restore')
 b=get('active.json',4096);req(b is not None,'missing predecessor');count=1;bytesum=len(b);budget={}
 with tempfile.TemporaryDirectory(dir=out.parent,prefix='.q217-restore-') as td:
  stage=P(td)/'preview';stage.mkdir();(stage/'active.json').write_bytes(b);p=q210.pointer(stage)
  for i in p['retained']:
   db=get('releases/'+i+'/release.json',768*1024);req(sha(db)==i,'remote descriptor digest');q210.put(stage/'releases'/i/'release.json',db);count+=1;bytesum+=len(db);d=q210.read_edition(stage,i)
   def declare(rel,v,local=None):
    req(rel not in budget or budget[rel][0]==v,'descriptor conflict');budget[rel]=(v,local)
   for rel,v in d['files'].items():declare('releases/'+i+'/'+rel,v)
   for rel,v in d['sharedAssets']['files'].items():declare('shared-assets/'+d['sharedAssets']['bundle']+'/'+rel,v,root/'assets'/rel)
   for rel,v in d['sharedChunks'].items():declare('shared-chunks/'+v['sha256']+'.json.gz',v)
  req(len(budget)<=q210.MAX_PREVIEW_FILES and sum(v['bytes'] for v,_ in budget.values())<=q210.MAX_PREVIEW,'remote total budget')
  for rel,want in {**shell_bytes(),'policy.json':None}.items():
   raw=get(rel,768*1024);req(want is None or raw==want,'remote shell differs from reviewed source');q210.put(stage/rel,raw);count+=1;bytesum+=len(raw)
  def one(kv):
   rel,(v,local)=kv;reuse=False
   if local and local.is_file() and not local.is_symlink() and local.stat().st_size==v['bytes']:
    raw=local.read_bytes();reuse=sha(raw)==v['sha256']
   if not reuse:raw=get(rel,v['bytes'])
   req(len(raw)==v['bytes'] and sha(raw)==v['sha256'],'remote payload digest '+rel);q210.put(stage/rel,raw);return (0 if reuse else len(raw),not reuse)
  with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
   for n,dl in pool.map(one,budget.items()):count+=int(dl);bytesum+=n
  q210.validate_store(stage);checked_shell(stage);req(get('active.json',4096)==b,'pointer changed while restoring');os.rename(stage,out)
  return {'pointerSha256':sha(b),'downloadBytes':bytesum+len(b),'objects':count+1,'retained':p['retained']}
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('fixture',type=P);a.add_argument('rollups',type=P);a.add_argument('out',type=P);a.add_argument('--root',type=P,default=ROOT);a.add_argument('--prior',type=P);a.add_argument('--head',required=True);a.add_argument('--expected');x=a.parse_args();print(json.dumps(bind(x.root.resolve(),x.fixture,x.rollups,x.prior,x.out.resolve(),x.head,x.expected),indent=2))
