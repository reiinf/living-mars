#!/usr/bin/env python3
"""Q222 research integration: exact Q210 stores + Q217 single-frame + Q216 raster. No deploy."""
from pathlib import Path as P
import shutil,sys,json,importlib.util,os,tempfile,argparse
H=P(__file__).resolve().parent;ROOT=H.parents[2];HEAD='56c34e324d7e97368d37b86c527acb4a57a7387c'
def module(name,file):
 s=importlib.util.spec_from_file_location(name,file);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
q217=module('q217',H.parent/'Q-217/patch.py');q210=q217.q210;q216=module('q216',H.parent/'Q-216/patch.py');sys.path.insert(0,str(H.parent/'Q-216'));tree=module('tree',H.parent/'Q-210/source-tree.py')
req=q210.req;sha=q210.sha;pack=q210.pack;read=q210.read;rep=q210.q.replace

def patch_edition(t,mode):
 req(mode in ('baseline','adaptive'),'reviewed two modes');q217.patch_edition(t,True);q216.patch(t,mode)
 # Q217 guards live pointer/goal; integrated Q216 may still show reduced moving raster after wheel or released drag.
 # Wait until non-spinning motion has genuinely settled. Continuous user-enabled spin remains legal.
 rep(t/'src/globe.js','busy:pointer.size>0||!!goal','busy:pointer.size>0||!!goal||(!spin&&performance.now()<motionUntil)')
 # A wheel gesture that changes then restores the same zoom must not evade the interaction lease.
 rep(t/'src/q211-state.js',"['pointerdown','keydown','input','change','scroll']","['pointerdown','keydown','input','change','scroll','wheel']")

def shell_patch(store):
 q217.shell_patch(store,True);rep(store/'index.html','Q217 · только рассчитанные записи','Q222 · только рассчитанные записи')

def annotate(d,t):
 for group,names in {'Q-211':['state-patch.py','q211-state.js'],'Q-217':['patch.py'],'Q-216':['patch.py','geometry.py'],'Q-222':['integrate.py']}.items():
  d['researchSourceSha256'].update({f'{group}/{n}':sha((H.parent/group/n).read_bytes())for n in names})
 d['files']=q210.inv(t)

def convert(src,dest,mode):
 p,_,_=q210.validate_store(src);req(not dest.exists(),'destination exists');shutil.copytree(src,dest);result={}
 for old in p['retained']:
  t=dest/'releases'/old;d=read(t/'release.json');(t/'release.json').unlink();patch_edition(t,mode);annotate(d,t);b=pack(d);new=sha(b);(t/'release.json').write_bytes(b);t.rename(t.with_name(new));result[old]=new
 shell_patch(dest);a=[result[i] for i in p['retained']];(dest/'active.json').write_bytes(pack({'schema':p['schema'],'active':a[0],'previous':a[1] if len(a)>1 else None,'retained':a}));_,_,inv=q210.validate_store(dest)
 return {'mode':mode,'ids':result,'bytes':sum(x.stat().st_size for x in dest.rglob('*') if x.is_file()),'files':len(inv)}

def append_raw(work,names):
 raw=work/'raw';raw.mkdir(exist_ok=True);reports=[]
 for name in names:
  p=work/name;old=q210.pointer(raw);expected=sha((raw/'active.json').read_bytes())if old else None
  reports.append(q210.create_release(ROOT,p/'snapshots',p/'rollups',raw,HEAD,expected,not old))
  if name=='warm':shutil.copytree(raw,work/'raw-two')
 return reports

def assemble_first(work,base):
 proof=tree.verify_base(base);reports=append_raw(work,['cold','warm']);out={};first=work/'raw-two'
 for mode in ('baseline','adaptive'):
  site=work/mode;q210.copy_tree_checked(base,site);cp=site/'data/checkpoints';pinned=H.parent/'Q-210/public-checkpoint'
  if cp.exists():req(q210.inv(cp)==q210.inv(pinned),'pinned checkpoint drift')
  else:shutil.copytree(pinned,cp)
  dest=site/'preview/lm09-full';dest.parent.mkdir();out[mode]=convert(first,dest,mode);out[mode]['base']=tree.verify_base(site,prefix=True);out[mode]['baseCheckpoint']=q210.inv(cp)
  out[mode]['siteBytes']=sum(p.stat().st_size for p in site.rglob('*')if p.is_file());out[mode]['siteFiles']=sum(p.is_file()for p in site.rglob('*'))
 (work/'assembly-first.json').write_text(json.dumps({'base':proof,'raw':reports,'candidates':out},indent=2)+'\n');print(json.dumps(out,indent=2))

def assemble_later(work):
 first=read(work/'assembly-first.json');reports=append_raw(work,['day3','day4']);out=convert(work/'raw',work/'later','adaptive');req(first['candidates']['adaptive']['ids'][first['raw'][0]['edition']] not in out['ids'].values(),'retired initial')
 result={'base':first['base'],'raw':first['raw']+reports,'candidates':{**first['candidates'],'later':out}};(work/'assembly.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(out,indent=2))

def bind(root,fixture,rollups,prior,out,head,expected=None,mode='adaptive'):
 # Incremental Q217 recipe with only integrated edition patch and source pins. Private scratch and lease.
 req(not out.exists() and root not in out.resolve().parents and out.resolve()!=root,'fresh scratch output')
 if prior:
  ph,ds,_=q210.validate_store(prior);req(expected==sha((prior/'active.json').read_bytes()),'stale prior lease');previous=ph['retained'];req((prior/'index.html').read_text().count('Q222 · только рассчитанные записи')==1,'unsupported shell')
 else:req(expected is None,'bootstrap only empty output');previous=[]
 with tempfile.TemporaryDirectory(dir=out.parent,prefix='.q222-build-')as td:
  stage=P(td)/'preview'
  if prior:q210.copy_tree_checked(prior,stage)
  else:stage.mkdir()
  report=q210.create_release(root,fixture,rollups,stage,head,expected,not prior);pid=report['edition'];t=stage/'releases'/pid;d=read(t/'release.json');(t/'release.json').unlink();patch_edition(t,mode);annotate(d,t)
  non=lambda q:{k:v for k,v in q['files'].items()if not k.startswith('data/snapshots/')}
  if prior:req(non(ds[0])==non(d) and ds[0]['sharedAssets']['bundle']==d['sharedAssets']['bundle'],'exact same shell and assets')
  b=pack(d);new=sha(b);(t/'release.json').write_bytes(b);t.rename(t.with_name(new))
  if not prior:shell_patch(stage)
  retained=[new]+previous[:q210.KEEP-1];tmp=stage/'.pointer.incoming';tmp.write_bytes(pack({'schema':'living-mars-static-head-v1','active':new,'previous':previous[0]if previous else None,'retained':retained}));os.replace(tmp,stage/'active.json');p,_,_=q210.validate_store(stage)
  if prior:
   for i in retained[1:]:req(q210.inv(stage/'releases'/i)==q210.inv(prior/'releases'/i),'mutated retained edition')
   req(sha((prior/'active.json').read_bytes())==expected,'prior lease changed')
  req(not out.exists(),'output appeared');os.rename(stage,out)
 return {'edition':new,'previous':p['previous'],'retained':p['retained'],'headSha256':sha((out/'active.json').read_bytes())}

if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('action',choices=['first','later','convert']);a.add_argument('work',type=P);a.add_argument('arg',type=P,nargs='?');a.add_argument('--mode',default='adaptive');x=a.parse_args()
 if x.action=='first':assemble_first(x.work,x.arg)
 elif x.action=='later':assemble_later(x.work)
 else:print(json.dumps(convert(x.work,x.arg,x.mode)))
