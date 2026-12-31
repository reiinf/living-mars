#!/usr/bin/env python3
"""Complete local Pages artifact with unchanged Q210 legacy base and isolated Q217 preview."""
from pathlib import Path as P
import shutil,sys,json,importlib.util
H=P(__file__).resolve().parent
sys.path.insert(0,str(H));from patch import q210,convert,module,sha
ROOT=H.parents[2];HEAD='56c34e324d7e97368d37b86c527acb4a57a7387c'
tree=module('tree',H.parent/'Q-210/source-tree.py')
def assemble(work,base,number=4):
 proof=tree.verify_base(base);raw=work/'raw';raw.mkdir();first=work/'raw-two';reports=[]
 for name in ['cold','warm','day3','day4'][:number]:
  p=work/name;old=q210.pointer(raw);expected=sha((raw/'active.json').read_bytes()) if old else None
  reports.append(q210.create_release(ROOT,p/'snapshots',p/'rollups',raw,HEAD,expected,not old))
  if name=='warm':shutil.copytree(raw,first)
 # Both complete candidates preserve the exact legacy base.
 out={}
 for mode in ('dual','single'):
  site=work/mode; q210.copy_tree_checked(base,site);checkpoint=site/'data/checkpoints';pinned=H.parent/'Q-210/public-checkpoint';
  if checkpoint.exists():assert q210.inv(checkpoint)==q210.inv(pinned),'base checkpoint differs from pinned archive'
  else:shutil.copytree(pinned,checkpoint)
  dest=site/'preview/lm09-full';dest.parent.mkdir();out[mode]=convert(first,dest,mode=='single')
  out[mode]['base']=tree.verify_base(site,prefix=True);out[mode]['baseCheckpoint']=q210.inv(checkpoint)
  out[mode]['siteBytes']=sum(p.stat().st_size for p in site.rglob('*') if p.is_file());out[mode]['siteFiles']=sum(p.is_file() for p in site.rglob('*'))
  assert all(reports[i]['assetBytes']==reports[0]['assetBytes'] for i in range(len(reports)))
 (work/'pair.json').write_text(json.dumps(out,indent=2))
 if number==4:
  out['later']=convert(raw,work/'later',True)
  assert set(out['single']['ids'].values())&set(out['later']['ids'].values()) # warm shell id retained among gen2–4
  assert not out['single']['ids'][reports[0]['edition']] in out['later']['ids'].values()
  (work/'later.json').write_text(json.dumps({'raw':reports[2:],'later':out['later']},indent=2))
 proof={'base':proof,'raw':reports,'candidates':out};(work/'assembly.json').write_text(json.dumps(proof,indent=2)+'\n');print(json.dumps(proof,indent=2))
if __name__=='__main__':assemble(P(sys.argv[1]),P(sys.argv[2]))
