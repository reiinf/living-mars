#!/usr/bin/env python3
"""Q228: Q222 adaptive/atomic + Q223 bounded resources, scratch only."""
from pathlib import Path as P
import shutil,json,importlib.util,argparse
H=P(__file__).resolve().parent
def module(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
q222=module('q222',H.parent/'Q-222/integrate.py')
q223=module('q223',H.parent/'Q-223/patch.py')
# Q216 adds a raster timing statement immediately before Q223's coarse update anchor.
# Preserve measurement boundary while combining the two exact upstream patches.
original_region=q223.region
def integrated_region(s,a,b,v):
 if a==' let pending=false,missing=false,ready=0;':
  a=' const rasterTime=performance.now();let pending=false,missing=false,ready=0;'
  v=' const rasterTime=performance.now();\n'+v
 return original_region(s,a,b,v)
q223.region=integrated_region
q210=q222.q210;sha=q210.sha;pack=q210.pack;read=q210.read;req=q210.req
def convert(src,dest,candidate):
 p,_,_=q210.validate_store(src);req(not dest.exists(),'destination exists');shutil.copytree(src,dest);ids={}
 for old in p['retained']:
  t=dest/'releases'/old;d=read(t/'release.json');(t/'release.json').unlink()
  q222.patch_edition(t,'adaptive')
  (q223.patch_edition if candidate else q223.diagnostic_baseline)(t)
  q222.annotate(d,t)
  for group,names in {'Q-223':['patch.py','resource-cache.mjs'],'Q-228':['integrate.py']}.items():
   for n in names:d['researchSourceSha256'][group+'/'+n]=sha((H.parent/group/n).read_bytes())
  b=pack(d);new=sha(b);(t/'release.json').write_bytes(b);t.rename(t.with_name(new));ids[old]=new
 q222.shell_patch(dest);a=[ids[i] for i in p['retained']];(dest/'active.json').write_bytes(pack({'schema':p['schema'],'active':a[0],'previous':a[1] if len(a)>1 else None,'retained':a}));_,_,inv=q210.validate_store(dest)
 return {'ids':ids,'bytes':sum(x.stat().st_size for x in dest.rglob('*') if x.is_file()),'files':len(inv)}
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('source',type=P);a.add_argument('dest',type=P);a.add_argument('--baseline',action='store_true');x=a.parse_args();print(json.dumps(convert(x.source,x.dest,not x.baseline)))
