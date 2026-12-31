#!/usr/bin/env python3
"""Direct append/recovery local assertions, same reviewed shell, four generations."""
from pathlib import Path as P
import sys,json,tempfile,shutil,hashlib,os
from integrate import H,ROOT,HEAD,q210,bind,shell_patch,module,sha,req,pack

def shell_bytes():
 with tempfile.TemporaryDirectory()as td:
  s=P(td);shutil.copyfile(H.parent/'Q-205/index.html',s/'index.html');ss=(H.parent/'Q-205/switcher.mjs').read_text().replace("must(d.schema==='living-mars-static-edition-v1'","must(d.poolSchema==='q210-shared-v1'&&d.schema==='living-mars-static-edition-v1'");(s/'switcher.mjs').write_text(ss);shell_patch(s)
  return {n:(s/n).read_bytes()for n in ('index.html','switcher.mjs')}

def checked_shell(store):
 for n,b in shell_bytes().items():req((store/n).read_bytes()==b,'unsupported shell migration')

def reviewed_bind(root,fixture,rollups,prior,out,head,expected=None):
 if prior:checked_shell(prior)
 result=bind(root,fixture,rollups,prior,out,head,expected,'adaptive');checked_shell(out);return result

def verify(work,out):
 rows=[];checks=0
 def ck(v,label):
  nonlocal checks;assert v,label;checks+=1
 prior=None;stages=[]
 for name in ('cold','warm','day3','day4'):
  p=work/name;dest=work/('incremental-'+name);expected=sha((prior/'active.json').read_bytes())if prior else None;previous=q210.inv(prior)if prior else {}
  d=reviewed_bind(ROOT,p/'snapshots',p/'rollups',prior,dest,HEAD,expected);ck(not prior or q210.inv(prior)==previous,'prior unchanged');
  if name=='warm':ck(q210.inv(dest)==q210.inv(work/'adaptive/preview/lm09-full'),'two release exact parity')
  if name=='day4':ck(q210.inv(dest)==q210.inv(work/'later'),'four release exact parity')
  rows.append(d);prior=dest;stages.append(dest)
 # Test stale lease and incompatible shell: both refuse before any file output; no mutation.
 fail=[];fixture=work/'day4/snapshots';rollups=work/'day4/rollups';base=stages[2];before=q210.inv(base)
 for kind in ('stale lease','shell mismatch'):
  p=base
  if kind=='shell mismatch':p=work/'invalid-shell';shutil.copytree(base,p);f=p/'switcher.mjs';f.write_text(f.read_text()+'\n// hostile shell change\n')
  dest=work/('failure-'+kind.replace(' ','-'));expected='f'*64 if kind=='stale lease' else sha((p/'active.json').read_bytes());pre=q210.inv(p)
  try:reviewed_bind(ROOT,fixture,rollups,p,dest,HEAD,expected)
  except Exception as e:fail.append({'kind':kind,'rejected':str(e)});ck(not dest.exists()and q210.inv(p)==pre,'no output/no mutation')
  else:raise AssertionError(kind)
 ck(q210.inv(base)==before,'original protected')
 # Reuse actual Q217 restore implementation with Q222 exact shell policy; mock published predecessor read only.
 sys.path.insert(0,str(H.parent/'Q-217'));q217append=module('q217append',H.parent/'Q-217/append.py');q217append.shell_bytes=shell_bytes;q217append.checked_shell=checked_shell
 mirror=stages[1]
 def getter(name,limit):
  p=mirror/name;req(p.is_file()and p.stat().st_size<=limit,'mirror limit');return p.read_bytes()
 recovered=work/'restored-warm';restore=q217append.restore(recovered,getter,ROOT);ck(q210.inv(recovered)==q210.inv(mirror),'restored exact')
 # Q217 restoration hashes all content; independent corrupt chunk and changed pointer tests.
 for kind in ('corrupt chunk','changed pointer'):
  outdir=work/('restore-failure-'+kind.replace(' ','-'));calls=0
  def bad(name,limit):
   nonlocal calls
   b=getter(name,limit)
   if kind=='corrupt chunk'and name.startswith('shared-chunks/'):
    return bytes([b[0]^1])+b[1:]
   if kind=='changed pointer'and name=='active.json':
    calls+=1
    if calls>1:return b+b' '
   return b
  try:q217append.restore(outdir,bad,ROOT)
  except Exception as e:fail.append({'kind':kind,'rejected':str(e)});ck(not outdir.exists(),'failed restore leaves no output')
  else:raise AssertionError(kind)
 print(json.dumps({'status':'PASS','checks':checks,'append':rows,'restore':restore,'guards':fail},indent=2));out.write_text(json.dumps({'status':'PASS','checks':checks,'append':rows,'restore':restore,'guards':fail},indent=2)+'\n')
if __name__=='__main__':verify(P(sys.argv[1]),P(sys.argv[2]))
