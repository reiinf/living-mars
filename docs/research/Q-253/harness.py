#!/usr/bin/env python3
"""Actual Q246 canonical archive -> Q241 packed backup -> independently restored -> additive thin portal."""
import argparse,sys,shutil,time,os,json,gzip
from pathlib import Path as P
import project as T
A=T.A;R=T.R
sys.path.insert(0,str(T.H.parent/'Q-241'))
import catalog as C
def main(work,base,stages,checkpoints,head):
 out=work/'run';out.mkdir(exist_ok=True);remote=out/'packs';remote.mkdir(exist_ok=True)
 prior=None;prev=None;proof=[];guards=[]
 def reject(name,fn):
  try:fn()
  except Exception as e:guards.append({'name':name,'error':str(e)[:256]})
  else:raise AssertionError(name)
 for n,name in enumerate(('gen1','worker-plain','gen3','gen4'),1):
  stage=stages/name;cp=checkpoints/f'cp{n}'
  for _ in range(300):
   if (stage/'active.json').exists() and (stages/(name+'.json')).stat().st_size>0 and (cp/'index.json').exists():break
   time.sleep(2)
  assert (stage/'active.json').exists() and (cp/'index.json').exists()
  baseline=out/f'base{n}';shutil.copytree(base,baseline);shutil.copytree(cp,baseline/A.Q)
  canonical=out/f'canonical{n}';shutil.copytree(baseline,canonical);(canonical/A.V).parent.mkdir();shutil.copytree(stage,canonical/A.V)
  canonicalinv=A.inventory(canonical);detail=A.verified(canonical)
  catdir=out/f'catalog{n}';m,stats=C.seal(canonical,head,prior,prev/'catalog.json.gz' if prev else None,catdir)
  cat=C.parse(catdir/'catalog.json.gz',m)
  for p in (catdir/'packs').glob('*.zip'):
   dst=remote/p.name
   if dst.exists():assert A.digest(dst)==A.digest(p)
   else:shutil.copyfile(p,dst)
  restored=out/f'restored{n}';rep=C.restore(catdir/'catalog.json.gz',m,base,restored,lambda h,d,p:shutil.copyfile(remote/(h+'.zip'),p))
  assert {k:v for k,v in A.inventory(restored).items() if k!=A.MARK}==canonicalinv and A.verified(restored)==detail
  thin=out/f'thin{n}';projection=T.project(restored,baseline,thin,head)
  # Daily source/catalog and thin edition pins are deliberately distinct; previous retained maps preserve exact source.
  if n>1:
   priorp=proof[-1]['projection'];old=priorp['editions'][0]
   assert projection['editions'][1]['edition']==old['edition'] and projection['editions'][1]['canonicalEdition']==old['canonicalEdition']
  assert projection['canonicalPreviewBytes']-projection['bytes']>27_000_000
  proof.append({'generation':n,'archiveMarker':m,'archiveRestore':rep,'catalog':stats,'projection':projection,'canonicalBytes':sum(v['bytes'] for v in canonicalinv.values()),'remotePackBytes':sum(p.stat().st_size for p in remote.glob('*.zip'))})
  if n==1:
   # Exact same-length map tampering: reject before copying output. Mutable root assets cannot silently break old pin.
   path=next((baseline/'assets').rglob('*.webp'));orig=path.read_bytes();path.write_bytes(bytes([orig[0]^1])+orig[1:])
   try:reject('root map digest mismatch before thin projection',lambda:T.project(restored,baseline,out/'bad-map',head))
   finally:path.write_bytes(orig)
   reject('wrong source lease',lambda:T.project(restored,baseline,out/'bad-source','0'*40))
   (baseline/T.MOUNT).mkdir(parents=True)
   try:reject('existing mount collision',lambda:T.project(restored,baseline,out/'collision',head))
   finally:(baseline/T.MOUNT).rmdir();(baseline/'preview').rmdir()
   packid,d=next(iter(cat['packs'].items()));corrupt=out/'corrupt.zip';b=(remote/(packid+'.zip')).read_bytes();corrupt.write_bytes(bytes([b[0]^1])+b[1:])
   reject('same length durable pack corruption',lambda:list(C.pack_objects(corrupt,packid,d)))
  prior=m;prev=catdir
  # canonical full and restored full were both audited, but keep only Q241 immutable
  # source/packs and thin physical build after proof; no public material affected.
  shutil.rmtree(canonical);shutil.rmtree(restored)
  print(json.dumps({'generation':n,'bytes':projection['bytes'],'siteBytes':projection['siteBytes'],'archivePackBytes':rep['packBytes']}),flush=True)
 proofobj={'status':'PASS','source':head,'runs':proof,'guards':guards,'IXChanged':False,'publicRoutesChanged':False}
 (out/'proof.json.gz').write_bytes(gzip.compress(A.pack(proofobj),compresslevel=9,mtime=0))
if __name__=='__main__':
 p=argparse.ArgumentParser()
 for n in ('work','base','stages','checkpoints'):p.add_argument(n,type=P)
 p.add_argument('--head',required=True);x=p.parse_args();main(x.work.resolve(),x.base.resolve(),x.stages.resolve(),x.checkpoints.resolve(),x.head)
