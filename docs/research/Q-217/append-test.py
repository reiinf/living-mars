#!/usr/bin/env python3
from pathlib import Path as P
import sys,json,shutil
from append import bind,restore,q210,sha,ROOT
w=P(sys.argv[1]);out=P(sys.argv[2]);head='56c34e324d7e97368d37b86c527acb4a57a7387c';d=w/'append-proof';d.mkdir();r=[];checks=0
def must(x):
 global checks;checks+=1;assert x
prior=None
for n in ('cold','warm','day3','day4'):
 b=w/n;nxt=d/n
 lease=sha((prior/'active.json').read_bytes()) if prior else None
 report=bind(ROOT,b/'snapshots',b/'rollups',prior,nxt,head,lease);r.append(report);prior=nxt
 if n in ('warm','day4'):
  reference=w/'single/preview/lm09-full' if n=='warm' else w/'later';must(q210.inv(reference)==q210.inv(nxt))
 if n=='warm':
  def getter(rel,limit):
   x=(nxt/rel).read_bytes();assert 0<len(x)<=limit;return x
  got=restore(d/'restored',getter);must(q210.inv(d/'restored')==q210.inv(nxt));prior=d/'restored'
  for fault in ('chunk','shell','pointer'):
   calls=0
   def invalid(rel,limit):
    global calls
    b=getter(rel,limit)
    if rel=='active.json':
     calls+=1
     if fault=='pointer' and calls>1:return b+b' '
    if fault=='chunk' and rel.startswith('shared-chunks/'):return b'bad'
    if fault=='shell' and rel=='switcher.mjs':return b'bad'
    return b
   failed=d/('bad-'+fault)
   try:restore(failed,invalid);raise AssertionError('restore accepted '+fault)
   except ValueError:pass
   must(not failed.exists());must(q210.inv(nxt)==q210.inv(d/'restored'))
  # Wrong lease cannot publish any partial stage.
  try:bind(ROOT,b/'snapshots',b/'rollups',prior,d/'bad-lease',head,'f'*64);raise AssertionError('lease')
  except ValueError:pass
  must(not (d/'bad-lease').exists())
report={'status':'PASS','checks':checks,'reports':r,'restored':got,'exactPairAndFourthBytes':True,'faults':['chunk','shell','pointer','lease']};out.write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
