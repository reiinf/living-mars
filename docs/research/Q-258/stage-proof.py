#!/usr/bin/env python3
from pathlib import Path as P
import sys,json,gzip
from patch import H,q210,read,sha,pack
w=P(sys.argv[1]);srcTrace=P(sys.argv[2]);srcPlain=P(sys.argv[3]);srcGen4=P(sys.argv[4]);stages={}
for name,store in [('sourceTrace',srcTrace),('sourcePlain',srcPlain),('sourceGen4',srcGen4)]+[(n,w/n)for n in ('safe-gen4','control','oracle','broad-candidate','broad-plain','broad-gen4','candidate','worker-plain','gen4')]:
 p,ds,_=q210.validate_store(store);ed=[]
 for id,d in zip(p['retained'],ds):
  rows,days,rollups=q210.rows_of(store,id)
  record={'records':len(rows),'days':len(days),'recordDigest':sha(pack([[k,rows[k]['utcMs'],sha(pack(rows[k])),sha(pack(rollups[k])),k in days]for k in sorted(rows)])),'manifestSha256':d['manifestSha256']}
  text=(store/'releases'/id/'src/preview-raster.js').read_text();hot=None
  if ' function renderOriginal(input){' in text:hot=text[text.index(' function renderOriginal(input){'):text.index(' function renderPlanned(')].replace('renderOriginal(input)','render(input)')
  elif ' function render(input){' in text:hot=text[text.index(' function render(input){'):text.index(' return {sync,render,memory};')]
  ed.append({'id':id,'descriptor':d,'record':record,'hotBodySha256':sha(hot.encode())if hot is not None else None,'hotBodyBytes':len(hot.encode())if hot is not None else 0})
 stages[name]={'pointer':p,'editions':ed}
b=gzip.compress(json.dumps(stages,ensure_ascii=False,separators=(',',':')).encode(),mtime=0);assert len(b)<900000;(H/'stage-proof.json.gz').write_bytes(b)
