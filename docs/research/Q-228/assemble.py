#!/usr/bin/env python3
"""Eight actual precomputed daily windows, bounded preview only; no deploy."""
from pathlib import Path as P
import argparse,shutil,json,sys
from integrate import H,q210,convert,sha,pack,read
ROOT=H.parents[2];HEAD='56c34e324d7e97368d37b86c527acb4a57a7387c'
def record_digest(store,id):
 d,a,r=q210.rows_of(store,id);return {'records':len(d),'days':len(a),'recordDigest':sha(pack([[k,d[k]['utcMs'],sha(pack(d[k])),sha(pack(r[k])),k in a] for k in sorted(d)])),'manifestSha256':sha((store/'releases'/id/'data/snapshots/manifest.json').read_bytes())}
def assemble(work,producer):
 # producer contains cold,warm,day3...day8 exact Q210 outputs. Each may be a symlink
 # to a separately calculated scratch directory; artifact itself contains no symlink.
 raw=work/'raw-series';raw.mkdir();reports=[];ids=[]
 for n in range(1,9):
  b=producer/(['cold','warm'][n-1] if n<=2 else 'day'+str(n));old=q210.pointer(raw);lease=sha((raw/'active.json').read_bytes()) if old else None
  report=q210.create_release(ROOT,b/'snapshots',b/'rollups',raw,HEAD,lease,not old);d=record_digest(raw,report['edition']);prod=read(b/'proof.json');assert d['records']==prod['stats']['frames'] and d['manifestSha256']==prod['manifestSha256']
  stage=None
  if n==2:
   for mode in ('baseline','candidate'):
    dest=work/mode
    stage_mode=convert(raw,dest,mode=='candidate')
    p,ds,_=q210.validate_store(dest);assert record_digest(dest,p['active'])==d
    ids.append({'mode':mode,'generation':n,'mapping':stage_mode,'pointer':p,'descriptor':ds[0]})
  if n>=3:
   dest=work/('gen'+str(n));stage=convert(raw,dest,True);p,ds,_=q210.validate_store(dest);assert record_digest(dest,p['active'])==d
   ids.append({'mode':'candidate','generation':n,'mapping':stage,'pointer':p,'descriptor':ds[0]})
  reports.append({'generation':n,'raw':report,'producer':prod,'record':d})
 proof={'status':'PASS','reports':reports,'stages':ids};(work/'assembly.json').write_text(json.dumps(proof,indent=2)+'\n');print(json.dumps({'generations':[x['record']['records'] for x in reports],'candidateRetention':[len(x['pointer']['retained']) for x in ids if x['mode']=='candidate']}))
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('work',type=P);a.add_argument('producer',type=P);x=a.parse_args();assemble(x.work,x.producer)
