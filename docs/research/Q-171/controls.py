"""Exact cached versus unmodified Q159 parity, actual archive and negative controls."""
from pathlib import Path
import json,time,numpy as np
import sys
P=Path(__file__).parent.resolve();sys.path.insert(0,str(P.parent/'Q-165'))
import cached as c
P=Path(__file__).parent;q=c.q129
def eq(a,b):
 if isinstance(a,np.ndarray):assert np.array_equal(a,b);return
 if isinstance(a,dict):
  assert a.keys()==b.keys()
  for k in a:eq(a[k],b[k])
 elif isinstance(a,(list,tuple)):
  assert len(a)==len(b)
  for aa,bb in zip(a,b):eq(aa,bb)
 else:assert a==b,(a,b)
def check(A,U,M,h,solar):
 t=time.process_time();a=c.step(A,U,M,h,solar,cache=False);t1=time.process_time();b=c.step(A,U,M,h,solar,cache=True);t2=time.process_time();eq(a[:-1],b[:-1]);return dict(uncached=t1-t,cached=t2-t1,cache=b[-1])
def main():
 rows=[];pr=P.parent/'Q-165';d=json.loads((pr/'continue-index.json').read_text())
 for a in [d['chunks'][i-1]for i in [1,5,10,15,20,21]]:
  raw=np.load(pr/a['file']);prefix=a.get('entryPrefix','');f={k[len(prefix):]:raw[k].copy()for k in raw.files if k.startswith(prefix)};raw.close();idx=f['sampleIdx']
  for k in sorted(set([int(idx[0]),int(idx[-1])])):
   A,U,M=q.unpack(f['states'][k]);h=f['records'][k,1];ii=int(f['records'][k,2]);s=check(A,U,M,h,q.SOL[ii]);rows.append(dict(case='Q165',sol=a['sol'],step=k,**s))

 # Exact prior Q153 rejected inputs: both actual repaired branch and strict
 # finite/no-extension negative unaffected by cache.
 docs=json.loads((P.parent/'Q-153/blocker.json').read_text());ar=np.load(P.parent/'Q-153/blocker.npz')
 for a in docs:
  A,U,M=q.unpack(ar['origin']);h=a['h'];ii=a['forcingIndex'];rows.append(dict(case='Q153',step=h,**check(A,U,M,h,q.SOL[ii])));reasons=[]
  for enabled in [False,True]:
   try:c.step(A,U,M,h,q.SOL[ii],conditional=False,extend=False,cache=enabled);raise AssertionError('missing negative finite branch')
   except ValueError as ex:reasons.append(str(ex))
  assert reasons[0]==reasons[1]==a['reason']
 # Actual context initial checkpoint, chosen correct macro time remainder.
 a=d['chunks'][-1];A,U,M=q.unpack(np.load(pr/a['file'])['states'][-1]);rows.append(dict(case='source',step=d['steps'],**check(A,U,M,1200,q.SOL[a['calendarIndex']])))
 unc=sum(a['uncached']for a in rows);ca=sum(a['cached']for a in rows);result=dict(cases=len(rows),uncachedCPU=unc,cachedCPU=ca,speedup=unc/ca,strictFiniteNegative=5,rows=rows)
 (P/'controls.json').write_text(json.dumps(result,indent=2));print(result,flush=True)
if __name__=='__main__':main()
