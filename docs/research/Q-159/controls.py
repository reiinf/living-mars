"""Actual Q153 rejected stages + previous Q153 conditional parity."""
from pathlib import Path
import json,numpy as np
import extend as e
P=Path(__file__).parent;y=e.y;r=e.r;q=e.q;q129=e.q129
def main():
 b=json.loads((P.parent/'Q-153/blocker.json').read_text());archive=np.load(P.parent/'Q-153/blocker.npz',allow_pickle=False);origin=archive['origin'];out={};rows=[]
 for i,a in enumerate(b):
  A,U,M=q129.unpack(origin)
  try:e.step(A,U,M,a['h'],q129.SOL[a['forcingIndex']],conditional=True,extend=False);raise AssertionError('missing Q153 exact rejection')
  except ValueError as ex:assert str(ex)==a['reason']
  try:e.step(A,U,M,a['h'],q129.SOL[a['forcingIndex']],conditional=False,extend=False);raise AssertionError('missing strict finite rejection')
  except ValueError as ex:assert str(ex)==a['reason']
  status='pass';reason=None;records=[]
  try:
   AA,UU,MM,st,stage,events,calls,fixes,phase,extra=e.step(A,U,M,a['h'],q129.SOL[a['forcingIndex']],strict=True,conditional=True,extend=True);assert extra
   out['full'+str(i)]=q129.pack(AA,UU,MM);out['stage'+str(i)]=stage
   triples=[]
   for aa,ee,bb,u,v,m,c,info in extra:triples.append(np.stack((np.r_[aa.ravel(),u,m,c],np.r_[ee.ravel(),u,m,c],np.r_[bb.ravel(),v,m,c])));records.append(info)
   out['extra'+str(i)]=np.array(triples)
  except ValueError as ex:status='fail closed';reason=str(ex)
  rows.append(dict(id=i,h=a['h'],oldReason=a['reason'],status=status,reason=reason,events=records));print(a['h'],status,reason,[(a['stage'],a['band'],a['layer'],a['convertedKg'])for a in records],flush=True)
 prior=P.parent/'Q-153';v=json.loads((prior/'continue-index.json').read_text());checks=0
 for c in v['chunks']:
  ar=np.load(prior/c['file']);idx=ar['sampleIdx']
  for k in sorted(set([int(idx[0]),int(idx[-1])])):
   A,U,M=q129.unpack(ar['states'][k]);h=ar['records'][k,1];ii=int(ar['records'][k,2]);B,V,Z,s,stage,keys,calls,fixes,phase,extra=e.step(A,U,M,h,q129.SOL[ii],strict=True,conditional=True,extend=True);assert np.array_equal(q129.pack(B,V,Z),ar['states'][k+1]);assert np.array_equal(stage,ar['stage_'+str(k)]);assert not extra;checks+=1
 # Q153 actual five prior rejected controls fixed by prior sensible branch:
 # extension does not alter their exact stage/endpoint, and no new events.
 a153=json.loads((prior/'controls.json').read_text());ar153=np.load(prior/'controls.npz');old147=np.load(P.parent/'Q-147/blocker.npz');oldrows=json.loads((P.parent/'Q-147/blocker.json').read_text());controls=0
 for i,a in enumerate(oldrows):
  B,V,Z,s,stage,keys,calls,fixes,phase,extra=e.step(*q129.unpack(old147['origin']),a['h'],q129.SOL[a['forcingIndex']],strict=True,conditional=True,extend=True);assert np.array_equal(q129.pack(B,V,Z),ar153['full'+str(i)]);assert np.array_equal(stage,ar153['stage'+str(i)]);assert phase and not extra;controls+=1
 # strict finite mode from Q147 checkpoint still rejected, independent
 # conditional extension disabled and no successful full finite completion.
 for a in oldrows:
  try:e.step(*q129.unpack(old147['origin']),a['h'],q129.SOL[a['forcingIndex']],conditional=False,extend=False);raise AssertionError('missing finite rejection')
  except ValueError as ex:assert str(ex)==a['reason']
 # Upper nontrace positive donor and saturated endpoint counter-control.
 raw=archive['contact0'];A=raw[:8].reshape(2,4).copy();U,M=raw[8:];C=q129.C[12];A[1,2]=.001;A[1,3]=q.H(199.9976,A[1,:2].sum(),A[1,2]);E,s=e.phase_fixed(A,U,M,C,1);out['nontrace']=np.stack((np.r_[A.ravel(),U,M,C],np.r_[E.ravel(),U,M,C]));negative=[]
 for f in [20.,1000.]:
  a=A.copy();a[1,2]=f;a[1,3]=q.H(199.9976,a[1,:2].sum(),f)
  try:e.phase_fixed(a,U,M,C,1);raise AssertionError('missing negative branch')
  except ValueError as ex:negative.append(dict(f=f,reason=str(ex)))
 np.savez_compressed(P/'controls.npz',**out);(P/'controls.json').write_text(json.dumps(dict(trials=rows,priorTrajectoryParity=checks,priorSensibleParity=controls,strictFiniteRejected=10,strictFiniteRejectedCurrent=5,nontrace=s,negative=negative),indent=2,allow_nan=False));print('prior',checks,controls,'nontrace',s,'negative',negative,flush=True)
if __name__=='__main__':main()
