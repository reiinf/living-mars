"""Fresh actual full prior stage replay gives exact pre-phase finite bank, then matched implicit/event phase control."""
import provider as V
import phase_event as PE
import numpy as np,json,hashlib,time
P=V.P;K=V.K;m,z,*_=K.C.q101.inputs();r=json.load(open(P/'prior.json'));meta=r['steps'][0]['sample'];a=np.load(P/meta['file']);b=np.load(P/'event-first.npz');assert hashlib.sha256((P/meta['file']).read_bytes()).hexdigest()==meta['sha256']
t=time.monotonic();out,Q,T=V.run([a[k+'0']for k in V.KEYS],z,m,a['record'],r['steps'][0]['reverse'],'prior',V.Policy());led,fr=out[6:];x=dict(zip(V.KEYS,out[:6]));x.update(frozen=fr,**led)
for k,v in x.items():
 if k in a.files:assert np.asarray(v).tobytes()==np.asarray(a[k]).tobytes(),k
 else:assert hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest()==meta['omitted'][k]['sha256'],k
dat,info=V.compact_records(Q);qq=np.load(P/r['steps'][0]['query']['file']);assert all(np.asarray(dat[k]).tobytes()==np.asarray(qq[k]).tobytes()for k in dat)
print('prior raw full replay',len(x),len(dat),time.monotonic()-t,flush=True)
q=fr;I=led['preMicroI'];N=led['preMicroN'];U=led['preMicroU'];w,_=K.weights(.1,3)
# Source is exact actual phase handoff from raw replay, not reconstructed
# by subtraction or artificial local vapor.
assert np.array_equal(q,b['frozen'])
A=m.area.astype(np.longdouble);O0=A@(N.reshape(m.n,2,2,3).sum(axis=(1,3))+U.sum(axis=(1,3))).astype(np.longdouble)
def stats(mode,q,I,N,U,rel,dt,meta):
 assert np.array_equal(q[:,:,:6],fr[:,:,:6]);assert np.min(I)>=0 and np.min(N)>=0 and np.min(U)>=0;assert np.max(abs(q[:,:,5]-q[:,:,6]-I.sum(axis=2)))<1e-14
 O=A@(N.reshape(m.n,2,2,3).sum(axis=(1,3))+U.sum(axis=(1,3))).astype(np.longdouble);err=float(np.max(abs(O-O0)/np.maximum(1,abs(O0))));assert err<2e-12
 return dict(mode=mode,subdt=dt,airIce=float(A@I.sum(axis=(1,2)).astype(np.longdouble)),releasedN=float(A@rel.sum(axis=(1,2)).astype(np.longdouble)),releasedBins=int(np.count_nonzero(rel>0)),originResidual=err,phaseGrossSublim=float(A@meta['phaseSublimGross'].sum(axis=(1,2)).astype(np.longdouble)) if meta else None,phaseGrossGrowth=float(A@meta['phaseGrowGross'].sum(axis=(1,2)).astype(np.longdouble)) if meta else None)
data=dict(frozen=q,preI=I,preN=N,preU=U)
res=[stats('prior200',a['q'],a['I'],a['N'],a['U'],a['phaseRelease'],200,{})]
t=time.monotonic();c=PE.phase(q,I,N,U,z,200.,1.,w,r['steps'][0]['reverse'],subdt=50.,method='implicit');v=c[-1];c=c[:-1];res.append(stats('implicit50',*c[:4],c[5],50,v));print('implicit control',res[-1],time.monotonic()-t,flush=True)
for k,a0 in zip(('q','I','N','U','change','release','born'),c):data['implicit_'+k]=a0
data.update({'implicit_'+k:v0 for k,v0 in v.items()})
res.append(stats('event50',b['q'],b['I'],b['N'],b['U'],b['phaseRelease'],50,{k:b[k]for k in ('phaseSublimGross','phaseGrowGross')}))
np.savez_compressed(P/'phase-control.npz',**data);assert (P/'phase-control.npz').stat().st_size<=800000
(P/'phase-control.json').write_text(json.dumps(dict(priorFullReplayArrays=len(x),priorQueryArrays=len(dat),actualSourceSHA=meta['sha256'],archiveSHA=hashlib.sha256((P/'phase-control.npz').read_bytes()).hexdigest(),cases=res),indent=2,allow_nan=False)+'\n')
# Full phase-only replay from exact raw handoff, matching saved event
# output/metadata bitwise. No need to recompute identical prephase optics.
t=time.monotonic();c=PE.phase(q,I,N,U,z,200.,1.,w,r['steps'][0]['reverse'],subdt=50.,method='event');v=c[-1];c=c[:-1]
for k,a0 in zip(('q','I','N','U','phaseChange','phaseRelease','phaseBorn'),c):assert np.asarray(a0).tobytes()==np.asarray(b[k]).tobytes(),k
for k,a0 in v.items():assert np.asarray(a0).tobytes()==np.asarray(b[k]).tobytes(),k
(P/'phase-replay.json').write_text(json.dumps(dict(time=24400.,matchedPhaseArrays=len(c)+len(v),wall=time.monotonic()-t,actualExactPrephaseSHA=hashlib.sha256((P/'phase-control.npz').read_bytes()).hexdigest(),status='bitwise exact actual phase-only event replay plus full prior common-stage replay'),indent=2,allow_nan=False)+'\n');print('phase replay PASS',len(c)+len(v),time.monotonic()-t,flush=True)
