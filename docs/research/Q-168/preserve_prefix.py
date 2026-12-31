"""Preserve direct actual accepted checkpoint without inventing missing TOA/step diagnostics."""
from pathlib import Path
import numpy as np,json,hashlib,sys
P=Path(__file__).resolve().parent;D=P.parent;sys.path.insert(0,str(D/'Q-114'));from experiment import write_npz,sha
name=sys.argv[1] if len(sys.argv)>1 else 'broad';src=D/'Q-162/cohortfastresume-summary.npz';orig=np.load(src);cp=P/(name+'-checkpoint.npz');f=np.load(cp);first=P/(name+'-first.npz');a=np.load(first);stats=f['stats'];assert len(stats)>=6
keys=('q','s','I','N','U','Ng')
def digest(x):return hashlib.sha256(b''.join(np.asarray(x[k],dtype='<f8').tobytes()for k in keys)).hexdigest()
summary={k+'0':orig[k]for k in keys};summary.update({k:f[k]for k in keys});summary.update(NgBase=orig['NgBase'],stats=stats)
meta=write_npz(P/(name+'-summary.npz'),summary);mfirst=write_npz(first,{k:a[k]for k in a.files});out=dict(name=name,case='heldfast',var=.1,bins=3,alpha=1.,dt=200.,broadband=name=='broad',prefix=True,offset=18,source=str(src.relative_to(D)),sourceSHA=sha(src),start=14400.,requested=18000. if name=='broad' else 25200.,accepted=float(stats[-1,0]),steps=len(stats),failure=None,computationalPrefix=True,reason='wall-clock bounded accepted checkpoint; no physical guard' if name=='broad' else 'full last raw sample exceeded archive size cap after integration; resume remaining actual 600s from accepted checkpoint with compact lossless archive',archives=[meta,mfirst],nextStageIndex=18+len(stats),final=stats[-1].tolist(),digests=[digest(a)],endpointDigest=digest(f),checkpointSHA=sha(cp),toa=None,terrain=None,ledgerScope='Only exact first full sampled stage and cumulative internal residuals/checkpoint state. No fabricated TOA, terrain integral, per-stage digest or last full ledger for this stopped prefix.')
(P/(name+'.json')).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');cp.unlink()
