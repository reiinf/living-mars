"""Offline empirical timestep gate on real Q193/Q201/Q207 archives, no solver imports.
Observed paired differences are not guaranteed error bounds. No physical state modified.
"""
from pathlib import Path
import hashlib, json, math
import numpy as np
P=Path(__file__).resolve().parent; D=P.parent
FIELDS=('arrival','upper','evaporated','deposited','settledN','released','activated')
PHYSICAL=('q','C','s','N','Ng','V','vl','I','Sl')
sha=lambda p: hashlib.sha256(p.read_bytes()).hexdigest()

def load_case(root,c):
    mats=[]; totals=[]; initial=None
    assert len(c['steps'])==2
    for n,st in enumerate(c['steps'],1):
        fn=root/f"{c['name']}-step{n}.npz"; meta=next(f for f in c['files'] if f['name']==fn.name)
        assert sha(fn)==meta['sha256'] and fn.stat().st_size==meta['bytes']
        with np.load(fn) as x:
            digest=hashlib.sha256(b''.join(np.asarray(x[k],dtype='<f8').tobytes() for k in PHYSICAL)).hexdigest(); assert digest==st['digest']
            W=x['area'].astype(np.longdouble)
            if initial is None:initial=W
            else:assert np.array_equal(W,initial)
            m={k:x[k].astype(np.longdouble) for k in FIELDS}
            assert all(np.isfinite(v).all() and (v>=0).all() for v in m.values())
            for k,v in m.items():assert v.shape[0]==320
            for k,metric in [('arrival','settleKg'),('upper','fallKg'),('evaporated','evaporatedKg'),('deposited','depositedKg'),('settledN','settledN'),('released','released'),('activated','activated')]:
                v=m[k]; s=float(np.sum(W.reshape((-1,)+(1,)*(v.ndim-1))*v,dtype=np.longdouble)); assert math.isclose(s,st[metric],rel_tol=1e-14,abs_tol=1e-12)
            mats.append(m)
    arr={k:sum(m[k] for m in mats) for k in FIELDS}
    return dict(case=c,h=c['inner'],W=initial,fields=arr,stages=mats,numInner=int(200/c['inner']))

def norms(a,b,W):
    w=W.reshape((-1,)+(1,)*(a.ndim-1)); m=np.sum(w*b,dtype=np.longdouble); d=np.sum(w*(a-b),dtype=np.longdouble); l=np.sum(w*abs(a-b),dtype=np.longdouble)
    if m==0:
        return {'reference':float(m),'signedDelta':float(d),'absoluteL1':float(l),'relativeSigned':0. if l==0 else None,'relativeL1':0. if l==0 else None}
    return dict(reference=float(m),signedDelta=float(d),absoluteL1=float(l),relativeSigned=float(d/m),relativeL1=float(l/m))

def compare(coarse,fine):
    W=fine['W'];assert np.array_equal(coarse['W'],W)
    fields={k:norms(coarse['fields'][k],fine['fields'][k],W) for k in FIELDS}
    stages=[{k:norms(a[k],b[k],W) for k in FIELDS} for a,b in zip(coarse['stages'],fine['stages'])]
    # High-mass cells covering 99% of reference arrival; report local relative differences independently.
    ref=fine['fields']['arrival']; co=coarse['fields']['arrival']; mass=ref*W; order=np.argsort(-mass); coverage=np.cumsum(mass[order])/sum(mass); ids=order[:int(np.searchsorted(coverage,.99))+1]
    relerr=abs(co[ids]-ref[ids])/ref[ids]
    return dict(coarseH=coarse['h'],fineH=fine['h'],fields=fields,stages=stages,arrivalMap=dict(positiveFine=int(np.sum(ref>0)),positiveCoarse=int(np.sum(co>0)),newPositive=int(np.sum((ref>0)&(co==0))),lostPositive=int(np.sum((ref==0)&(co>0))),dominantCell=int(order[0]),dominantFraction=float(mass[order[0]]/sum(mass)),cells99=int(len(ids)),maxRel99=float(relerr.max()),topCells=[dict(cell=int(i),fineKg=float(mass[i]),coarseKg=float(co[i]*W[i]),relativeDifference=float(abs(co[i]-ref[i])/ref[i])) for i in ids[:10]]))

# Proposed *numerical* tolerances, not observations or model calibration. Require aggregate/map convergence,
# bound largest local deviation in principal arrival cells, plus separate nucleus release diagnostic.
LIMITS={'arrival':.01,'upper':.001,'evaporated':.001,'settledN':.01,'released':.01}
LOCAL99=.02

def evaluate(pair,require_release=True):
    errors={k:v['relativeL1'] for k,v in pair['fields'].items() if k in LIMITS and (k!='released' or require_release)}
    bad=[k for k,error in errors.items() if error is None or error>LIMITS[k]]
    if pair['arrivalMap']['maxRel99']>LOCAL99:bad.append('arrival_top99_local')
    if pair['arrivalMap']['newPositive'] or pair['arrivalMap']['lostPositive']:bad.append('arrival_support')
    # No averaging over time hides a stage-specific miss.
    for i,stage in enumerate(pair['stages'],1):
        for k in errors:
            e=stage[k]['relativeL1']
            if e is None or e>LIMITS[k]:bad.append(f'{k}_macro{i}')
    return dict(accept=not bad,rejectReasons=bad,fineH=pair['fineH'])

def main():
    R=json.loads((D/'Q-201/results.json').read_text()); new=json.loads((P/'cloud100h1p5625.json').read_text())
    cases=[load_case(D/'Q-201',c) for c in R['cases']]+[load_case(P,new)]
    assert len(cases)==5 and [c['h'] for c in cases]==[25.,12.5,6.25,3.125,1.5625]
    for c in cases:assert c['case']['openingDigest']==new['openingDigest'] and c['case']['sourceSHA']==new['sourceSHA'] and c['case']['macro']==100
    pairs=[compare(a,b) for a,b in zip(cases,cases[1:])];reference=[compare(a,cases[-1]) for a in cases[:-1]]
    decisions=[dict(**evaluate(p),waterTransportOnly=evaluate(p,False)) for p in pairs]
    # A priori empirical tail prediction from Q201 alone. Held-out next difference is never tuned to this fit.
    ds=np.array([p['fields']['arrival']['absoluteL1'] for p in pairs]); priorRatios=(ds[1:3]/ds[:2]); rho=float(max(priorRatios)); predicted=float(ds[2]*rho); actual=float(ds[3]); ratio=float(ds[3]/ds[2]);
    heuristic=dict(priorObservedDifferenceRatios=priorRatios.tolist(),nextPredictedMaxL1Kg=predicted,heldOutActualL1Kg=actual,priorEnvelopeHeld=bool(actual<=predicted),actualNextRatio=ratio,scope='one held-out test; if future ratios <= rho the geometric tail can be estimated, no rigorous or general guarantee')
    x=np.array([c['numInner'] for c in cases],float);y=np.array([c['case']['cpu'] for c in cases]);fit=np.linalg.lstsq(np.c_[np.ones(4),x[:4]],y[:4],rcond=None)[0]; cpu=dict(model='CPU seconds incl independent audit, fit only prior Q201 (shared research host)',intercept=float(fit[0]),perInner=float(fit[1]),heldOutPredicted=float(fit@[1,x[-1]]),heldOutActual=float(y[-1]),heldOutRelativeDifference=float((fit@[1,x[-1]]-y[-1])/y[-1]),nextH078125Estimate=float(fit@[1,x[-1]*2]),cases=[dict(h=c['h'],numInner=c['numInner'],cpu=float(t),calcCpu=sum(j['calcCPU'] for j in c['case']['steps'])) for c,t in zip(cases,y)])
    out=dict(scope='Offline timestep selection on matched same 200s actual trajectory; no proof that output approximates nature or all future steps',limits=LIMITS,top99Local=LOCAL99,pairs=pairs,heldOutReferenceComparisons=reference,decisions=decisions,arrivalHeuristic=heuristic,cpu=cpu,acceptedTransportOnly=next((d['fineH'] for d in decisions if d['waterTransportOnly']['accept']),None),acceptedAll=next((d['fineH'] for d in decisions if d['accept']),None),runtimeRule='Start with h=6.25 for this bank class; pair from identical macro beginning; refine dyadically until criteria meet or stop unresolved at resource cap. Commit only fine result. Numerical defect is not a guaranteed bound. Independent phase/provenance validation is required.')
    (P/'selection.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps({k:out[k] for k in ('decisions','arrivalHeuristic','cpu','acceptedTransportOnly','acceptedAll')},indent=2))
if __name__=='__main__':main()
