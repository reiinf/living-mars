"""Recompute cost/accuracy tradeoffs by prespecified bank strata and protected target."""
import json,math
from pathlib import Path
import numpy as np
import run as X
E=X.E;P=Path(__file__).resolve().parent
def main():
    report=json.load(open(P/'results.json'));bs=report['banks'];summary={}
    subsets={'all':bs,'strict':[r for r in bs if r['ranking']['eta']is not None],'growing':[r for r in bs if r['ranking']['eta']is None],
             'strictLowEta':[r for r in bs if r['ranking']['eta']is not None and r['ranking']['eta']<.005],
             'strictHeldout':[r for r in bs if r['ranking']['eta']is not None and (r['c'],r['l'])not in [(74,1),(240,0)]]}
    for key,rs in subsets.items():
        w=math.fsum(r['ranking']['initialMantleKg']for r in rs);base=sum(r['Q232phaseGroups']for r in rs);baseNfev=sum(r['Q232nfev']for r in rs);out={}
        for j,b in enumerate(X.BUDGETS):
            z=[r['budgetResults'][j]for r in rs];g=sum(x['groups']for x in z);nf=sum(x['cost']['nfev']for x in z)
            out[str(b)]=dict(groups=g,tags=sum(x['tags']for x in z),groupReductionVsQ232=1-g/base,nfev=nf,nfevReductionVsQ232=1-nf/baseNfev,candidateCPU=math.fsum(x['cost']['CPU']for x in z),weightedMantleL1RelativeInitial=math.fsum(x['mantleL1RelativeInitial']*r['ranking']['initialMantleKg']for x,r in zip(z,rs))/w,weightedSignedMantleRelativeInitial=math.fsum(x['signedMantleRelativeInitial']*r['ranking']['initialMantleKg']for x,r in zip(z,rs))/w,sourceReleaseL1AreaWeighted=math.fsum(x['sourceReleaseL1']*E.A[r['c']]for x,r in zip(z,rs)),maxMatchedRootErrorSec=max(x['maxMatchedRootErrorSec']for x in z))
        summary[key]=dict(banks=len(rs),raw=sum(r['raw']for r in rs),Q232phaseGroups=base,Q232nfev=baseNfev,Q232histories=sum(r['Q232historyRows']for r in rs),initialMantleKg=w,budgets=out)
    # Protected 895 actual raw input on cell74 upper. Use actual Q226 frozen W/H, no extrapolated carrier.
    source=json.load(open(E.Q/'results.json'));bk=np.load(E.Q/'stage4-bank.npz');x=E.A226.load(4);_,a=E.V.old(3);prior=E.V.prior(a)
    c,l=74,1;raw=E.PA.raw_inputs(c,l,x,prior);s=raw[:,0].astype(int);i,n=raw[:,3:5].T;env,diag=E.env(bk['q'][c,l],float(bk['p'][c,l]),i);status,lo,hi=E.classify(i/n,env)
    target=s==895;j=int(np.argmax(np.where(target,n,-1.)));a=np.load(P/'bank-74-1.npz')
    out=dict(paths=int(target.sum()),ambiguousPaths=int(np.sum(target&(status==-1))),dominantBranchPriorID=int(raw[j,1]),dominantInitialI=float(i[j]),dominantInitialN=float(n[j]),dominantLifetimeLower=float(lo[j]),dominantLifetimeUpper=float(hi[j]),dominantAmbiguous=bool(status[j]==-1))
    for k in ('oracle','candidate005','candidate01'):
        v=a[k];out[k]=dict(dominantFinalI=float(v[j,0]),dominantFinalN=float(v[j,1]),dominantRoot=float(v[j,2]),targetFinalI=float(math.fsum(v[target,0])),targetActive=float(math.fsum(v[target,1])),targetRelease=float(math.fsum(n[target]-v[target,1])))
    summary['target895_74upper']=out
    # Global outer count interval stays Q238 archived numerical envelope, not inferred from selected samples.
    q238=json.load(open(E.D/'Q-238/verification.json'));summary['globalReleaseIntervalQ238']=[q238['robustRawReleaseLower'],q238['robustRawReleaseUpper']];summary['targetReleaseIntervalQ238']=q238['targetRawReleaseInterval']
    (P/'tradeoff.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n');print(summary)
if __name__=='__main__':main()
