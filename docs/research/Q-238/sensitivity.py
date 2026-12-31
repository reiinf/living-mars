"""Plan-only tighter error budgets at same genuine fourth raw remap."""
import math,json,time,collections
import numpy as np
from pathlib import Path
import experiment as E
P=Path(__file__).resolve().parent
def main():
    report=json.load(open(E.Q/'results.json'));bk=np.load(E.Q/'stage4-bank.npz');x=E.A226.load(4);_,a3=E.V.old(3);prior=E.V.prior(a3)
    budgets=(.002,.005,.01,.02,.05);acc={e:collections.Counter()for e in budgets};t=time.monotonic()
    for (c,l),ids,v in E.R.rows(report):
        raw=E.PA.raw_inputs(c,l,x,prior);s=raw[:,0].astype(int);b=raw[:,2].astype(int);i,n=raw[:,3:5].T;spec=i/n
        env,diag=E.env(bk['q'][c,l],float(bk['p'][c,l]),i);status,lo,hi=E.classify(spec,env);eta=diag[-1]
        tables={(k,st):np.flatnonzero((b==k)&(s!=895)&(status==st)) for k in range(6)for st in (0,1)}
        tables={key:js[np.argsort(spec[js],kind='stable')]for key,js in tables.items()}
        singles=int(np.count_nonzero((status==-1)|(s==895)))
        for budget,u in acc.items():
            ngrp=singles;tag=singles;bound=0.;merges=0
            for (k,st),js in tables.items():
                if st==1 and (eta is None or eta>budget):
                    ngrp+=len(js);tag+=len(js);continue
                tol=budget if st==0 else max(0.,min(budget,(budget-eta)/(1+eta)))
                j=0
                while j<len(js):
                    jj=int(np.searchsorted(spec[js],spec[js[j]]*(1+tol),side='right'));g=js[j:jj];j=jj
                    ngrp+=1;tag+=len(set(s[g]));merges+=len(g)-1
                    if st==1 and len(g)>1:
                        mn=min(spec[g]);mx=max(spec[g]);eb=mx-mn+eta*mx;assert eb/mn<=budget+1e-11
                        bound+=math.fsum(n[g])*eb*E.A[c]
            assert ngrp+merges==len(raw)
            u.update(groups=ngrp,tags=tag,merged=merges,weightedMergedSurvivorUncertaintyKg=bound,initialMantleKg=float(math.fsum(i)*E.A[c]),capBanks=int(ngrp>E.R.B.MAX_GROUPS))
            u['maxBankGroups']=max(u['maxBankGroups'],ngrp)
    d={str(k):dict(v)for k,v in acc.items()};r=json.load(open(P/'results.json'));assert d['0.05']['groups']==r['groups'] and d['0.05']['tags']==r['tags']
    for z in d.values():z['reductionVsQ226PhaseVars']=1-z['groups']/r['Q226phaseGroups'];z['mergedUncertaintyRelativeAllInitialMantle']=z['weightedMergedSurvivorUncertaintyKg']/z['initialMantleKg']
    (P/'sensitivity.json').write_text(json.dumps(dict(status='planning only; selected actual oracle only at 5%',wall=time.monotonic()-t,budgets=d),indent=2,allow_nan=False)+'\n');print(d)
if __name__=='__main__':main()
