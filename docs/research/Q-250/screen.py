"""Early fail-closed eligibility screen: no costly source-tag planning for
already rejected high-eta, growing or ambiguous banks. Compare exact decisions.
"""
import json,time,math,collections
import numpy as np
from pathlib import Path
import run as X
E=X.E;P=X.P
def main():
    report=json.load(open(E.Q/'results.json'));bk=np.load(E.Q/'stage4-bank.npz');x=E.A226.load(4);_,a=E.V.old(3);prior=E.V.prior(a)
    archived={(r['c'],r['l']):r for r in map(json.loads,(P/'eligibility.jsonl').read_text().splitlines())}
    counts=collections.Counter();elapsed=collections.defaultdict(float);plans=0;raws=0;groups=0;tags=0;saved=0;t=time.monotonic();cpu=time.process_time()
    for (c,l),ids,v in E.R.rows(report):
        old=archived[c,l];a0=time.process_time();raw=E.PA.raw_inputs(c,l,x,prior);elapsed['rawRemapCPU']+=time.process_time()-a0
        q=bk['q'][c,l];p=float(bk['p'][c,l]);i,n=raw[:,3:5].T;raws+=len(raw);a0=time.process_time()
        env,diag=E.env(q,p,i);eta=diag[-1]
        if eta is None:decision='growing_or_nonmonotone'
        elif eta>X.ETA_LIMIT:decision='high_eta'
        else:
            state,lo,hi=E.classify(i/n,env)
            if np.any(state==-1):decision='ambiguous'
            else:decision=None
        elapsed['screenCPU']+=time.process_time()-a0
        if decision is None:
            a0=time.process_time();g,I,N,st,row=X.plan(raw,q,p);elapsed['remainingPlanCPU']+=time.process_time()-a0;plans+=1
            decision=X.gate(row,old['Q232groups']);assert row['planSHA']==old['planSHA'] and row['groups']==old['groups']
            if decision=='eligible':groups+=row['groups'];tags+=row['tagRecords'];saved+=old['Q232groups']-row['groups']
        assert decision==old['reason'];counts[decision]+=1
    r=json.load(open(P/'results.json'));assert dict(counts)==r['reasonCounts'] and raws==760436
    assert r['allBanksBaselineGroups']-saved==r['allBanksPlannedAdaptiveGroups']
    assert tags==r['eligibleSourceTags']
    out=dict(status='PASS exact all-bank decisions',banks=len(archived),rawPaths=raws,reasonCounts=dict(counts),plannedBanks=plans,skippedFullPlans=len(archived)-plans,eligiblePhaseGroups=groups,eligibleSourceTags=tags,savedGroups=saved,allBanksAdaptiveGroups=r['allBanksBaselineGroups']-saved,earlyScreenCPU=time.process_time()-cpu,earlyScreenWall=time.monotonic()-t,oldFullPlanRankingCPU=r['rankCost']['CPU'],breakdown=dict(elapsed))
    (P/'screen.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(out)
if __name__=='__main__':main()
