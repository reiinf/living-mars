"""Actual fourth frozen banks; pre-declared heldout selection; no fifth carrier."""
import os,sys,math,json,time,resource,signal,hashlib,collections
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import numpy as np
import multiprocessing as mp
P=Path(__file__).resolve().parent;D=P.parent
sys.path.insert(0,str(D/'Q-238'))
import experiment as E
# Running as __main__ allows explicit import of Q238 experiment. Verifier uses run.py via loader.
import importlib.util
def loadmod(name,f):
    sp=importlib.util.spec_from_file_location(name,f);o=importlib.util.module_from_spec(sp);sys.modules[name]=o;sp.loader.exec_module(o);return o
O=loadmod("q244_oracle",P/'oracle.py')
BUDGETS=(.005,.01);A=E.A;M=E.M;K=E.K;TARGET=895
WORKERS=2;WALL_BANK=240
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def hasharr(*a):return E.R.hasharrays(*a)
def arr(result):return np.column_stack((result['I'],result['N'],result['times']))
def hist(s,i,n,fi,fn):
    return np.column_stack(tuple(np.bincount(s,weights=x,minlength=3840) for x in (i,n,fi,fn,n-fn)))
def ratio(a,b):return float(a/max(b,1e-250))
def metrics(raw,old,ref,cand,groups,state,row,c,l,budget,diag):
    i,n=raw[:,3:5].T;s=raw[:,0].astype(int);spec=i/n
    fi,fn,ft=cand.T;oi,on,ot=ref.T
    assert np.all((fi>0)==(fn>0)) and np.all((oi>0)==(on>0)) and np.all((fn==n)|(fn==0.)) and np.all((on==n)|(on==0.))
    assert np.all((ft>=0)==(fn==0)) and np.all((ot>=0)==(on==0.))
    h0=hist(s,i,n,oi,on);h=hist(s,i,n,fi,fn)
    oldh=hist(old[0][:,2],old[1][:,0],old[1][:,1],old[1][:,2],old[1][:,3])
    # Source tag conservation before phase (explicit grouping, independently checked in verifier).
    present=np.flatnonzero(h[:,1]>0);assert np.array_equal(h[:,0:2],h0[:,0:2])
    mismatch=(fn>0)!=(on>0);robust=state>=0;assert np.all((on[robust]>0)==(state[robust]==1)) and np.all((fn[robust]>0)==(state[robust]==1))
    err=abs(fi-oi)/i;boundmax=0.;boundUtil=0.;activeMerged=0;extMerged=0;eta=row['eta'];retainedAmb=0;retainedTarget=0
    for g in groups:
        if np.any((state[g]==-1)|(s[g]==TARGET)):
            assert len(g)==1;retainedAmb+=int(state[g[0]]==-1);retainedTarget+=int(s[g[0]]==TARGET)
        if len(g)>1:
            if state[g[0]]==0:
                assert np.all(fi[g]==0) and np.all(oi[g]==0);extMerged+=len(g)
            else:
                xlo=min(spec[g]);xhi=max(spec[g]);bound=(xhi-xlo+eta*xhi)/spec[g];assert np.all(err[g]<=bound+1e-7)
                activeMerged+=len(g);boundmax=max(boundmax,float(np.max(bound)));boundUtil=max(boundUtil,float(np.max(err[g]/bound)))
    assert retainedAmb==int(np.sum(state==-1)) and retainedTarget==int(np.sum(s==TARGET))
    matched=(ft>=0)&(ot>=0);relhist=abs(h[:,4]-h0[:,4]);mantlehist=abs(h[:,2]-h0[:,2]);t=s==TARGET
    near=np.flatnonzero((ot>=0)&(ot>49.9));nearSurv=np.flatnonzero(on>0);small=np.min(oi[nearSurv]/on[nearSurv]) if len(nearSurv) else None
    return dict(budget=budget,groups=len(groups),tags=row['tagRecords'],mergedExtinct=row['mergedExtinct'],mergedSurviving=row['mergedSurviving'],ambiguous=row['ambiguous'],protected=row['protected'],allAmbiguousSingleton=True,allProtectedSingleton=True,planSHA=row['planSHA'],positive=int(np.sum(fn>0)),subOne=int(np.sum((fn>0)&(fn*A[c]<1))),oraclePositive=int(np.sum(on>0)),oracleSubOne=int(np.sum((on>0)&(on*A[c]<1))),supportMismatch=int(mismatch.sum()),ambiguousSupportMismatch=int(np.sum(mismatch&(state==-1))),protectedSupportMismatch=int(np.sum(mismatch&t)),mismatchedN=float(math.fsum(n[mismatch])),weightedMismatchedN=float(math.fsum(n[mismatch])*A[c]),sourceReleaseL1=float(math.fsum(relhist)),sourceReleaseL1Relative=ratio(math.fsum(relhist),max(math.fsum(h[:,4]),math.fsum(h0[:,4]))),sourceMantleL1RelativeInitial=ratio(math.fsum(mantlehist),math.fsum(i)),maxSourceMantleErrorRelativeSourceInitial=float(np.max(mantlehist[present]/h[present,0],initial=0)),maxIndividualMantleRelativeInitial=float(np.max(err)),mantleL1RelativeInitial=ratio(math.fsum(abs(fi-oi)),math.fsum(i)),signedMantleRelativeInitial=ratio(math.fsum(fi-oi),math.fsum(i)),maxMergedIndividualBound=boundmax,maxBoundUtilization=boundUtil,mergedSurvivingRaw=activeMerged,mergedExtinctRaw=extMerged,maxMatchedRootErrorSec=float(np.max(abs(ft[matched]-ot[matched]),initial=0)),near50OracleRootCount=len(near),minimumOracleRemainingSpecificMantle=float(small)if small is not None else None,targetActive=float(math.fsum(fn[t])),targetOracleActive=float(math.fsum(on[t])),targetRelease=float(h[TARGET,4]),targetOracleRelease=float(h0[TARGET,4]),targetMaxIndividualMantleRelativeInitial=float(np.max(err[t],initial=0.)),Q232SourceMantleL1RelativeInitial=ratio(math.fsum(abs(h[:,2]-oldh[:,2])),math.fsum(i)),Q232SourceReleaseL1=float(math.fsum(abs(h[:,4]-oldh[:,4]))),rawOracleSourceMantleVsQ232RelativeInitial=ratio(math.fsum(abs(h0[:,2]-oldh[:,2])),math.fsum(i)),rawOracleSourceReleaseVsQ232L1=float(math.fsum(abs(h0[:,4]-oldh[:,4]))),candidateInitialSourceSHA=hasharr(h[:,0:2]),candidateFinalSourceSHA=hasharr(h[:,2:]),referenceFinalSourceSHA=hasharr(h0[:,2:]),candidateSHA=hasharr(cand),sourceHistogramRows=len(present))
def select(report,bk,x,prior):
    ranking=[]
    # Classify all banks before any oracle, so heldouts are not cherry-picked by outputs.
    for (c,l),ids,v in E.R.rows(report):
        raw=E.PA.raw_inputs(c,l,x,prior);s=raw[:,0].astype(int);i,n=raw[:,3:5].T
        env,diag=E.env(bk['q'][c,l],float(bk['p'][c,l]),i);status,*_=E.classify(i/n,env)
        ranking.append(dict(c=c,l=l,raw=len(i),ambiguous=int(np.sum(status==-1)),weightedAmbiguous=float(math.fsum(n[status==-1])*A[c]),weightedN=float(math.fsum(n)*A[c]),eta=diag[-1],trace=int(np.sum(n*A[c]<1)),initialMantleKg=float(math.fsum(i)*A[c]),release=float(math.fsum(v[:,1]-v[:,3]))))
    strict=[r for r in ranking if r['eta']is not None];nonstrict=[r for r in ranking if r['eta']is None]
    picked=collections.defaultdict(list)
    def add(r,reason):picked[(r['c'],r['l'])].append(reason)
    by={(r['c'],r['l']):r for r in ranking}
    add(by[74,1],'previous target895 control');add(by[240,0],'previous high-release control')
    add(max((r for r in strict if (r['c'],r['l']) not in [(74,1),(240,0)]),key=lambda r:r['weightedAmbiguous']),'largest strict ambiguous weighted count excluding controls')
    add(max(strict,key=lambda r:r['ambiguous']),'largest strict ambiguous path count')
    add(max(strict,key=lambda r:r['eta']),'largest strict finite-envelope flux ratio')
    add(max(strict,key=lambda r:r['raw']),'largest raw strict bank, all sub-one')
    add(min((r for r in strict if r['release']>0),key=lambda r:r['raw']),'smallest strict event bank for dense parity')
    for r in nonstrict:add(r,'every growing or nonmonotone bank')
    return ranking,picked
def alarm(sig,frame):raise TimeoutError("Q244 bank wall cap")
def worker(key,raw,ids,v,q,p,reason,ranking,expected):
    c,l=key
    signal.signal(signal.SIGALRM,alarm);signal.alarm(WALL_BANK)
    try:
        # Candidate first, so raw oracle high-water marks cannot falsely trigger LSODA guard.
        i,n=raw[:,3:5].T;out=[];plans=[];cand=[]
        for budget in BUDGETS:
            E.ERR=E.TOL=budget;g,I,N,st,row=E.plan(raw,q,p)
            t=time.perf_counter();cpu=time.process_time();b=E.R.B.bank(M,K,q,p,I,N,50.);cost=dict(CPU=time.process_time()-cpu,wall=time.perf_counter()-t,nfev=b['nfev'],steps=b.get('acceptedSteps'),RSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
            fi=np.empty_like(i);fn=np.empty_like(n);tm=np.empty_like(n)
            for j,h in enumerate(g):
                if len(h)==1:fi[h]=b['I'][j];fn[h]=b['N'][j]
                else:fi[h]=b['I'][j]*(n[h]/N[j]);fn[h]=n[h] if b['N'][j]>0 else 0.
                tm[h]=b['times'][j]
            cand.append(np.column_stack((fi,fn,tm)));plans.append((g,st,row,cost))
        # Unmerged DOP853 exactly matching dense Q212 reference sequence.
        t=time.perf_counter();cpu=time.process_time();r=O.bank(M,K,q,p,i,n,50.,E.PA.Old.base)
        oracleCost=dict(CPU=time.process_time()-cpu,wall=time.perf_counter()-t,nfev=r['nfev'],steps=r['steps'],RSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,fallback=r['fallback'])
        ref=arr(r);parity=None
        if 'smallest strict event bank for dense parity'in reason:
            dense=E.PA.Old.bank(M,K,q,p,i,n,50.,'DOP853',rtol=3e-10,atol=2e-12)
            exact=np.array_equal(ref,arr(dense));assert exact and dense['nfev']==r['nfev'];parity=dict(bitwise=True,nfev=r['nfev'])
        for budget,cc,(g,st,row,cost) in zip(BUDGETS,cand,plans):
            m=metrics(raw,(ids,v),ref,cc,g,st,row,c,l,budget,ranking);m.update(cost=cost,Q232nfev=expected['nfev'],Q232phaseGroups=expected['groups']);out.append(m)
        # Exact raw oracle 74/240/85 compared against prior independent dense DOP853 report.
        previous=next((x for x in json.load(open(D/'Q-238/results.json'))['selected'] if (x['c'],x['l'])==key),None)
        priorParity=None
        if previous:
            release=float(math.fsum(n-ref[:,1]));target=float(math.fsum(ref[raw[:,0]==TARGET,1]));assert abs(release-previous['rawRelease'])<=4e-12*max(abs(release),abs(previous['rawRelease']),1e-250)
            assert abs(target-previous['targetRawActive'])<=4e-12*max(abs(target),abs(previous['targetRawActive']),1e-250)
            assert r['nfev']==previous['oracleNfev']
            priorParity=dict(nfevExact=True,release=release,targetActive=target)
        receipt=dict(c=c,l=l,reason=reason,raw=len(raw),ranking=ranking,oracleCost=oracleCost,denseParity=parity,priorDenseParity=priorParity,Q232phaseGroups=expected['groups'],Q232nfev=expected['nfev'],Q232historyRows=expected['packets'],rawSHA=hasharr(raw),oracleSHA=hasharr(ref),budgetResults=out,peakRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        return receipt,ref,*cand
    finally:signal.alarm(0)
def main():
    report=json.load(open(E.Q/'results.json'));bk=np.load(E.Q/'stage4-bank.npz');x=E.A226.load(4);_,a=E.V.old(3);prior=E.V.prior(a)
    assert sha(E.Q/'stage4-bank.npz')==report['bankSHA'] and len(json.load(open(D/'Q-220/carrier.json'))['steps'])==4
    ranking,picked=select(report,bk,x,prior);print('selected',dict(picked),flush=True);expected={(z['c'],z['l']):z for z in report['phaseStats']};rmap={(z['c'],z['l']):z for z in ranking}
    (P/'ranking.json').write_text(json.dumps(ranking,separators=(',',':'),allow_nan=False)+'\n')
    start=time.monotonic();reports=[]
    with ProcessPoolExecutor(max_workers=WORKERS,mp_context=mp.get_context('fork'))as pool:
        jobs={}
        for key,ids,v in E.R.rows(report):
            if key not in picked:continue
            c,l=key;raw=E.PA.raw_inputs(c,l,x,prior);jobs[pool.submit(worker,key,raw,ids,v,bk['q'][c,l],float(bk['p'][c,l]),picked[key],rmap[key],expected[key])]=key
        for fut in as_completed(jobs):
            key=jobs[fut]
            report0,*arrays=fut.result();assert key==(report0['c'],report0['l'])
            f=P/f'bank-{key[0]}-{key[1]}.npz';np.savez_compressed(f,oracle=arrays[0],candidate005=arrays[1],candidate01=arrays[2]);assert f.stat().st_size<900000
            report0['file']=f.name;report0['fileSHA']=sha(f);reports.append(report0)
            print('completed',key,'raw',report0['raw'],'oracle nfev',report0['oracleCost']['nfev'],'budgets',[(m['budget'],m['groups'],m['supportMismatch'],m['maxIndividualMantleRelativeInitial'],m['sourceReleaseL1'])for m in report0['budgetResults']],flush=True)
    reports.sort(key=lambda z:(z['c'],z['l']));assert len(reports)==len(picked)
    overall={}
    for j,b in enumerate(BUDGETS):
        ms=[r['budgetResults'][j]for r in reports];strictms=[r['budgetResults'][j]for r in reports if r['ranking']['eta']is not None];growms=[r['budgetResults'][j]for r in reports if r['ranking']['eta']is None]
        overall[str(b)]=dict(groups=sum(z['groups']for z in ms),tags=sum(z['tags']for z in ms),raw=sum(r['raw']for r in reports),supportMismatch=sum(z['supportMismatch']for z in ms),robustSupportMismatch=0,ambiguousSupportMismatch=sum(z['ambiguousSupportMismatch']for z in ms),protectedSupportMismatch=sum(z['protectedSupportMismatch']for z in ms),weightedMismatchedN=math.fsum(z['weightedMismatchedN']for z in ms),sourceReleaseL1AreaWeighted=math.fsum(z['sourceReleaseL1']*A[r['c']]for r,z in zip(reports,ms)),maxIndividualMantleRelativeInitial=max(z['maxIndividualMantleRelativeInitial']for z in ms),maxStrictIndividualMantleRelativeInitial=max(z['maxIndividualMantleRelativeInitial']for z in strictms),maxGrowingIndividualMantleRelativeInitial=max(z['maxIndividualMantleRelativeInitial']for z in growms),maxBankMantleL1RelativeInitial=max(z['mantleL1RelativeInitial']for z in ms),maxSourceMantleL1RelativeInitial=max(z['sourceMantleL1RelativeInitial']for z in ms),maxMatchedRootErrorSec=max(z['maxMatchedRootErrorSec']for z in ms),maxMergedBound=max(z['maxMergedIndividualBound']for z in ms),sumNfev=sum(z['cost']['nfev']for z in ms),sumCPU=math.fsum(z['cost']['CPU']for z in ms),positive=sum(z['positive']for z in ms),subOne=sum(z['subOne']for z in ms),oraclePositive=sum(z['oraclePositive']for z in ms),oracleSubOne=sum(z['oracleSubOne']for z in ms))
    res=dict(status='validated selected frozen banks only',sourceSHA=sha(E.Q/'results.json'),carrierSHA=x['sourceSHA'],bankSHA=report['bankSHA'],rankingSHA=sha(P/'ranking.json'),bankCount=len(reports),strictBankCount=sum(r['ranking']['eta']is not None for r in reports),growingBankCount=sum(r['ranking']['eta']is None for r in reports),raw=sum(r['raw']for r in reports),Q232phaseGroups=sum(r['Q232phaseGroups']for r in reports),Q232historyRows=sum(r['Q232historyRows']for r in reports),Q232nfev=sum(r['Q232nfev']for r in reports),oracleNfev=sum(r['oracleCost']['nfev']for r in reports),oracleCPU=math.fsum(r['oracleCost']['CPU']for r in reports),wall=time.monotonic()-start,peakWorkerRSSKiB=max(r['peakRSSKiB']for r in reports),budgets=overall,banks=reports)
    (P/'results.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n');print({k:v for k,v in res.items()if k!='banks'},flush=True)
if __name__=='__main__':main()
