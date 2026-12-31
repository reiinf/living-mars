"""Conservative eligibility gate for actual frozen Q226 stage4 banks.
Q232 fallback is exact replay of the archived approximation, NOT exact raw.
"""
import json,sys,math,time,resource,signal,collections,hashlib,importlib.util
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
import multiprocessing as mp
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
sys.path.insert(0,str(D/'Q-238'))
import experiment as E
def loadmod(name,f):
    sp=importlib.util.spec_from_file_location(name,f);o=importlib.util.module_from_spec(sp);sys.modules[name]=o;sp.loader.exec_module(o);return o
Q244=loadmod("q250_q244_run",D/'Q-244/run.py');O=Q244.O
M=E.M;K=E.K;A=E.A;B=E.R.B
ETA_LIMIT=.005;BUDGET=.01;MIN_REL_SAVING=.10;MIN_ABS_SAVING=16
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def hasharr(*a):return E.R.hasharrays(*a)
def cost(start,cpu,b):return dict(CPU=time.process_time()-cpu,wall=time.monotonic()-start,nfev=b['nfev'],steps=b.get('acceptedSteps'),RSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
def plan(raw,q,p):
    E.ERR=E.TOL=BUDGET
    return E.plan(raw,q,p)
def gate(row,base):
    # Fail closed: even a single unresolved raw path => use archival Q232, not
    # a claim that Q232 has certified the unmerged raw path.
    if row['eta'] is None:return "growing_or_nonmonotone"
    if row['eta']>ETA_LIMIT:return "high_eta"
    if row['ambiguous']>0:return "ambiguous"
    if row['groups']>B.MAX_GROUPS:return "cap"
    if row['maxBoundRelativeInitial']>BUDGET+1e-11:return "bound"
    saved=base-row['groups']
    if saved<MIN_ABS_SAVING or saved/base<MIN_REL_SAVING:return "no_saving"
    return "eligible"
def rank_all(report,bk,x,prior):
    expected={(z['c'],z['l']):z for z in report['phaseStats']};rows=[]
    t=time.monotonic();cpu=time.process_time()
    for (c,l),ids,v in E.R.rows(report):
        p0=time.process_time();raw=E.PA.raw_inputs(c,l,x,prior);remapCPU=time.process_time()-p0
        q=bk['q'][c,l];p=float(bk['p'][c,l]);p0=time.process_time();g,I,N,st,row=plan(raw,q,p);planCPU=time.process_time()-p0
        base=expected[c,l]['groups'];s=raw[:,0].astype(int);i,n=raw[:,3:5].T
        env,_=E.env(q,p,i);state,lo,hi=E.classify(i/n,env);assert np.array_equal(st,state)
        margin=None
        if env is not None:
            v0=50-hi[st==0];v1=lo[st==1]-50
            if len(v0)+len(v1)>0:margin=float(min(np.min(v0,initial=np.inf),np.min(v1,initial=np.inf)))
        row.update(c=c,l=l,Q232groups=base,Q232historyRows=len(ids),Q232nfev=expected[c,l]['nfev'],reason=gate(row,base),weightedAmbiguous=float(math.fsum(n[st==-1])*A[c]),initialMantleKg=float(math.fsum(i)*A[c]),trace=int(np.sum(n*A[c]<1)),protectedN=float(math.fsum(n[s==895])*A[c]),marginSec=margin,relativeSaving=(base-row['groups'])/base,remapCPU=remapCPU,planCPU=planCPU)
        rows.append(row)
    return rows,dict(wall=time.monotonic()-t,CPU=time.process_time()-cpu)
def select(rows):
    previous={(r['c'],r['l'])for r in json.load(open(D/'Q-244/results.json'))['banks']}
    elig=[r for r in rows if r['reason']=='eligible' and (r['c'],r['l'])not in previous];fallback=[r for r in rows if r['reason']!='eligible' and (r['c'],r['l'])not in previous]
    chosen=collections.defaultdict(list)
    def pick(pool,key,reason,reverse=True):
        # Exclude already selected, deterministic ordering, no oracle seen.
        pool=[r for r in pool if (r['c'],r['l'])not in chosen]
        if pool:
            r=sorted(pool,key=lambda z:(key(z),-z['c'],-z['l']),reverse=reverse)[0];chosen[r['c'],r['l']].append(reason)
    pick(elig,lambda r:r['Q232groups']-r['groups'],'largest absolute expected group saving')
    pick(elig,lambda r:r['relativeSaving'],'largest relative expected saving')
    pick(elig,lambda r:r['initialMantleKg'],'largest eligible mantle stock')
    pick(elig,lambda r:r['eta'],'highest eligible eta')
    pick([r for r in elig if r['marginSec']is not None],lambda r:r['marginSec'],'closest robust threshold margin',False)
    pick([r for r in elig if r['protected']>0],lambda r:r['protectedN'],'largest eligible protected 895 weight')
    pick(elig,lambda r:r['trace'],'largest eligible sub-one count')
    pick([r for r in fallback if r['reason']=='ambiguous'],lambda r:r['weightedAmbiguous'],'largest heldout ambiguous weight')
    pick([r for r in fallback if r['reason']=='high_eta'],lambda r:r['eta'],'highest heldout eta')
    pick([r for r in fallback if r['reason']=='no_saving'],lambda r:r['Q232groups'],'largest heldout no-saving bank')
    pick([r for r in fallback if r['reason']=='growing_or_nonmonotone'],lambda r:r['initialMantleKg'],'largest heldout growing stock')
    return chosen,previous
def distribute(g,I,N,b,i,n,style):
    fi=np.empty_like(i);fn=np.empty_like(n);tm=np.empty_like(n)
    for j,h in enumerate(g):
        if len(h)==1:fi[h]=b['I'][j];fn[h]=b['N'][j]
        else:
            # Q232 archived phase grouping multiplication order deliberately exact.
            fi[h]=b['I'][j]*n[h]/N[j] if style=='Q232' else b['I'][j]*(n[h]/N[j])
            fn[h]=n[h] if b['N'][j]>0 else 0.
        tm[h]=b['times'][j]
    return np.column_stack((fi,fn,tm))
def map_raw_to_history(raw,ids,v):
    # Independently reconstruct Q226 same-source 0.2% groups; target 895 unmerged.
    # Exact per-path association not archived, and multiplication order differs by ulps.
    # Compare source-group sums, reject if grouping structure/ledger fails.
    s=raw[:,0].astype(int);br=raw[:,1].astype(int);k=raw[:,2].astype(int);i,n=raw[:,3:5].T;x=i/n
    hkeys=collections.defaultdict(list);rkeys=collections.defaultdict(list)
    for j in range(len(raw)):rkeys[s[j],k[j]].append(j)
    for j in range(len(ids)):hkeys[int(ids[j,2]),int(ids[j,4])].append(j)
    assert hkeys.keys()==rkeys.keys()
    mapping=np.full(len(raw),-1,np.int32);maxErr=0.;ties=0
    for (seed,bin),jj in rkeys.items():
        jj=np.array(jj);hh=np.array(hkeys[seed,bin])
        if seed==895:
            # Each original branch remains singleton. Sort by both ratio and N for
            # stable disambiguation; if equal receipts occur, complete support is identical.
            rr=jj[np.lexsort((n[jj],i[jj],x[jj]))]
            xx=v[hh,0]/v[hh,1];hh=hh[np.lexsort((v[hh,1],v[hh,0],xx))]
            # For roundoff-equivalent ratio groups, match by relative I,N, not fragile float order.
            remain=set(map(int,hh))
            for j in rr:
                scores=[(max(abs(float(i[j])-v[h,0])/max(i[j],v[h,0]),abs(float(n[j])-v[h,1])/max(n[j],v[h,1])),h)for h in remain]
                er,h=min(scores);assert er<4e-11;maxErr=max(maxErr,er);mapping[j]=h;remain.remove(h)
                if sum(t[0]<4e-11 for t in scores)>1:ties+=1
            assert not remain
        else:
            rr=jj[np.argsort(x[jj],kind='stable')];hh=hh[np.argsort(v[hh,0]/v[hh,1],kind='stable')]
            pos=0;groups=[]
            while pos<len(rr):
                end=int(np.searchsorted(x[rr],x[rr[pos]]*1.002,side='right'));groups.append(rr[pos:end]);pos=end
            assert len(groups)==len(hh)
            for g,h in zip(groups,hh):
                ii=math.fsum(i[g]);nn=math.fsum(n[g]);er=max(abs(ii-v[h,0])/max(ii,v[h,0]),abs(nn-v[h,1])/max(nn,v[h,1]));assert er<4e-11;maxErr=max(maxErr,er);mapping[g]=h
    assert np.all(mapping>=0)
    return mapping,maxErr,ties
def expand_baseline(raw,ids,v,base):
    m,er,ties=map_raw_to_history(raw,ids,v);i,n=raw[:,3:5].T
    # Source count proportions, not exact raw trajectory (Q232 grouped history).
    fn=np.where(base[m,1]>0,n,0.);fi=np.where(base[m,1]>0,base[m,0]*n/v[m,1],0.)
    tm=base[m,2];assert np.all((fi>0)==(fn>0)) and np.all((tm>=0)==(fn==0))
    return np.column_stack((fi,fn,tm)),m,er,ties
def compare(raw,ref,cand,c,l):
    i,n=raw[:,3:5].T;s=raw[:,0].astype(int);oi,on,ot=ref.T;fi,fn,ft=cand.T
    assert np.all((fi>0)==(fn>0))and np.all((fn==n)|(fn==0.))and np.all((ft>=0)==(fn==0.))
    mismatch=(fn>0)!=(on>0);err=abs(fi-oi)/i;h0=Q244.hist(s,i,n,oi,on);h=Q244.hist(s,i,n,fi,fn);t=s==895;matched=(ft>=0)&(ot>=0)
    return dict(supportMismatch=int(mismatch.sum()),mismatchedN=float(math.fsum(n[mismatch])),weightedMismatchedN=float(math.fsum(n[mismatch])*A[c]),targetSupportMismatch=int(np.sum(mismatch&t)),sourceReleaseL1=float(math.fsum(abs(h[:,4]-h0[:,4]))),sourceMantleL1RelativeInitial=float(math.fsum(abs(h[:,2]-h0[:,2]))/math.fsum(i)),maxIndividualMantleRelativeInitial=float(np.max(err)),mantleL1RelativeInitial=float(math.fsum(abs(fi-oi))/math.fsum(i)),maxMatchedRootErrorSec=float(np.max(abs(ft[matched]-ot[matched]),initial=0)),positive=int(np.sum(fn>0)),subOne=int(np.sum((fn>0)&(fn*A[c]<1))),oraclePositive=int(np.sum(on>0)),oracleSubOne=int(np.sum((on>0)&(on*A[c]<1))),targetRelease=float(h[895,4]),targetOracleRelease=float(h0[895,4]),targetActive=float(h[895,3]),targetOracleActive=float(h0[895,3]),targetMaxIndividualMantleRelativeInitial=float(np.max(err[t],initial=0)),sourceFinalSHA=hasharr(h[:,2:]))
def alarm(sig,frame):raise TimeoutError("Q250 bank wall limit")
def worker(key,raw,ids,v,q,p,reason,ranking,expected):
    signal.signal(signal.SIGALRM,alarm);signal.alarm(240)
    try:
        c,l=key;i,n=raw[:,3:5].T;s=raw[:,0].astype(int)
        # Controlled Q232 phase on same host/process. It must match actual archive exactly.
        t=time.monotonic();cpu=time.process_time();g0,I0,N0=E.R.phase_groups(ids,v);tgroup=time.process_time()-cpu
        t=time.monotonic();cpu=time.process_time();bb=B.bank(M,K,q,p,I0,N0,50.);baseCost=cost(t,cpu,bb)
        base=distribute(g0,I0,N0,bb,v[:,0],v[:,1],"Q232")
        assert np.array_equal(base,v[:,2:5]) and bb['nfev']==expected['nfev']
        baseCost['groupCPU']=tgroup
        baseline,mapping,mapErr,ties=expand_baseline(raw,ids,v,base)
        # Policy plan recomputed in worker to obtain precise controlled cost.
        t=time.monotonic();cpu=time.process_time();g,I,N,st,row=plan(raw,q,p);planCost=dict(CPU=time.process_time()-cpu,wall=time.monotonic()-t)
        decision=gate(row,len(g0));assert decision==ranking['reason'] and row['planSHA']==ranking['planSHA']
        chosenCost=None;cand=None
        if decision=='eligible':
            t=time.monotonic();cpu=time.process_time();b=B.bank(M,K,q,p,I,N,50.);chosenCost=cost(t,cpu,b);cand=distribute(g,I,N,b,i,n,"candidate")
        else:
            # No extra phase calculation, unchanged Q232.
            cand=baseline.copy();chosenCost=baseCost.copy()
        t=time.monotonic();cpu=time.process_time();o=O.bank(M,K,q,p,i,n,50.,E.PA.Old.base);oracleCost=cost(t,cpu,o);ref=Q244.arr(o)
        baseMetrics=compare(raw,ref,baseline,c,l);chosenMetrics=compare(raw,ref,cand,c,l)
        cert=None
        if decision=='eligible':
            cert=Q244.metrics(raw,(ids,v),ref,cand,g,st,row,c,l,BUDGET,ranking)
            assert cert['ambiguous']==0 and cert['supportMismatch']==0 and cert['sourceReleaseL1']==0
            assert cert['targetSupportMismatch']==0 if 'targetSupportMismatch'in cert else cert['protectedSupportMismatch']==0
        # Exact source-tag receipt of the actual archival Q232 output, separate
        # from expanded raw interpretation (floating summation differences).
        oldHist=Q244.hist(ids[:,2],v[:,0],v[:,1],base[:,0],base[:,1])
        oracleHist=Q244.hist(s,i,n,ref[:,0],ref[:,1])
        sourceL1=float(math.fsum(abs(oldHist[:,4]-oracleHist[:,4])))
        stats=dict(c=c,l=l,reason=reason,decision=decision,raw=len(raw),ranking=ranking,baselineGroups=len(g0),chosenGroups=(len(g) if decision=='eligible' else len(g0)),baselineCost=baseCost,planCost=planCost,chosenCost=chosenCost,oracleCost=oracleCost,baselineMetrics=baseMetrics,chosenMetrics=chosenMetrics,candidateCertificate=cert,baselineExactArchive=True,baselineRawMappingMaxRelative=mapErr,protectedMappingTies=ties,baselineArchiveSourceReleaseL1=sourceL1,rawSHA=hasharr(raw),baselineReceiptSHA=hasharr(base),mappingSHA=hasharr(mapping),oracleSHA=hasharr(ref),chosenSHA=hasharr(cand),peakRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        return stats,ref,cand,mapping
    finally:signal.alarm(0)
def main():
    report=json.load(open(E.Q/'results.json'));bk=np.load(E.Q/'stage4-bank.npz');x=E.A226.load(4);_,a=E.V.old(3);prior=E.V.prior(a)
    assert sha(E.Q/'stage4-bank.npz')==report['bankSHA'] and len(json.load(open(D/'Q-220/carrier.json'))['steps'])==4
    rows,rankingCost=rank_all(report,bk,x,prior);chosen,previous=select(rows);assert not set(chosen)&previous
    rmap={(z['c'],z['l']):z for z in rows};expected={(z['c'],z['l']):z for z in report['phaseStats']}
    (P/'eligibility.jsonl').write_text(''.join(json.dumps(z,separators=(',',':'),allow_nan=False)+'\n'for z in rows))
    print('eligible',sum(z['reason']=='eligible'for z in rows),'selection',dict(chosen),flush=True)
    stats=[];start=time.monotonic()
    with ProcessPoolExecutor(max_workers=2,mp_context=mp.get_context('fork'))as pool:
        jobs={}
        for key,ids,v in E.R.rows(report):
            if key not in chosen:continue
            c,l=key;raw=E.PA.raw_inputs(c,l,x,prior);jobs[pool.submit(worker,key,raw,ids,v,bk['q'][c,l],float(bk['p'][c,l]),chosen[key],rmap[key],expected[key])]=key
        for fut in as_completed(jobs):
            key=jobs[fut];r,ref,cand,mapping=fut.result();assert key==(r['c'],r['l'])
            f=P/f'bank-{key[0]}-{key[1]}.npz';np.savez_compressed(f,oracle=ref,chosen=cand,mapping=mapping)
            assert f.stat().st_size<900000;r.update(file=f.name,fileSHA=sha(f));stats.append(r)
            print('done',key,r['decision'],'groups',r['baselineGroups'],r['chosenGroups'],'raw',r['raw'],'baselineMismatch',r['baselineMetrics']['supportMismatch'],'chosenMismatch',r['chosenMetrics']['supportMismatch'],'CPU',r['baselineCost']['CPU'],r['chosenCost']['CPU'],flush=True)
    stats.sort(key=lambda r:(r['c'],r['l']));assert len(stats)==len(chosen)
    out={}
    for name,ss in [('all',stats),('eligible',[r for r in stats if r['decision']=='eligible']),('fallback',[r for r in stats if r['decision']!='eligible'])]:
        if not ss:continue
        baseCPU=math.fsum(r['baselineCost']['CPU']+r['baselineCost']['groupCPU']for r in ss);newCPU=math.fsum(r['chosenCost']['CPU']+(r['baselineCost']['groupCPU']if r['decision']!='eligible'else 0.)for r in ss);planCPU=math.fsum(r['planCost']['CPU']for r in ss)
        out[name]=dict(banks=len(ss),raw=sum(r['raw']for r in ss),baselineGroups=sum(r['baselineGroups']for r in ss),chosenGroups=sum(r['chosenGroups']for r in ss),baselineNfev=sum(r['baselineCost']['nfev']for r in ss),chosenNfev=sum(r['chosenCost']['nfev']for r in ss),baselineControlledCPU=baseCPU,chosenControlledCPUExclPolicy=newCPU,policyPlanCPU=planCPU,chosenWithPolicyCPU=newCPU+planCPU,oracleCPU=math.fsum(r['oracleCost']['CPU']for r in ss),baselineSupportMismatch=sum(r['baselineMetrics']['supportMismatch']for r in ss),chosenSupportMismatch=sum(r['chosenMetrics']['supportMismatch']for r in ss),chosenTargetSupportMismatch=sum(r['chosenMetrics']['targetSupportMismatch']for r in ss),baselineReleaseL1AreaWeighted=math.fsum(r['baselineMetrics']['sourceReleaseL1']*A[r['c']]for r in ss),chosenReleaseL1AreaWeighted=math.fsum(r['chosenMetrics']['sourceReleaseL1']*A[r['c']]for r in ss),maxChosenIndividualMantleRelativeInitial=max(r['chosenMetrics']['maxIndividualMantleRelativeInitial']for r in ss),maxChosenBankL1RelativeInitial=max(r['chosenMetrics']['mantleL1RelativeInitial']for r in ss),maxChosenRootErrorSec=max(r['chosenMetrics']['maxMatchedRootErrorSec']for r in ss),chosenPositive=sum(r['chosenMetrics']['positive']for r in ss),chosenSubOne=sum(r['chosenMetrics']['subOne']for r in ss),oraclePositive=sum(r['chosenMetrics']['oraclePositive']for r in ss),oracleSubOne=sum(r['chosenMetrics']['oracleSubOne']for r in ss))
    reasonCounts=collections.Counter(z['reason']for z in rows);base=sum(z['Q232groups']for z in rows);planned=sum(z['groups']if z['reason']=='eligible'else z['Q232groups']for z in rows)
    d=dict(status='heldout actual frozen bank experiment; no fifth',bankCount=len(stats),baselineSHA=sha(E.Q/'results.json'),carrierSHA=x['sourceSHA'],bankSHA=report['bankSHA'],eligibilitySHA=sha(P/'eligibility.jsonl'),planBanks=len(rows),reasonCounts=dict(reasonCounts),allBanksBaselineGroups=base,allBanksPlannedAdaptiveGroups=planned,eligibleRawPaths=sum(z['raw']for z in rows if z['reason']=='eligible'),eligibleSourceTags=sum(z['tagRecords']for z in rows if z['reason']=='eligible'),rankCost=rankingCost,selectionCostWall=time.monotonic()-start,peakWorkerRSSKiB=max(r['peakRSSKiB']for r in stats),selection=out,banks=stats)
    (P/'results.json').write_text(json.dumps(d,indent=2,allow_nan=False)+'\n');print({k:v for k,v in d.items()if k!='banks'},flush=True)
if __name__=='__main__':main()
