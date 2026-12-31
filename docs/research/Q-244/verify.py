"""Independent audit of saved raw/candidate receipts, group certificates, source
histograms and selection. Replays two small/independent phases and tests guards.
"""
import json,math,time,resource,hashlib,collections
from pathlib import Path
import numpy as np
import run as X
E=X.E;P=Path(__file__).resolve().parent;A=E.A
V=X.loadmod("q244_independent_Q238_verifier",E.D/'Q-238/verify.py')
count=0;worst=collections.defaultdict(float)
def ck(ok,n=1):
    global count
    assert bool(ok);count+=n
def close(a,b,tag,tol=4e-11):
    a=np.asarray(a);b=np.asarray(b);z=float(np.max(abs(a-b)/np.maximum(np.maximum(abs(a),abs(b)),1e-250),initial=0));worst[tag]=max(worst[tag],z);ck(z<=tol,a.size)
def source_hist(s,fields):
    d=collections.defaultdict(list)
    for k,row in zip(s,fields):d[int(k)].append(row)
    result=np.zeros((3840,fields.shape[1]))
    for k,rows in d.items():
        result[k]=[math.fsum(y[j]for y in rows)for j in range(fields.shape[1])]
    return result
def validate_rows(a,n,i):
    ck(np.isfinite(a).all(),a.size);m,N,t=a.T
    ck(np.all(m>=0) and np.all(N>=0) and np.all(t<=50.),len(n))
    ck(np.all((m>0)==(N>0)) and np.all((N==n)|(N==0.)),len(n))
    ck(np.all((t>=0)==(N==0.)),len(n))
def check_candidate(c,l,raw,ref,cand,groups,state,row,budget,q,p,proof):
    i,n=raw[:,3:5].T;s=raw[:,0].astype(int);b=raw[:,2].astype(int);spec=i/n
    fi,fn,ft=cand.T;oi,on,ot=ref.T
    validate_rows(cand,n,i);validate_rows(ref,n,i)
    # Independent stronger lifetime enclosure with 96 panels and separate thermodynamic formulas.
    multi=[j for j,g in enumerate(groups)if len(g)>1];boundMap={}
    if multi:
        low,_=V.interval(np.array([min(spec[groups[j]])for j in multi]),q,p,i)
        _,high=V.interval(np.array([max(spec[groups[j]])for j in multi]),q,p,i)
        boundMap={j:(lo,hi)for j,lo,hi in zip(multi,low,high)}
    L,U,pmin,pmax,al,ah,Smax=V.endpoints(q,p,i);eta=None
    if Smax<1 and ah/E.R0/(1-Smax)<1:
        ps=E.M.psat(L);ratio=E.M.psat(U)/ps*math.exp((ah-al)/E.R0)
        eta=math.sqrt(U/L)*(ratio*ps-pmin)/(ps-pmax)-1+3e-11
    membership=np.zeros(len(raw),int);obsTags=0;maxBound=0.;activeMerged=0;extMerged=0
    err=abs(fi-oi)/i
    tagI=collections.defaultdict(list);tagN=collections.defaultdict(list)
    for j,g in enumerate(groups):
        membership[g]+=1;ck(len(set(b[g]))==1,len(g))
        if np.any((state[g]==-1)|(s[g]==895)):ck(len(g)==1)
        for sd in set(s[g]):
            h=g[s[g]==sd];qI=math.fsum(i[h]);qN=math.fsum(n[h]);ck(qI>0 and qN>0)
            obsTags+=1;tagI[sd].append(qI);tagN[sd].append(qN)
        if len(g)>1:
            ck(np.all(state[g]==state[g[0]]) and state[g[0]]>=0 and np.all(s[g]!=895))
            ck(np.all((fn[g]>0)==(on[g]>0)))
            lo,hi=boundMap[j]
            if state[g[0]]==0:
                ck(hi<50-1e-7 and np.all(fi[g]==0) and np.all(oi[g]==0));extMerged+=len(g)
            else:
                ck(lo>50+1e-7 and eta is not None)
                bound=(max(spec[g])-min(spec[g])+eta*max(spec[g]))/spec[g]
                ck(np.max(bound)<=budget+1e-8 and np.all(err[g]<=bound+1e-7),len(g));maxBound=max(maxBound,float(max(bound)));activeMerged+=len(g)
                # Same candidate phase radius on all active members, source numbers unmodified.
                close(fi[g]/fn[g],np.full(len(g),fi[g[0]]/fn[g[0]]),'commonSpecificMantle',tol=3e-15)
        else:ck(fn[g[0]] in (0.,n[g[0]]))
    ck(np.all(membership==1),len(raw));ck(obsTags==proof['tags']);ck(activeMerged==proof['mergedSurvivingRaw'] and extMerged==proof['mergedExtinctRaw'])
    actual=source_hist(s,np.column_stack((i,n,fi,fn,n-fn)));oracle=source_hist(s,np.column_stack((i,n,oi,on,n-on)))
    for sd in tagI:close(math.fsum(tagI[sd]),actual[sd,0],'sourceOpeningTagI');close(math.fsum(tagN[sd]),actual[sd,1],'sourceOpeningTagN')
    # Independently computed fsum source receipts (different summation order).
    sourceReleaseL1=math.fsum(abs(actual[:,4]-oracle[:,4]));close(sourceReleaseL1,proof['sourceReleaseL1'],'sourceReleaseL1',tol=4e-11)
    close(math.fsum(abs(fi-oi))/math.fsum(i),proof['mantleL1RelativeInitial'],'mantleL1')
    close(float(max(err)),proof['maxIndividualMantleRelativeInitial'],'maxIndividual')
    mismatch=(fn>0)!=(on>0);ck(int(np.sum(mismatch))==proof['supportMismatch']);ck(int(np.sum(mismatch&(state==-1)))==proof['ambiguousSupportMismatch'])
    ck(int(np.sum(mismatch&(s==895)))==proof['protectedSupportMismatch']);ck(np.all(~mismatch[state>=0]))
    ck(int(np.sum(fn>0))==proof['positive']);ck(int(np.sum((fn>0)&(fn*A[c]<1)))==proof['subOne'])
    ck(int(np.sum(on>0))==proof['oraclePositive']);ck(int(np.sum((on>0)&(on*A[c]<1)))==proof['oracleSubOne'])
    matched=(ot>=0)&(ft>=0);close(np.max(abs(ft[matched]-ot[matched]),initial=0),proof['maxMatchedRootErrorSec'],'rootError')
    ck(X.hasharr(cand)==proof['candidateSHA'])
    # Independently bound all robust paths' support, not just merged members.
    if eta is not None:
        robust=np.flatnonzero(state>=0);lo,hi=V.interval(spec[robust],q,p,i)
        ck(np.all(lo[state[robust]==1]>50+1e-7)and np.all(hi[state[robust]==0]<50-1e-7),len(robust))
    return actual,oracle
def main():
    start=time.monotonic();result=json.load(open(P/'results.json'));report=json.load(open(E.Q/'results.json'));bk=np.load(E.Q/'stage4-bank.npz');x=E.A226.load(4);_,a=E.V.old(3);prior=E.V.prior(a)
    ck(X.sha(E.Q/'results.json')==result['sourceSHA']);ck(X.sha(P/'ranking.json')==result['rankingSHA'])
    ranking,picked=X.select(report,bk,x,prior);orig=json.load(open(P/'ranking.json'));ck(len(orig)==len(ranking)==426)
    for z,o in zip(ranking,orig):
        ck((z['c'],z['l'],z['raw'],z['ambiguous'],z['trace'])==(o['c'],o['l'],o['raw'],o['ambiguous'],o['trace']))
        close(z['weightedAmbiguous'],o['weightedAmbiguous'],'rankingAmbiguous');close(z['weightedN'],o['weightedN'],'rankingN')
    records={(r['c'],r['l']):r for r in result['banks']};ck(records.keys()==picked.keys())
    histIDs=[];histRows=[];reruns=[];guard=0;rawCount=0;sourceRows=0;positive=[0,0];trace=[0,0];rawOraclePositive=0;rawOracleTrace=0
    for (c,l),ids,v in E.R.rows(report):
        if (c,l)not in records:continue
        row=records[c,l];ck(row['reason']==picked[c,l]);raw=E.PA.raw_inputs(c,l,x,prior);i,n=raw[:,3:5].T;s=raw[:,0].astype(int);rawCount+=len(raw);q=bk['q'][c,l];p=float(bk['p'][c,l])
        # Every selected path, actual Q226 initial source ledger, and immutable input hash.
        ck(X.hasharr(raw)==row['rawSHA']);close(source_hist(s,raw[:,3:5]),source_hist(ids[:,2],v[:,:2]),'actualRawSourceOpening')
        f=P/row['file'];ck(X.sha(f)==row['fileSHA']);npz=np.load(f);ref=npz['oracle'];ck(ref.shape==(len(raw),3)and X.hasharr(ref)==row['oracleSHA']);validate_rows(ref,n,i)
        rawOraclePositive+=int(np.sum(ref[:,1]>0));rawOracleTrace+=int(np.sum((ref[:,1]>0)&(ref[:,1]*A[c]<1)))
        oracle=None;chs=[]
        for j,(budget,key) in enumerate(zip(X.BUDGETS,('candidate005','candidate01'))):
            E.ERR=E.TOL=budget;g,I,N,st,plan=E.plan(raw,q,p);pr=row['budgetResults'][j];ck(plan['planSHA']==pr['planSHA'] and len(g)==pr['groups'])
            cand=npz[key];ck(cand.shape==ref.shape)
            hh,oo=check_candidate(c,l,raw,ref,cand,g,st,plan,budget,q,p,pr)
            chs.append(hh);oracle=oo;positive[j]+=pr['positive'];trace[j]+=pr['subOne']
            # one strict small and one large growing heldout, independently rerun LSODA actual, exact.
            if (c,l)in [(8,0),(284,0)]:
                t=time.monotonic();bb=E.R.B.bank(E.M,E.K,q,p,I,N,50.);fi=np.empty_like(i);fn=np.empty_like(n);tm=np.empty_like(n)
                for k,gg in enumerate(g):
                    if len(gg)==1:fi[gg]=bb['I'][k];fn[gg]=bb['N'][k]
                    else:fi[gg]=bb['I'][k]*(n[gg]/N[k]);fn[gg]=n[gg] if bb['N'][k]>0 else 0.
                    tm[gg]=bb['times'][k]
                ck(np.array_equal(np.column_stack((fi,fn,tm)),cand),cand.size);reruns.append(dict(c=c,l=l,budget=budget,method='streaming LSODA',exact=True,nfev=bb['nfev'],wall=time.monotonic()-t))
        if (c,l)==(8,0):
            t=time.monotonic();dense=E.PA.Old.bank(E.M,E.K,q,p,i,n,50.,'DOP853',rtol=3e-10,atol=2e-12);ck(np.array_equal(X.arr(dense),ref),ref.size);ck(dense['nfev']==row['oracleCost']['nfev']);reruns.append(dict(c=c,l=l,method='original dense DOP853',exact=True,nfev=dense['nfev'],wall=time.monotonic()-t))
            # Deliberately too-small cap (do not alter archived receipts).
            cap=X.O.MAX_RAW;X.O.MAX_RAW=1;sha0=X.hasharr(raw)
            try:
                try:X.O.bank(E.M,E.K,q,p,i,n,50.,E.PA.Old.base)
                except ValueError:guard+=1
                else:raise AssertionError('raw cap did not reject')
            finally:X.O.MAX_RAW=cap
            ck(X.hasharr(raw)==sha0)
            # Corrupt one positive oracle or candidate N and prove receipt check rejects.
            z=ref.copy();z[0,1]=n[0] if z[0,1]==0 else 0.
            try:validate_rows(z,n,i)
            except AssertionError:guard+=1
            else:raise AssertionError('support corruption accepted')
        old=source_hist(ids[:,2],np.column_stack((v[:,:2],v[:,2:4],v[:,1]-v[:,3])))
        present=np.flatnonzero(oracle[:,1]>0);histIDs.append(np.column_stack((np.full(len(present),c),np.full(len(present),l),present)).astype(np.int32))
        # columns: initial I,N (oracle raw); then final I,N,release for oracle/Q232/0.5%/1%.
        histRows.append(np.column_stack((oracle[present,:2],oracle[present,2:],old[present,2:],chs[0][present,2:],chs[1][present,2:])))
        sourceRows+=len(present)
    ck(rawCount==result['raw'] and guard==2);ck(len(records)==13);ck(len(reruns)==5)
    for j,b in enumerate(X.BUDGETS):
        z=result['budgets'][str(b)];ck(z['positive']==positive[j] and z['subOne']==trace[j] and z['oraclePositive']==rawOraclePositive and z['oracleSubOne']==rawOracleTrace)
    ids=np.concatenate(histIDs);a=np.concatenate(histRows);ck(ids.shape==(sourceRows,3)and a.shape==(sourceRows,14)and np.isfinite(a).all())
    histfiles=[]
    for st in range(0,len(ids),30000):
        f=P/f'source-histogram-{len(histfiles):02d}.npz';np.savez_compressed(f,ids=ids[st:st+30000],values=a[st:st+30000]);ck(f.stat().st_size<900000);histfiles.append(dict(file=f.name,sha=X.sha(f),rows=len(ids[st:st+30000])))
    out=dict(status='PASS',checks=count,maxErrors=dict(worst),banks=len(records),rawPaths=rawCount,sourceHistogramRows=sourceRows,sourceHistogramFiles=histfiles,histogramColumns=['initialI','initialN','rawFinalI','rawFinalN','rawReleased','Q232FinalI','Q232FinalN','Q232Released','005FinalI','005FinalN','005Released','01FinalI','01FinalN','01Released'],strictIndependentReruns=reruns,capAndCorruptionRejected=guard,positive=positive,subOne=trace,oraclePositive=rawOraclePositive,oracleSubOne=rawOracleTrace,wall=time.monotonic()-start,RSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    (P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(out,flush=True)
if __name__=='__main__':main()
