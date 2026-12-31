"""Audit eligibility gate, actual selected raw outputs, exact Q232 receipts,
and all selected source tags independently. Reconstruct only new receipts.
"""
import json,math,time,resource,hashlib,collections
from pathlib import Path
import numpy as np
import run as X
E=X.E;P=X.P;A=E.A
V=X.loadmod("q250_independent_Q238_verifier",E.D/'Q-238/verify.py')
count=0;worst=collections.defaultdict(float)
def ck(ok,n=1):
    global count
    assert bool(ok);count+=n
def close(a,b,tag,tol=4e-11):
    a=np.asarray(a);b=np.asarray(b);z=float(np.max(abs(a-b)/np.maximum(np.maximum(abs(a),abs(b)),1e-250),initial=0));worst[tag]=max(worst[tag],z);ck(z<=tol,a.size)
def hist(s,fields):
    d=collections.defaultdict(list)
    for k,row in zip(s,fields):d[int(k)].append(row)
    result=np.zeros((3840,fields.shape[1]))
    for k,rr in d.items():result[k]=[math.fsum(y[j]for y in rr)for j in range(fields.shape[1])]
    return result
def validate_rows(a,n):
    ck(np.isfinite(a).all(),a.size);m,N,t=a.T
    ck(np.all(m>=0)and np.all(N>=0)and np.all(t<=50.),len(n));ck(np.all((m>0)==(N>0))and np.all((N==n)|(N==0)),len(n));ck(np.all((t>=0)==(N==0)),len(n))
def check_eligible(raw,groups,state,row,q,p):
    i,n=raw[:,3:5].T;s=raw[:,0].astype(int);b=raw[:,2].astype(int);spec=i/n
    ck(row['eta']is not None and row['eta']<=.005 and row['ambiguous']==0 and np.all(state>=0))
    L,U,pmin,pmax,al,ah,Smax=V.endpoints(q,p,i);ps=E.M.psat(L);ratio=E.M.psat(U)/ps*math.exp((ah-al)/E.R0)
    eta=math.sqrt(U/L)*(ratio*ps-pmin)/(ps-pmax)-1+3e-11
    ck(Smax<1 and ah/E.R0/(1-Smax)<1 and eta<=.0050001)
    lo,hi=V.interval(spec,q,p,i)
    ck(np.all(lo[state==1]>50+1e-7)and np.all(hi[state==0]<50-1e-7),len(spec))
    cover=np.zeros(len(raw),np.int32)
    for g in groups:
        cover[g]+=1;ck(len(set(b[g]))==1 and np.all(state[g]==state[g[0]]),len(g))
        if np.any(s[g]==895):ck(len(g)==1)
        if state[g[0]]==1:
            bound=(max(spec[g])-min(spec[g])+eta*max(spec[g]))/min(spec[g])
            ck(bound<=.01+1e-8)
    ck(np.all(cover==1),len(raw))
    return eta,lo,hi
def check_metric(raw,ref,cand,c,l,receipt):
    i,n=raw[:,3:5].T;s=raw[:,0].astype(int);validate_rows(ref,n);validate_rows(cand,n)
    fi,fn,ft=cand.T;oi,on,ot=ref.T;m=(fn>0)!=(on>0);err=abs(fi-oi)/i
    h=hist(s,np.column_stack((i,n,fi,fn,n-fn)));h0=hist(s,np.column_stack((i,n,oi,on,n-on)))
    ck(int(m.sum())==receipt['supportMismatch']);ck(int(np.sum(m&(s==895)))==receipt['targetSupportMismatch'])
    close(math.fsum(abs(h[:,4]-h0[:,4])),receipt['sourceReleaseL1'],'sourceReleaseL1')
    close(math.fsum(abs(fi-oi))/math.fsum(i),receipt['mantleL1RelativeInitial'],'mantleL1')
    close(max(err),receipt['maxIndividualMantleRelativeInitial'],'individualMantle')
    matched=(ft>=0)&(ot>=0);close(np.max(abs(ft[matched]-ot[matched]),initial=0),receipt['maxMatchedRootErrorSec'],'rootError')
    ck(int(np.sum(fn>0))==receipt['positive'] and int(np.sum((fn>0)&(fn*A[c]<1)))==receipt['subOne'])
    ck(int(np.sum(on>0))==receipt['oraclePositive'] and int(np.sum((on>0)&(on*A[c]<1)))==receipt['oracleSubOne'])
    close(h[895,3],receipt['targetActive'],'targetActive');close(h0[895,3],receipt['targetOracleActive'],'targetOracleActive')
    return h,h0,err
def main():
    start=time.monotonic();res=json.load(open(P/'results.json'));report=json.load(open(E.Q/'results.json'));bk=np.load(E.Q/'stage4-bank.npz');x=E.A226.load(4);_,a=E.V.old(3);prior=E.V.prior(a)
    ck(X.sha(E.Q/'results.json')==res['baselineSHA']);ck(X.sha(P/'eligibility.jsonl')==res['eligibilitySHA'])
    archived={(r['c'],r['l']):r for r in map(json.loads,(P/'eligibility.jsonl').read_text().splitlines())};ck(len(archived)==426)
    expected={(r['c'],r['l']):r for r in report['phaseStats']};records={(r['c'],r['l']):r for r in res['banks']}
    chosen,prev=X.select(list(archived.values()));ck(records.keys()==chosen.keys() and not records.keys()&prev)
    q232={(r['c'],r['l']):r for r in map(json.loads,(E.D/'Q-232/bank-results.jsonl').read_text().splitlines())}
    reasons=collections.Counter();plans=raws=eligiblePaths=eligibleBankChecks=0;sourceIds=[];sourceValues=[];reruns=[];guard=0;maxAllPathBound=0.;peak=0;missing=0
    for (c,l),ids,v in E.R.rows(report):
        raw=E.PA.raw_inputs(c,l,x,prior);s=raw[:,0].astype(int);i,n=raw[:,3:5].T;q=bk['q'][c,l];p=float(bk['p'][c,l])
        groups,I,N,st,row=X.plan(raw,q,p);r=archived[c,l];base=expected[c,l]['groups'];decision=X.gate(row,base)
        ck(row['planSHA']==r['planSHA'] and row['groups']==r['groups'] and decision==r['reason']);reasons[decision]+=1;plans+=len(groups);raws+=len(raw)
        # Reconstruct the gate independently from finite criteria, not relying on its ordering alone.
        eligible=(row['eta']is not None and row['eta']<=.005 and row['ambiguous']==0 and len(groups)<=E.R.B.MAX_GROUPS and row['maxBoundRelativeInitial']<=.01+1e-11 and base-len(groups)>=16 and (base-len(groups))/base>=.10)
        ck(eligible==(decision=='eligible'))
        if eligible:
            eta,lo,hi=check_eligible(raw,groups,st,row,q,p);eligiblePaths+=len(raw);eligibleBankChecks+=1
        if (c,l)not in records:continue
        z=records[c,l];ck(z['reason']==chosen[c,l] and z['decision']==decision)
        f=P/z['file'];ck(X.sha(f)==z['fileSHA']);npz=np.load(f);ref=npz['oracle'];cand=npz['chosen'];mapping=npz['mapping']
        ck(ref.shape==cand.shape==(len(raw),3) and X.hasharr(ref)==z['oracleSHA'] and X.hasharr(cand)==z['chosenSHA'] and X.hasharr(mapping)==z['mappingSHA'] and X.hasharr(raw)==z['rawSHA'])
        ck(np.all(mapping>=0)and np.all(mapping<len(ids)) and len(mapping)==len(raw))
        # Verify each mapping receipt from original raw membership and old source/phase bin.
        ck(np.array_equal(ids[mapping,2],s)and np.array_equal(ids[mapping,4],raw[:,2].astype(int)),len(raw))
        preI=np.bincount(mapping,weights=i,minlength=len(ids));preN=np.bincount(mapping,weights=n,minlength=len(ids));close(preI,v[:,0],'mappingMantle');close(preN,v[:,1],'mappingN')
        # Q232 archived phase receipt is exact and matches Q232 full streaming proof.
        base0=v[:,2:5];ck(z['baselineExactArchive'] and X.hasharr(base0)==z['baselineReceiptSHA']);proof=q232[c,l]
        ck(X.hasharr(ids,v[:,2],v[:,3])==proof['receiptSHA'] and X.hasharr(v[:,4])==proof['rootSHA'])
        baseline=np.column_stack((np.where(v[mapping,3]>0,v[mapping,2]*n/v[mapping,1],0.),np.where(v[mapping,3]>0,n,0.),v[mapping,4]))
        bh,rh,be=check_metric(raw,ref,baseline,c,l,z['baselineMetrics']);ch,_,err=check_metric(raw,ref,cand,c,l,z['chosenMetrics'])
        if eligible:
            ck(np.all((cand[:,1]>0)==(st==1)) and np.all((ref[:,1]>0)==(st==1)),len(raw))
            # Independently certify EVERY input, including singleton survivors.
            spec=i/n;act=0
            for g in groups:
                if st[g[0]]==0:ck(np.all(cand[g,0]==0)and np.all(ref[g,0]==0))
                else:
                    bound=(max(spec[g])-min(spec[g])+eta*max(spec[g]))/spec[g]
                    ck(np.all(bound<=.01+1e-8)and np.all(err[g]<=bound+1e-7),len(g));maxAllPathBound=max(maxAllPathBound,float(max(bound)));act+=len(g)
            ck(z['chosenMetrics']['sourceReleaseL1']==0 and z['chosenMetrics']['targetSupportMismatch']==0)
        else:
            ck(np.array_equal(cand,baseline),cand.size) # exact Q232 fallback on archive, expanded solely for comparison
        oldh=hist(ids[:,2],np.column_stack((v[:,:2],v[:,2:4],v[:,1]-v[:,3])))
        active=np.flatnonzero(rh[:,1]>0);sourceIds.append(np.column_stack((np.full(len(active),c),np.full(len(active),l),active)).astype(np.int32))
        sourceValues.append(np.column_stack((rh[active,:2],rh[active,2:],oldh[active,2:],ch[active,2:])))
        # Rerun one smallest selected eligible and one smallest selected fallback, exact solver parity.
        sampleE=min((q for q in records.values()if q['decision']=='eligible'),key=lambda q:q['raw'])
        sampleF=min((q for q in records.values()if q['decision']!='eligible'),key=lambda q:q['raw'])
        if (c,l)in [(sampleE['c'],sampleE['l']),(sampleF['c'],sampleF['l'])]:
            g0,I0,N0=E.R.phase_groups(ids,v);b=E.R.B.bank(E.M,E.K,q,p,I0,N0,50.);ck(np.array_equal(X.distribute(g0,I0,N0,b,v[:,0],v[:,1],"Q232"),base0),base0.size)
            reruns.append(dict(c=c,l=l,method='Q232 controlled exact',nfev=b['nfev']))
            if eligible:
                b=E.R.B.bank(E.M,E.K,q,p,I,N,50.);ck(np.array_equal(X.distribute(groups,I,N,b,i,n,"candidate"),cand),cand.size)
                reruns.append(dict(c=c,l=l,method='candidate exact replay',nfev=b['nfev']))
    ck(dict(reasons)==res['reasonCounts'] and raws==760436)
    ck(eligiblePaths==res['eligibleRawPaths'] and eligibleBankChecks==res['reasonCounts']['eligible'])
    # Adversarial gate mutations: candidate must reject unsafe conditions, no phase executed.
    good=next(r for r in archived.values()if r['reason']=='eligible');base=good['Q232groups']
    for changes,reason in [({'ambiguous':1},'ambiguous'),({'eta':None},'growing_or_nonmonotone'),({'eta':.006},'high_eta'),({'groups':E.R.B.MAX_GROUPS+1},'cap'),({'maxBoundRelativeInitial':.02},'bound'),({'groups':base},'no_saving')]:
        bad=dict(good,**changes);ck(X.gate(bad,base)==reason);guard+=1
    ids=np.concatenate(sourceIds);vals=np.concatenate(sourceValues);ck(vals.shape==(len(ids),11)and np.isfinite(vals).all())
    f=P/'source-histogram.npz';np.savez_compressed(f,ids=ids,values=vals);ck(f.stat().st_size<900000)
    out=dict(status='PASS',checks=count,maxErrors=dict(worst),eligibleBankCertificates=eligibleBankChecks,eligibleRawPaths=eligiblePaths,heldoutBanks=len(records),sourceRows=len(ids),sourceHistogramSHA=X.sha(f),sourceHistogramColumns=['initialI','initialN','rawFinalI','rawFinalN','rawRelease','Q232FinalI','Q232FinalN','Q232Release','adaptiveFinalI','adaptiveFinalN','adaptiveRelease'],maxSelectedAllPathBound=maxAllPathBound,adversarialGateRejections=guard,exactReruns=reruns,wall=time.monotonic()-start,peakRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    (P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(out,flush=True)
if __name__=='__main__':main()
