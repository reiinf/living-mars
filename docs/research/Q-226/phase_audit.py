"""Actual fourth bank threshold/compression and component-dense root checks."""
from pathlib import Path
import math,json,sys,time,importlib.util
import numpy as np
from archive import *
P=Path(__file__).resolve().parent
verify=loadmod("q226_verify",P/"verify.py")
Old=loadmod('q226_old_fast',D/'Q-212/phase_fast.py')
New=loadmod('q226_new_fast',P/'phase.py')
def groups(ids,vals):
    s,br,k=ids[:,2:].T;i,n=vals[:,:2].T;x=i/n;out=[]
    for kk in range(6):
        js=np.flatnonzero((k==kk)&(s!=895));js=js[np.argsort(x[js])]
        while len(js):
            u=np.searchsorted(x[js],x[js[0]]*1.002,side='right');out.append(js[:u]);js=js[u:]
    out += [np.array([j]) for j in np.flatnonzero(s==895)]
    I=np.array([math.fsum(i[g]) for g in out]);N=np.array([math.fsum(n[g])for g in out])
    return out,I,N
def raw_inputs(c,l,x,pr):
    out=[]
    for d,w in verify.donors(x,l,c).items():
        a,b=x['mixMass'][d]/x['q0'][d,:,0];ff=x['fallFrac'][d];gf=x['groundFrac'][d]
        v=(a*(1-ff),(1-b)*(1-ff)) if l==1 else ((1-a+a*ff)*(1-gf),(b+(1-b)*ff)*(1-gf))
        for ll in (0,1):
            for (s,br,k),(i,n) in pr.get((d,ll),{}).items():
                f=w*v[ll][k]
                if f>0:out.append((s,br,k,i*f,n*f))
    a=np.asarray(out,float);assert len(a)>0 and np.all(a[:,3:]>0)
    return a
def actual_raw(c,l,x,pr,ids,v,q,pp):
    raw=raw_inputs(c,l,x,pr);s=raw[:,0].astype(int);i,n=raw[:,3:5].T
    for a,b in [(math.fsum(i),math.fsum(v[:,0])),(math.fsum(n),math.fsum(v[:,1]))]:assert abs(a-b)<3e-12*max(abs(a),abs(b))
    cpu=time.process_time();sol=Old.bank(M,K,q,pp,i,n,50.,'DOP853',rtol=3e-10,atol=2e-12);cpu=time.process_time()-cpu
    ra=np.bincount(s,weights=sol['release'],minlength=3840);rb=np.bincount(ids[:,2],weights=v[:,1]-v[:,3],minlength=3840)
    diff=float(math.fsum(ra-rb));l1=float(math.fsum(abs(ra-rb)));tar=s==895
    return dict(rawPaths=len(raw),CPU=cpu,release=float(math.fsum(ra)),candidateRelease=float(math.fsum(rb)),releaseDelta=diff,releaseOriginL1=l1,releaseOriginL1Relative=l1/max(math.fsum(ra),math.fsum(rb),1e-250),targetRawRelease=float(ra[895]),targetCandidateRelease=float(rb[895]),targetRelativeError=abs(ra[895]-rb[895])/max(ra[895],rb[895],1e-250),targetRawActive=float(math.fsum(sol['N'][tar])),targetCandidateActive=float(math.fsum(v[ids[:,2]==895,3])),fullRawMantle=float(math.fsum(sol['I'])),candidateMantle=float(math.fsum(v[:,2])))
def main():
    report=json.load(open(P/'results.json'));bounds=json.load(open(P/'threshold-bounds.json'));bk=np.load(P/'stage4-bank.npz')
    top=np.unravel_index((bk['releaseMap']*A[:,None]).argmax(),(nc,2));amb=sorted([b for b in bounds if b['monotoneDerivativeBound'] is not None and b['monotoneDerivativeBound']<1.] or bounds,key=lambda b:b['ambiguousFiniteBankN']*A[b['c']],reverse=True)
    by={(r['c'],r['l']):r for r in report['phaseStats']}
    growing=sorted([r for r in report['phaseStats']if r['Smax']>=1],key=lambda r:r['packets'])
    # Protected target, maximum actual released bank, highest unresolved phase-group threshold count,
    # one growing bank with many histories; no pretending this covers all banks.
    pick=list(dict.fromkeys([(74,1),tuple(top),(amb[0]['c'],amb[0]['l'])]+([(growing[0]['c'],growing[0]['l'])]if growing else [])))
    # Optional quick root-only comparison on a moderate actual bank for reproducibility.
    if '--quick' in sys.argv:pick=[min(pick,key=lambda k:by[k]['packets'])]
    out=[];x=load(4);_,a3=verify.old(3);pr=verify.prior(a3)
    rawPick={(74,1),(amb[0]['c'],amb[0]['l'])}
    if '--quick' in sys.argv:rawPick=set(pick)
    for (c,l),ids,v in verify.stage_rows(report):
        if (c,l) not in pick:continue
        g,I,N=groups(ids,v);q=bk['q'][c,l];pp=bk['p'][c,l];i,n,fi,fn,t=v.T
        cpu=time.process_time();nsol=New.bank(M,K,q,pp,I,N,50.);newCPU=time.process_time()-cpu
        cpu=time.process_time();osol=Old.bank(M,K,q,pp,I,N,50.);oldCPU=time.process_time()-cpu
        assert np.array_equal(nsol['N'],osol['N'])
        er=float(np.max(abs(nsol['I']-osol['I'])/I));tr=float(np.max(abs(nsol['times']-osol['times'])))
        assert er<3e-8 and tr<3e-5
        fi1=np.empty_like(i);fn1=np.empty_like(n);tm=np.empty_like(n)
        for j,h in enumerate(g):
            if len(h)==1:fi1[h]=nsol['I'][j];fn1[h]=nsol['N'][j]
            else:fi1[h]=nsol['I'][j]*n[h]/N[j];fn1[h]=n[h] if nsol['N'][j]>0 else 0
            tm[h]=nsol['times'][j]
        assert np.array_equal(fn1,fn);assert np.array_equal(fi1,fi);assert np.array_equal(tm,t)
        row=dict(c=int(c),l=int(l),groups=len(i),compressed=len(I),newCPU=newCPU,oldCPU=oldCPU,componentRootError=tr,componentMantleError=er,exactReplay=True)
        if (c,l) in rawPick:
            cached=P/'target-raw-control.json'
            if (c,l)==(74,1) and cached.exists():
                raw=json.load(open(cached));hs=hashlib.sha256(ids.tobytes()+v.tobytes()+q.tobytes()+np.asarray(pp).tobytes()).hexdigest();assert raw['bankSHA']==hs;row['rawNoHistoryMerge']=raw
            else:row['rawNoHistoryMerge']=actual_raw(c,l,x,pr,ids,v,q,pp)
        else:
            # actual no temporary grouping, independent DOP853. Retain all positive packets.
            cpu=time.process_time();full=Old.bank(M,K,q,pp,i,n,50.,'DOP853',rtol=3e-10,atol=2e-12);fullCPU=time.process_time()-cpu
            support=(full['N']>0)==(fn>0);mismatch=~support;matched=(full['times']>=0)&(t>=0);root=float(np.max(abs(full['times'][matched]-t[matched]),initial=0));mass=float(np.max(abs(full['I']-fi)/i));l1=float(np.sum(abs(full['I']-fi))/np.sum(i));count=float(math.fsum(n[mismatch]));tar=ids[:,2]==895
            row.update(fullCPU=fullCPU,uncompressedSupportDifferences=int(mismatch.sum()),uncompressedReleasedDifference=float(math.fsum(full['release'])-math.fsum(n-fn)),uncompressedAmbiguousCount=count,uncompressedMaxRootError=root,uncompressedMantleMaxRelativeInitial=mass,uncompressedMantleL1RelativeInitial=l1,targetSupportExact=bool(np.all(support[tar])),targetReleased=float(math.fsum((n-fn)[tar])),targetFullReleased=float(math.fsum(full['release'][tar])))
        out.append(row);print(row,flush=True)
    result=dict(banks=out,fullScope='selected actual fourth banks; history grouping before remap not compared here',allBanksBoundScope='finite W/H/P and raw initial paths from actual Q220 stage3; fixed carrier coefficients, not coupled weather',phaseGroupsBounded=sum(b['groups']for b in bounds),safeSameEnvironment=sum(b['safeSameEnvironment']for b in bounds),ambiguousSameEnvironment=sum(b['ambiguous']for b in bounds),ambiguousWeightedCount=math.fsum(b['ambiguousN']*A[b['c']] for b in bounds),robustFiniteBankGroups=sum(b['robustFiniteBankGroups']for b in bounds),ambiguousFiniteBankGroups=sum(b['ambiguousFiniteBankGroups']for b in bounds),ambiguousFiniteBankWeightedCount=math.fsum(b['ambiguousFiniteBankN']*A[b['c']]for b in bounds),targetTotalPaths=sum(b['targetGroups']for b in bounds),targetRobustPaths=sum(b['targetRobustGroups']for b in bounds),targetAmbiguousWeightedCount=math.fsum(b['targetAmbiguousN']*A[b['c']]for b in bounds))
    (P/('phase-quick.json' if '--quick' in sys.argv else 'phase-audit.json')).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
