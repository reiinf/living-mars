"""Actual fourth frozen remap interval planning; no fifth carrier exists here."""
import os,sys,math,json,time,hashlib,collections,resource,importlib.util
from pathlib import Path
import numpy as np
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
P=Path(__file__).resolve().parent; D=P.parent; Q=D/'Q-226'
def loadmod(name,f):
    sp=importlib.util.spec_from_file_location(name,f);o=importlib.util.module_from_spec(sp);sys.modules[name]=o;sp.loader.exec_module(o);return o
A226=loadmod("q238_archive",Q/"archive.py")
sys.modules["archive"]=A226;sys.path.insert(0,str(Q))
PA=loadmod("q238_phaseaudit",Q/"phase_audit.py")
R=loadmod("q238_replay",D/"Q-232/replay.py")
V=PA.verify; M=A226.M;K=A226.K;A=A226.A;R0=A226.R0;CO=A226.CO
TOL=.05; ERR=.05; TARGET=895; BANKCAP=30000
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def env(q,p,I):
    W=float(q[5]);d=float(q[0]-W);H=float(q[4]-.5*np.dot(q[1:4],q[1:4])/q[0])
    # Round out the ice envelope so differing floating accumulation does not narrow it.
    ice=min(W,math.fsum(I)*(1+1e-12));T0=M.temp(H,d,W,0.);T1=M.temp(H,d,W,ice)
    s0=M.pv(p,d,W)/M.psat(T0);deriv=(2*M.SIGMA/(M.RHO*M.p.Rv*T0*R0)/(1-s0)) if s0<1 else None
    if deriv is None or deriv>=1 or T1<T0 or min(M.latent(T0),M.latent(T1))<=0:
        return None,(T0,T1,s0,deriv,None)
    a0=2*M.SIGMA/(M.RHO*M.p.Rv*T1);a1=2*M.SIGMA/(M.RHO*M.p.Rv*T0)
    ps=M.psat(T0);u=M.psat(T1)/ps*math.exp((a1-a0)/R0)
    pv0=M.pv(p,d,W-ice);pv1=M.pv(p,d,W)
    # Independent kinetic/diffusion extremes, upper ratio of evaporation envelopes.
    eta=(math.sqrt(T1/T0)*(u*ps-pv0)/(ps-pv1)-1)*(1+1e-12)+1e-12
    assert eta>=0 and math.isfinite(eta)
    return (T0,T1,p,d,W,ice),(T0,T1,s0,deriv,eta)
def classify(x,e):
    if e is None:return np.full(len(x),-1,np.int8),None,None
    lo,hi=V.life_bounds(x,*e)
    # Additional guard at cutoff; ambiguous never merged.
    s=np.where(hi<50-1e-7,0,np.where(lo>50+1e-7,1,-1)).astype(np.int8)
    return s,lo,hi
def plan(raw,q,p):
    if len(raw)>BANKCAP:raise ValueError("receiver cap")
    s=raw[:,0].astype(int);b=raw[:,2].astype(int);i,n=raw[:,3:5].T;x=i/n
    assert np.all(i>0) and np.all(n>0) and np.all(s%6==b)
    e,diag=env(q,p,i);state,lo,hi=classify(x,e);eta=diag[-1];out=[]
    # Robust extinction is terminal exact; robust survival with a conservative
    # cross-environment absolute specific-mantle error <= 5% of each initial mantle.
    # Grows/nonmonotone/ambiguous, and every protected source branch, stay singleton.
    for k in range(6):
        for st in (0,1):
            js=np.flatnonzero((b==k)&(s!=TARGET)&(state==st));js=js[np.argsort(x[js],kind='stable')]
            tol=TOL if st==0 else max(0.,min(TOL,(ERR-eta)/(1+eta))) if eta is not None else -1.
            if st==1 and (eta is None or eta>ERR):out.extend(np.array([j]) for j in js);continue
            u=0
            while u<len(js):
                v=int(np.searchsorted(x[js],x[js[u]]*(1+tol),side='right'));out.append(js[u:v]);u=v
    out.extend(np.array([j]) for j in np.flatnonzero((state==-1)|(s==TARGET)))
    assert np.array_equal(np.sort(np.concatenate(out)),np.arange(len(raw)))
    I=np.array([math.fsum(i[g]) for g in out]);N=np.array([math.fsum(n[g]) for g in out])
    tags=0; mergedExt=mergedSurv=0;maxBound=0.;unc=0.;summ=0.;tagI=collections.defaultdict(float);tagN=collections.defaultdict(float)
    digest=hashlib.sha256()
    for g,ii,nn in zip(out,I,N):
        tag=[]
        for seed in np.unique(s[g]):
            h=g[s[g]==seed];si=math.fsum(i[h]);sn=math.fsum(n[h]);assert si>0 and sn>0;tag.append((int(seed),si,sn));tagI[int(seed)]+=si;tagN[int(seed)]+=sn
        tags+=len(tag);digest.update(np.asarray([len(g),len(tag)],'<i4').tobytes()+np.asarray(g,'<i4').tobytes()+np.asarray(tag,'<f8').tobytes())
        if len(g)>1:
            assert len(set(b[g]))==1 and len(set(state[g]))==1 and np.all(s[g]!=TARGET)
            xmin=min(x[g]);xmax=max(x[g]);assert xmin<=ii/nn*(1+1e-14) and ii/nn<=xmax*(1+1e-14)
            if state[g[0]]==0:
                assert max(hi[g])<50-1e-7;mergedExt+=len(g)-1
            else:
                assert min(lo[g])>50+1e-7;mergedSurv+=len(g)-1
                bound=(xmax-xmin+eta*xmax)/xmin;assert bound<=ERR+1e-11
                maxBound=max(maxBound,bound);unc+=nn*(xmax-xmin+eta*xmax)
        summ+=ii
    srcI=np.bincount(s,weights=i,minlength=3840);srcN=np.bincount(s,weights=n,minlength=3840)
    assert max(abs(tagI[k]-srcI[k])/srcI[k] for k in tagI)<3e-12
    assert max(abs(tagN[k]-srcN[k])/srcN[k] for k in tagN)<3e-12
    return out,I,N,state,dict(raw=len(i),groups=len(I),tagRecords=tags,mergedExtinct=mergedExt,mergedSurviving=mergedSurv,ambiguous=int(np.sum(state==-1)),protected=int(np.sum(s==TARGET)),maxBoundRelativeInitial=maxBound,mergedSurvivorMassUncertainty=unc,initialMantle=math.fsum(i),initialN=math.fsum(n),Tmin=diag[0],Tmax=diag[1],Smax=diag[2],derivative=diag[3],eta=eta,planSHA=digest.hexdigest())
def snapshot(ids,v):
    # No next carrier: exact snapshot representation only. The interval
    # option preserves tag I/N and stores range, but is NOT a phase timestep.
    area=A[ids[0,0]];mask=v[:,3]>0;ids=ids[mask];v=v[mask];s=ids[:,2];b=ids[:,4];i=v[:,2];n=v[:,3];x=i/n
    result={}
    for tol in (0.,16*np.finfo(float).eps,.002,.05):
        groups=0;tags=0;maxspan=0.;errI=0.;errN=0.;sha1=hashlib.sha256();nsub=0
        parts=[np.flatnonzero((b==k)&(s!=TARGET)) for k in range(6)]
        for js in parts:
            js=js[np.argsort(x[js],kind='stable')];u=0
            while u<len(js):
                w=int(np.searchsorted(x[js],x[js[u]]*(1+tol),side='right'));g=js[u:w];u=w;groups+=1
                maxspan=max(maxspan,float(max(x[g])/min(x[g])-1));entries=[]
                for sd in np.unique(s[g]):
                    h=g[s[g]==sd];a=math.fsum(i[h]);c=math.fsum(n[h]);entries.append((int(sd),a,c,len(h)));nsub+=int(np.sum(n[h]*area<1))
                tags+=len(entries);sha1.update(np.asarray([min(x[g]),max(x[g]),len(g)],'<f8').tobytes()+np.asarray(entries,'<f8').tobytes())
                errI+=math.fsum(t[1] for t in entries);errN+=math.fsum(t[2] for t in entries)
        for j in np.flatnonzero(s==TARGET):
            groups+=1;tags+=1;errI+=i[j];errN+=n[j];nsub+=int(n[j]*area<1);sha1.update(np.asarray([int(s[j]),i[j],n[j],1],'<f8').tobytes())
        assert nsub==np.count_nonzero(n*area<1)
        if len(i):
            assert abs(errI-math.fsum(i))/math.fsum(i)<3e-12 and abs(errN-math.fsum(n))/math.fsum(n)<3e-12
        result[str(tol)]=dict(groups=groups,tagRecords=tags,maxRatioSpan=maxspan,subOneOriginal=nsub,sha=sha1.hexdigest())
    return dict(positive=len(i),snapshot=result)
def selected(c,l,raw,groups,I,N,state,q,p,diag,v,ids):
    start=time.monotonic();i,n=raw[:,3:5].T;s=raw[:,0].astype(int);x=i/n
    # Independent DOP853 raw oracle (no history or phase grouping).
    out=R.B.bank(M,K,q,p,I,N,50.)
    oracle=PA.Old.bank(M,K,q,p,i,n,50.,'DOP853',rtol=3e-10,atol=2e-12)
    fi=np.empty_like(i);fn=np.empty_like(n);tm=np.empty_like(n)
    for j,g in enumerate(groups):
        fi[g]=out['I'][j]*(n[g]/N[j]);fn[g]=n[g] if out['N'][j]>0 else 0.;tm[g]=out['times'][j]
    robust=(state>=0);expected=(state==1)
    assert np.all((oracle['N'][robust]>0)==expected[robust]) and np.all((fn[robust]>0)==expected[robust])
    errors=abs(fi-oracle['I'])/i;mask=(fn>0)!=(oracle['N']>0);originRaw=np.bincount(s,weights=oracle['release'],minlength=3840);originCand=np.bincount(s,weights=n-fn,minlength=3840)
    bounded=0;maxratio=0.
    for g in groups:
        if len(g)>1:
            if state[g[0]]==0:assert np.all(fi[g]==0) and np.all(oracle['I'][g]==0)
            else:
                eta=diag['eta'];bound=(max(x[g])-min(x[g])+eta*max(x[g]))/x[g];assert np.all(errors[g]<=bound+1e-7)
                bounded+=len(g);maxratio=max(maxratio,float(max(errors[g]/bound)))
    # Candidate is NOT accepted as all-bank replay, even when selected matches.
    t=s==TARGET;return dict(c=c,l=l,raw=len(i),groups=len(groups),oracleNfev=oracle['nfev'],candidateNfev=out['nfev'],runtime=time.monotonic()-start,supportMismatch=int(mask.sum()),mismatchedN=float(math.fsum(n[mask])),sourceReleaseL1=float(math.fsum(abs(originRaw-originCand))),sourceReleaseL1Relative=float(math.fsum(abs(originRaw-originCand))/max(math.fsum(originRaw),math.fsum(originCand),1e-250)),originalQ226Release=float(math.fsum(v[:,1]-v[:,3])),rawRelease=float(math.fsum(originRaw)),candidateRelease=float(math.fsum(originCand)),mantleL1RelativeInitial=float(math.fsum(abs(fi-oracle['I']))/math.fsum(i)),maxMantleRelativeInitial=float(max(errors)),targetSupportMismatch=int(mask[t].sum()),targetRawRelease=float(originRaw[TARGET]),targetCandidateRelease=float(originCand[TARGET]),targetRawActive=float(math.fsum(oracle['N'][t])),targetCandidateActive=float(math.fsum(fn[t])),boundedMergedSurvivors=bounded,boundUtilizationMax=maxratio,workerPeakRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
def main():
    report=json.load(open(Q/'results.json'));bk=np.load(Q/'stage4-bank.npz');x=A226.load(4);_,a3=V.old(3);prior=V.prior(a3)
    assert sha(Q/'stage4-bank.npz')==report['bankSHA'];assert len(json.load(open(D/'Q-220/carrier.json'))['steps'])==4
    stats=[];checks=[];start=time.monotonic();pick={(74,1),(240,0),(85,0)}
    for (c,l),ids,v in R.rows(report):
        raw=PA.raw_inputs(c,l,x,prior);a,I,N,state,row=plan(raw,bk['q'][c,l],float(bk['p'][c,l]))
        row.update(c=c,l=l,Q226histories=len(ids),Q226phaseGroups=next(y['groups'] for y in report['phaseStats'] if (y['c'],y['l'])==(c,l)),**snapshot(ids,v))
        if (c,l) in pick:
            if len(a)<=R.B.MAX_GROUPS:
                with ProcessPoolExecutor(max_workers=1,mp_context=mp.get_context('fork')) as pool:
                    ck=pool.submit(selected,c,l,raw,a,I,N,state,bk['q'][c,l],float(bk['p'][c,l]),row,v,ids).result(timeout=240)
                checks.append(ck);print('selected',ck,flush=True)
            else:checks.append(dict(c=c,l=l,status='rejected group cap',groups=len(a)))
        stats.append(row)
        if len(stats)%40==0:print('banks',len(stats),'wall',round(time.monotonic()-start,1),flush=True)
    assert len(stats)==426 and sum(z['raw']for z in stats)==760436
    results=dict(status='planned fourth frozen only; no next carrier',sourceSHA=sha(Q/'results.json'),carrierSHA=x['sourceSHA'],bankSHA=report['bankSHA'],banks=len(stats),wall=time.monotonic()-start,peakRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,raw=sum(z['raw']for z in stats),groups=sum(z['groups']for z in stats),tags=sum(z['tagRecords']for z in stats),Q226histories=sum(z['Q226histories']for z in stats),Q226phaseGroups=sum(z['Q226phaseGroups']for z in stats),mergedExtinct=sum(z['mergedExtinct']for z in stats),mergedSurviving=sum(z['mergedSurviving']for z in stats),ambiguous=sum(z['ambiguous']for z in stats),maxBankGroups=max(z['groups']for z in stats),overCapBanks=sum(z['groups']>R.B.MAX_GROUPS for z in stats),maxRelativeInitialBound=max(z['maxBoundRelativeInitial']for z in stats),weightedMergedSurvivorUncertaintyKg=math.fsum(z['mergedSurvivorMassUncertainty']*A[z['c']]for z in stats),positive=sum(z['positive']for z in stats),snapshot={k:{'groups':sum(z['snapshot'][k]['groups']for z in stats),'tags':sum(z['snapshot'][k]['tagRecords']for z in stats),'subOneOriginal':sum(z['snapshot'][k]['subOneOriginal']for z in stats)} for k in stats[0]['snapshot']},selected=checks)
    (P/'banks.jsonl').write_text(''.join(json.dumps(z,separators=(',',':'),allow_nan=False)+'\n'for z in stats));(P/'results.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n');print(results,flush=True)
if __name__=='__main__':main()
