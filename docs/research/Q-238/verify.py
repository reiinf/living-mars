"""Independent audit of raw remap, interval certificate, sparse source ledger.
Candidate plan regenerated from immutable raw inputs; certificate checked independently
using 96-panel monotone envelopes, not trusting candidate 48-panel labels.
"""
import math,json,collections,resource,time
import numpy as np
from pathlib import Path
import experiment as E
P=Path(__file__).resolve().parent
M=E.M;A=E.A;CO=E.CO;R0=E.R0
checks=0;worst=collections.defaultdict(float)
def ck(ok,n=1):
    global checks
    assert bool(ok);checks+=n
def close(a,b,tag,tol=4e-11):
    a=np.asarray(a);b=np.asarray(b);z=float(np.max(abs(a-b)/np.maximum(np.maximum(abs(a),abs(b)),1e-250),initial=0));worst[tag]=max(worst[tag],z);ck(z<=tol,a.size)
def endpoints(q,p,initial):
    W=q[5];D=q[0]-W;H=q[4]-np.linalg.norm(q[1:4])**2/(2*q[0]);J=min(W,math.fsum(initial)*(1+1e-12))
    L=M.temp(H,D,W,0.);U=M.temp(H,D,W,J);Pmin=M.pv(p,D,W-J);Pmax=M.pv(p,D,W)
    al=2*M.SIGMA/(M.RHO*M.p.Rv*U);ah=2*M.SIGMA/(M.RHO*M.p.Rv*L)
    s=Pmax/M.psat(L)
    return L,U,Pmin,Pmax,al,ah,s
def interval(x,q,p,I,sub=96):
    L,U,pmin,pmax,al,ah,s=endpoints(q,p,I)
    ck(s<1 and ah/R0/(1-s)<1 and L<=U)
    rad=np.exp(np.log(R0)+np.log1p(x[:,None]/(CO*R0**3))*np.linspace(0,1,sub+1)/3.)
    # use exact endpoint mantle and stable log1p grid widths, independent of radii roundoff
    knots=CO*R0**3*np.expm1(np.log1p(x[:,None]/(CO*R0**3))*np.linspace(0,1,sub+1));dx=np.diff(knots,axis=1)
    cl=4*np.pi*rad**2/np.sqrt(2*np.pi*M.p.Rv*U);ch=4*np.pi*rad**2/np.sqrt(2*np.pi*M.p.Rv*L)
    dl=4*np.pi*rad*M.D0*(L/273.15)**1.5*M.PREF/p/(M.p.Rv*L);dh=4*np.pi*rad*M.D0*(U/273.15)**1.5*M.PREF/p/(M.p.Rv*U)
    f0=(M.psat(L)*np.exp(al/rad)-pmax)/(1/cl+1/dl);f1=(M.psat(U)*np.exp(ah/rad)-pmin)/(1/ch+1/dh)
    ck(np.all(f1>=f0) and np.all(f0>0),f0.size);ck(np.all(np.diff(f0,axis=1)>=-1e-12*f0[:,:-1]) and np.all(np.diff(f1,axis=1)>=-1e-12*f1[:,:-1]),dx.size)
    lo=(dx/f1[:,1:]).sum(axis=1)*(1-2e-12);hi=(dx/f0[:,:-1]).sum(axis=1)*(1+2e-12)
    return lo,hi
def rational_key(i,n):
    a,b=float(i).as_integer_ratio();c,d=float(n).as_integer_ratio()
    x=a*d;y=b*c;g=math.gcd(x,y);return x//g,y//g
def independent_snapshot(ids,v):
    # Rational equality of exact binary inputs, stricter than rounded I/N.
    b=collections.defaultdict(set);n=collections.defaultdict(list);m=collections.defaultdict(list);nn=0
    for (c,l,s,br,k),(ii,no,fi,fn,t) in zip(ids,v):
        if fn==0:continue
        key=(int(k),int(br) if s==895 else -1,rational_key(fi,fn))
        b[key].add(int(s));n[key,int(s)].append(fn);m[key,int(s)].append(fi);nn+=int(fn*A[c]<1)
    # Exact rational grouping is a formal representational option. Original tag sums are retained;
    # next carrier coefficients unavailable, no next phase support inference.
    I=math.fsum(math.fsum(x)for x in m.values());N=math.fsum(math.fsum(x)for x in n.values())
    close(I,math.fsum(v[:,2]),'snapshotRationalMantle');close(N,math.fsum(v[:,3]),'snapshotRationalN')
    return len(b),len(n),nn
def main():
    report=json.load(open(E.Q/'results.json'));res=json.load(open(P/'results.json'));bk=np.load(E.Q/'stage4-bank.npz')
    archived={(r['c'],r['l']):r for r in map(json.loads,(P/'banks.jsonl').read_text().splitlines())};ck(len(archived)==426)
    x=E.A226.load(4);_,a3=E.V.old(3);prior=E.V.prior(a3)
    # independent donor-based source receipt: all prior stage3 actual positive rows.
    ck(len(json.load(open(E.D/'Q-220/carrier.json'))['steps'])==4)
    sourceI=np.zeros(3840);sourceN=np.zeros(3840);oldI=np.zeros(3840);oldN=np.zeros(3840)
    releaseLo=np.zeros(3840);releaseHi=np.zeros(3840);oldRelease=np.zeros(3840);targetAmbiguous=0;worstAmbiguousBank=(0.,None)
    rational=tags=subone=0;merged=0;fullStrictBound=0.;uncertain=0.;rawPaths=0;histories=0;groups=0;actualTags=0;guards=0
    start=time.monotonic()
    for (c,l),ids,v in E.R.rows(report):
        raw=E.PA.raw_inputs(c,l,x,prior);s=raw[:,0].astype(int);b=raw[:,2].astype(int);i,n=raw[:,3:5].T;spec=i/n
        q=bk['q'][c,l];p=float(bk['p'][c,l]);plan,I,N,st,row=E.plan(raw,q,p);r=archived[c,l]
        for k in ('raw','groups','tagRecords','mergedExtinct','mergedSurviving','ambiguous','protected','planSHA'):ck(row[k]==r[k])
        rawPaths+=len(raw);histories+=len(ids);groups+=len(plan)
        # Compare actual source remap against published opening source totals, independent of history count.
        a=np.bincount(s,weights=i,minlength=3840);z=np.bincount(s,weights=n,minlength=3840)
        aa=np.bincount(ids[:,2],weights=v[:,0],minlength=3840);zz=np.bincount(ids[:,2],weights=v[:,1],minlength=3840)
        close(a,aa,'actualSourceI');close(z,zz,'actualSourceN')
        sourceI+=a*A[c];sourceN+=z*A[c];oldI+=aa*A[c];oldN+=zz*A[c]
        releaseLo+=np.bincount(s[st==0],weights=n[st==0],minlength=3840)*A[c]
        releaseHi+=np.bincount(s[st!=1],weights=n[st!=1],minlength=3840)*A[c]
        oldRelease+=np.bincount(ids[:,2],weights=v[:,1]-v[:,3],minlength=3840)*A[c]
        targetAmbiguous+=int(np.sum((s==895)&(st==-1)));bankAmb=float(math.fsum(n[st==-1])*A[c])
        if bankAmb>worstAmbiguousBank[0]:worstAmbiguousBank=(bankAmb,(c,l))
        # Independent tag per-origin balance from groups; no positive threshold.
        ai=collections.defaultdict(list);an=collections.defaultdict(list);membership=np.zeros(len(raw),np.int32)
        multi=[k for k,g in enumerate(plan)if len(g)>1];mergesInBank=0
        if multi:
            loX=np.array([min(spec[plan[j]])for j in multi]);hiX=np.array([max(spec[plan[j]])for j in multi])
            low,_=interval(loX,q,p,i);_,high=interval(hiX,q,p,i)
            boundMap={j:(lo,hi)for j,lo,hi in zip(multi,low,high)}
        else:boundMap={}
        # independently calculate eta with conservative floating slack.
        L,U,pmin,pmax,al,ah,smax=endpoints(q,p,i)
        eta=None
        if smax<1 and ah/R0/(1-smax)<1:
            Q0=M.psat(L);ratio=M.psat(U)*math.exp((ah-al)/R0)/Q0
            eta=math.sqrt(U/L)*(ratio*Q0-pmin)/(Q0-pmax)-1+3e-11
            if row['eta'] is not None:ck(abs(eta-row['eta'])<1e-8*max(1.,eta))
        for j,g in enumerate(plan):
            membership[g]+=1;close(math.fsum(i[g]),I[j],'groupMantle');close(math.fsum(n[g]),N[j],'groupN')
            ck(len(set(b[g]))==1 and np.all(i[g]>0)and np.all(n[g]>0),len(g))
            by=collections.defaultdict(list)
            for k in g:by[s[k]].append(k)
            for sd,h in by.items():
                si=math.fsum(i[h]);sn=math.fsum(n[h]);ck(si>0 and sn>0);ai[sd].append(si);an[sd].append(sn);actualTags+=1
            if len(g)>1:
                ck(np.all(s[g]!=895) and np.all(st[g]==st[g[0]]) and st[g[0]]>=0)
                lo,hi=boundMap[j];mergesInBank+=len(g)-1;merged+=len(g)-1
                ck(max(spec[g])<=min(spec[g])*1.05*(1+1e-13))
                if st[g[0]]==0:ck(hi<50-1e-7)
                else:
                    ck(lo>50+1e-7 and eta is not None);err=(max(spec[g])-min(spec[g])+eta*max(spec[g]))/min(spec[g]);ck(err<=.05+1e-8)
            # Absolute I difference for any two strict paths: ≤ own initial mantle;
            # contraction + eta gives tighter bound for singleton or merged robust survivors.
            if eta is not None:
                if st[g[0]]==0:bound=0.
                elif st[g[0]]==1:bound=min(float(sum(i[g])),N[j]*(max(spec[g])-min(spec[g])+eta*max(spec[g])))
                else:bound=float(sum(i[g]))
                fullStrictBound+=bound*A[c]
            else:uncertain+=sum(i[g])*A[c]
        ck(np.all(membership==1),len(raw));ck(mergesInBank==len(raw)-len(plan))
        for sd in ai:close(math.fsum(ai[sd]),a[sd],'tagOriginI');close(math.fsum(an[sd]),z[sd],'tagOriginN')
        rr,tt,ss=independent_snapshot(ids,v);rational+=rr;tags+=tt;subone+=ss
    ck(rawPaths==res['raw']==760436);ck(histories==res['Q226histories']);ck(groups==res['groups']);ck(actualTags==res['tags']);ck(merged==rawPaths-groups);ck(subone==452199);close(sourceI,oldI,'globalOriginMantle');close(sourceN,oldN,'globalOriginCount')
    # Deliberately too-small group cap is fail-closed, and original raw array remains unchanged.
    oldcap=E.BANKCAP;E.BANKCAP=1;sha0=E.R.hasharrays(raw.copy())
    try:
        try:E.plan(raw,q,p)
        except ValueError:guards+=1
        else:raise AssertionError('cap failed')
    finally:E.BANKCAP=oldcap
    ck(sha0==E.R.hasharrays(raw));ck(guards==1)
    # Scope: selected physics tests are independent DOP853 oracle in experiment; check evidentiary receipt.
    for z in res['selected']:
        if 'status'in z:continue
        ck(z['targetSupportMismatch']==0 and z['boundUtilizationMax']<=1.0001)
    outside=np.maximum(releaseLo-oldRelease,np.maximum(oldRelease-releaseHi,0.));amb=releaseHi-releaseLo
    ck(np.all(amb>=-2e-12*np.maximum(1.,sourceN)))
    rr=dict(status='PASS',robustRawReleaseLower=float(math.fsum(releaseLo)),robustRawReleaseUpper=float(math.fsum(releaseHi)),Q226ObservedRelease=float(math.fsum(oldRelease)),Q226SourceIntervalsOutsideRelativeTol=int(np.sum(outside>4e-11*np.maximum(sourceN,1e-250))),Q226SourceIntervalsOutsideMax=float(max(outside)),targetRawAmbiguousPaths=targetAmbiguous,targetRawReleaseInterval=[float(releaseLo[895]),float(releaseHi[895])],targetOldRelease=float(oldRelease[895]),dominantAmbiguousSource=int(np.argmax(amb)),worstAmbiguousBank=[worstAmbiguousBank[0],worstAmbiguousBank[1]],checks=checks,worst=dict(worst),rawPaths=rawPaths,plannedGroups=groups,sourceTagRecords=actualTags,merged=merged,exactRationalOutgoingPhysicalGroups=rational,exactRationalOutgoingSourceTags=tags,subOneOriginal=subone,strictAllInputAbsoluteInitialMantleBoundKg=fullStrictBound,nonmonotoneOrGrowingBankInitialMantleKg=uncertain,capTests=guards,wall=time.monotonic()-start,peakRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    (P/'verification.json').write_text(json.dumps(rr,indent=2,allow_nan=False)+'\n');print(rr,flush=True)
if __name__=='__main__':main()
