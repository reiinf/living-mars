"""Independent actual input/receipt/threshold/ledger audit of Q232.
Reconstruct original fourth routes from Q220 carrier rather than trust phase proof.
"""
from pathlib import Path
import math,json,hashlib,collections,sys,importlib.util
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent;Q=D/'Q-226';Q220=D/'Q-220'
sp=importlib.util.spec_from_file_location('q232_independent_archive',Q/'archive.py');B=importlib.util.module_from_spec(sp);sys.modules[sp.name]=B;sp.loader.exec_module(B)
A=B.A;m=B.m;R0=B.R0;CO=B.CO;M=B.M;nc=B.nc
checks=0;worst=collections.defaultdict(float)
def ck(v,n=1):
    global checks
    assert bool(v);checks+=n
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def digest(xs):
    h=hashlib.sha256()
    for x in xs:
        a=np.ascontiguousarray(x);h.update(str(a.shape).encode());h.update(b'\x00');h.update(a.dtype.str.encode());h.update(b'\x00');h.update(a.tobytes())
    return h.hexdigest()
def close(a,b,tag,tol=4e-11,scale=1e-250):
    err=abs(a-b)/max(abs(a),abs(b),scale);worst[tag]=max(worst[tag],float(err));ck(err<=tol)
def readQ226(source):
    current=None;ids=[];vals=[];offset=0
    for meta in source['files']:
        p=Q/meta['file'];ck(sha(p)==meta['sha']);a=np.load(p)
        if 'ids'in a:x,y=a['ids'],a['vals']
        else:
            bb=a['bank'].astype(np.int32);s=a['seed'].astype(np.int32);n=a['N0'];tt=a['event'];x=np.column_stack((bb//2,bb%2,s,np.arange(offset,offset+len(bb),dtype=np.int32),s%6));y=np.column_stack((a['I0'],n,a['I1'],np.where(tt<0.,n,0.),tt))
        ck(x.shape==y.shape and len(x)==meta['rows']);ck(np.array_equal(x[:,3],np.arange(offset,offset+len(x))),len(x));offset+=len(x)
        for ii in range(len(x)):
            k=tuple(map(int,x[ii,:2]))
            if current is not None and k!=current:
                yield current,np.array(ids,dtype=np.int32),np.array(vals,float);ids=[];vals=[]
            current=k;ids.append(x[ii]);vals.append(y[ii])
    if ids:yield current,np.array(ids,dtype=np.int32),np.array(vals,float)
    ck(offset==source['groups'])
def previous():
    j=json.load(open(Q220/'fine.json'))[-1];a=np.concatenate([np.load(Q220/f)['rows']for f in j['files']]);pr=collections.defaultdict(dict)
    for c,l,s,br,k,i,n,fi,fn,t in a:
        if fn>0:pr[int(c),int(l)][int(s),int(br),int(k)]=(fi,fn)
    return j,pr
def donors(x,l,c):
    ff=x['faceF'][:,l];dn=np.where(ff>=0,m.l,m.r);rc=np.where(ff>=0,m.r,m.l);co=x['dt']*abs(ff)/x['localQ'][dn,l,0]
    inc={c:1.-float(co[dn==c].sum())/A[c]}
    for e in np.flatnonzero(rc==c):
        d=int(dn[e]);inc[d]=inc.get(d,0.)+float(co[e]/A[c])
    return inc
def recipient(c,l,x,pr):
    b=collections.defaultdict(list);raw=0
    for d,w in donors(x,l,c).items():
        a,bb=x['mixMass'][d]/x['q0'][d,:,0];ff=x['fallFrac'][d];gf=x['groundFrac'][d]
        v=(a*(1-ff),(1-bb)*(1-ff)) if l==1 else ((1-a+a*ff)*(1-gf),(bb+(1-bb)*ff)*(1-gf))
        for ll in (0,1):
            for (s,br,k),(i,n) in pr.get((d,ll),{}).items():
                f=w*v[ll][k]
                if f==0:continue
                ck(f>0);raw+=1;b[s,k,br if s==895 else -1].append((i*f,n*f))
    out=collections.defaultdict(list);rawspan=0.
    for (s,k,br),a in b.items():
        a.sort(key=lambda t:t[0]/t[1]);start=0
        while start<len(a):
            ratio=a[start][0]/a[start][1];j=start+1
            while j<len(a) and a[j][0]/a[j][1]<=1.002*ratio:j+=1
            gg=a[start:j];i,n=map(math.fsum,zip(*gg));out[s,k].append((i,n));rawspan=max(rawspan,gg[-1][0]/gg[-1][1]/ratio-1.);start=j
    return out,raw,rawspan
def independent_phase_groups(ids,v):
    # Equivalent count of transient variables, not same grouping implementation.
    s,br,k=ids[:,2:].T;i,n=v[:,:2].T;x=i/n;count=0
    for kk in range(6):
        r=sorted(x[(k==kk)&(s!=895)].tolist());anchor=None
        for z in r:
            if anchor is None or z>anchor*1.002:count+=1;anchor=z
    return count+int(np.count_nonzero(s==895))
def ground(x,pr):
    gi=np.zeros((nc,6));gn=gi.copy();fi=gi.copy();ori=np.zeros(3840)
    for (c,l),ps in pr.items():
        a,b=x['mixMass'][c]/x['q0'][c,:,0];ff=x['fallFrac'][c];gf=x['groundFrac'][c]
        for (s,br,k),(i,n) in ps.items():
            up=a if l==0 else 1-b;f=up*ff[k];g=(1-up+f)*gf[k];fi[c,k]+=i*f;gi[c,k]+=i*g;gn[c,k]+=n*g;ori[s]+=n*g*A[c]
    return gi,gn,fi,ori
def lifetime_target(c,l,ids,v,q,p):
    """Independent conservative outer envelope for protected starting histories.
    Same finite W/H, no weather assumptions; ambiguous near roots reported."""
    ix=np.flatnonzero(ids[:,2]==895)
    if len(ix)==0:return 0,[]
    W=float(q[5]);d=float(q[0]-W);H=float(q[4]-.5*np.dot(q[1:4],q[1:4])/q[0]);ice=float(v[:,0].sum())
    Tmin=M.temp(H,d,W,0.);Tmax=M.temp(H,d,W,ice);Smax=M.pv(p,d,W)/M.psat(Tmin);aval=2*M.SIGMA/(M.RHO*M.p.Rv*Tmin*R0)
    ok=Smax<1 and aval/(1-Smax)<1.;safe=0;amb=[]
    for j in ix:
        i,n,fi,fn,t=v[j];x=i/n;lo=hi=None
        if ok:
            # independent 48 logarithmic radius-cube intervals matching
            # monotone outer Riemann principle, scalar formulas via endpoints.
            z=math.log1p(x/(CO*R0**3));rad=R0*np.exp(np.linspace(0,z,49)/3)
            mass=CO*R0**3*np.expm1(np.linspace(0,z,49));dx=np.diff(mass)
            pmin=M.pv(p,d,W-ice);pmax=M.pv(p,d,W);amin=2*M.SIGMA/(M.RHO*M.p.Rv*Tmax);amax=2*M.SIGMA/(M.RHO*M.p.Rv*Tmin)
            def G(r,Tk,Td):
                kinetic=4*math.pi*r*r/math.sqrt(2*math.pi*M.p.Rv*Tk);dd=M.D0*(Td/273.15)**1.5*M.PREF/p;diff=4*math.pi*r*dd/(M.p.Rv*Td);return 1/(1/kinetic+1/diff)
            flo=G(rad,Tmax,Tmin)*(M.psat(Tmin)*np.exp(amin/rad)-pmax)
            fhi=G(rad,Tmin,Tmax)*(M.psat(Tmax)*np.exp(amax/rad)-pmin)
            ck(np.all(flo>0) and np.all(fhi>=flo) and np.all(dx>=0))
            lo=float(math.fsum(dx/fhi[1:])*(1-2e-12));hi=float(math.fsum(dx/flo[:-1])*(1+2e-12));ck(0<=lo<=hi)
            ck(not(fn==0 and lo>50.00000001) and not(fn>0 and hi<49.99999999))
            if (fn==0 and hi<50) or (fn>0 and lo>50):safe+=1;continue
        amb.append(dict(cell=int(c),layer=int(l),branch=int(ids[j,3]),seed=895,initialMantle=float(i),initialCount=float(n),finalMantle=float(fi),finalCount=float(fn),root=float(t),lifetimeLowerSec=lo,lifetimeUpperSec=hi,weightedCount=float(n*A[c])))
    return safe,amb
def main():
    report=json.load(open(P/'results.json'));source=json.load(open(Q/'results.json'));ck(report['status']=='complete' and report['acceptedTime']==24600.);ck(sha(Q/'results.json')==report['sourceSHA']);ck(sha(Q/'stage4-bank.npz')==source['bankSHA']==report['sourceBankSHA']);ck(report['sourceArchiveFiles']==[dict(file=f['file'],sha=f['sha'],rows=f['rows'])for f in source['files']])
    ck(sha(P/'bank-results.jsonl')==report['proofSHA']);proof=[json.loads(s)for s in (P/'bank-results.jsonl').read_text().splitlines()];pro={(r['c'],r['l']):r for r in proof};expected={(r['c'],r['l']):r for r in source['phaseStats']};ck(len(pro)==len(proof)==len(expected)==426)
    bk=np.load(Q/'stage4-bank.npz');x=B.load(4);j,pr=previous();prev=np.load(Q220/j['bank'])
    deltaMap={}
    for f in report['rootDeltaFiles']:
        p=P/f['file'];ck(sha(p)==f['sha']);a=np.load(p)['rows'];ck(len(a)==f['rows'])
        for br,old,new in a:
            ck(int(br) not in deltaMap and old!=new and ((old>=0)==(new>=0)) and abs(old-new)<3e-5);deltaMap[int(br)]=(old,new)
    ck(len(deltaMap)==report['rootDifferences']);nDelta=0;maxRoot=0.;active=np.zeros(3840);stage=np.zeros(3840);preI=np.zeros((nc,2,6));preN=preI.copy();postI=preI.copy();postN=preI.copy();relmap=np.zeros((nc,2));rawPaths=0;groups=0;positive=0;trace=0;strict=0;phasecount=0;alltarget=0;robust=0;amb=[];seen=set();nfev=0;actualRootExactBanks=0
    bjson=json.load(open(Q/'threshold-bounds.json'));bound={(r['c'],r['l']):r for r in bjson}
    for key,ids,v in readQ226(source):
        c,l=key;seen.add(key);r=pro[key];ex=expected[key];i,n,fi,fn,t=v.T;s,br,k=ids[:,2:].T;groups+=len(ids);phasecount+=independent_phase_groups(ids,v)
        ck(np.all(i>0) and np.all(n>0) and np.all(fi>=0) and np.all(fn>=0),len(i));ck(np.all((fi>0)==(fn>0)),len(i));ck(np.all((fn==n)|(fn==0)),len(i));ck(np.all((t>=0)==(fn==0)),len(i));ck(np.all(t<=50.),len(i))
        # Verify exact actual recipient bank with independent donor fractions.
        exp,raw,span=recipient(c,l,x,pr);rawPaths+=raw;ck(span<=.002000001);obs=collections.defaultdict(list)
        for aa,bb,ii,nn in zip(s,k,i,n):obs[aa,bb].append((ii,nn))
        ck(obs.keys()==exp.keys())
        for key2,aa in obs.items():
            bb=exp[key2];ck(len(aa)==len(bb))
            for (ii,nn),(jj,mm) in zip(sorted(aa,key=lambda z:z[0]/z[1]),sorted(bb,key=lambda z:z[0]/z[1])):
                close(ii,jj,'receiver I');close(nn,mm,'receiver N')
        q=bk['q'][c,l];p=float(bk['p'][c,l])
        ck(r['inputSHA']==digest((ids,i,n,q,np.asarray(p))));ck(r['sourceReceiptSHA']==digest((ids,fi,fn))==r['receiptSHA'])
        ck(r['sourceRootSHA']==digest((t,)));nt=t.copy();bankDelta=0
        for jj,bx in enumerate(br):
            if int(bx)in deltaMap:
                old,new=deltaMap.pop(int(bx));ck(t[jj]==old);nt[jj]=new;bankDelta+=1;maxRoot=max(maxRoot,abs(new-old))
        nDelta+=bankDelta;ck(bankDelta==r['rootDifferences']);ck(r['rootSHA']==digest((nt,)));ck(np.all((nt>=0)==(fn==0)))
        actualRootExactBanks+=int(bankDelta==0);ck(r['maxRootErrorSec']==float(np.max(abs(nt-t),initial=0)))
        pc=int(np.count_nonzero(fn>0));tr=int(np.count_nonzero((fn>0)&(fn*A[c]<1)));positive+=pc;trace+=tr
        ck(r['packets']==len(ids)==ex['packets']);ck(r['groups']==independent_phase_groups(ids,v)==ex['groups']);ck(r['positive']==pc and r['trace']==tr and r['events']==len(ids)-pc==ex['events']);ck(r['status']=='pass');ck(r['nfev']==ex['nfev']<=report['evalCap']);nfev+=r['nfev']
        ck(r['peakRSSKiB']<=report['workerRSSCapKiB'])
        if ex['Smax']<1:
            strict+=1;ck(r['strict'] and r['retainedDenseHistories']==0 and 0<r['acceptedSteps']<=report['stepCap'])
        else:ck(not r['strict'] and r['acceptedSteps'] is None and r['events']==0 and r['nfev']<=239)
        for s1,k1,ii,nn,ff,ffn in zip(s,k,i,n,fi,fn):
            preI[c,l,k1]+=ii;preN[c,l,k1]+=nn;postI[c,l,k1]+=ff;postN[c,l,k1]+=ffn;active[s1]+=ffn*A[c];stage[s1]+=(nn-ffn)*A[c];relmap[c,l]+=nn-ffn
        alltarget+=int(np.count_nonzero(s==895));r0,a0=lifetime_target(c,l,ids,v,q,p);robust+=r0;amb.extend(a0)
        ck(r0==bound[c,l]['targetRobustGroups'] and len(a0)==bound[c,l]['targetGroups']-r0)
    ck(seen==set(pro)==set(expected) and not deltaMap);ck(rawPaths==760436 and groups==source['groups']==report['packets'] and phasecount==report['phaseGroups']==source['phaseGroups']);ck(positive==report['positive']==source['outputPackets'] and trace==report['trace']==source['tracePackets']);ck(nDelta==report['rootDifferences'] and maxRoot==report['maxRootErrorSec']);ck(strict==report['strictBanks']==420)
    # Independent actual ground and bulk delta corrections inherited, same source stage.
    gi,gn,fall,go=ground(x,pr);gg=prev['ground']+go
    for a,b,tag in [(gi,bk['groundI'],'groundI'),(gn,bk['groundN'],'groundN'),(gg,bk['ground'],'ground origin'),(postI,bk['phaseI'],'phaseI'),(postN,bk['phaseN'],'phaseN'),(relmap,bk['releaseMap'],'release map')]:
        for aa,bb in zip(a.ravel(),b.ravel()):close(aa,bb,tag)
    delta=prev['bulkDelta'].copy();ad=x['mixMass']/x['q0'][:,0,0];bd=x['mixMass']/x['q0'][:,1,0];dv=ad[:,None]*delta[:,0]-bd[:,None]*delta[:,1];delta[:,0]-=dv;delta[:,1]+=dv
    dp=x['uf']*(fall.sum(axis=1)-x['fallI'].sum(axis=1))[:,None];dg=x['ug']*(gi.sum(axis=1)-x['groundI'].sum(axis=1))[:,None];delta[:,0]+=dp-dg;delta[:,1]-=dp;bef=delta.copy()
    for l in (0,1):
        for c in range(nc):
            delta[c,l]=0.
            for d,w in donors(x,l,c).items():delta[c,l]+=bef[d,l]*w
    delta[:,:,6:]=0.
    for k in range(6):
        e=float(np.max(abs(delta[:,:,k]-bk['bulkDelta'][:,:,k])));worst[f'bulk delta{k}']=e;ck(e<(2e-7 if k==4 else 2e-12))
    q=bk['q'];ck(np.allclose(q[:,:,6],q[:,:,5]-preI.sum(axis=2),rtol=3e-12,atol=1e-15));ck(np.array_equal(B.pressure(q),bk['p']))
    for k in (0,1,2,3,4,5,7):ck(np.array_equal(q[:,:,k],x['archivedQ'][:,:,k]+bk['bulkDelta'][:,:,k]))
    # Source-level released ledger independent accumulation. Q232 sparse-bank
    # reduction differs only in floating addition order, not phase outputs.
    cumulative=prev['released']+stage;new=np.load(P/'origin-replay.npz');ck(sha(P/'origin-replay.npz')==report['originSHA'])
    for a,b,tag in [(active,bk['active'],'old active'),(cumulative,bk['released'],'old release'),(active,new['active'],'new active'),(stage,new['stageReleased'],'new stage release'),(cumulative,new['cumulativeReleased'],'new release'),(gg,new['ground'],'new ground'),(bk['initial'],new['initial'],'initial'),(active+cumulative+gg,bk['initial'],'origin balance'),(cumulative,bk['free'],'free release')]:
        for aa,bb in zip(a,b):close(aa,bb,tag)
    close(math.fsum(stage),report['stageRelease'],'stage release');close(math.fsum(cumulative),report['cumulativeRelease'],'cumulative release');close(cumulative[895],report['targetRelease'],'target release');close(active[895],report['targetActive'],'target active')
    ck(report['workerHighWaterKiB']<=report['workerRSSCapKiB'] and report['observedPeakCombinedRSSKiB']<=report['combinedRSSCapKiB'] and report['wall']<report['wallCapSec'])
    ck(report['maxAcceptedSteps']==max(r['acceptedSteps']or 0 for r in proof) and report['maxNfev']==max(r['nfev']for r in proof))
    ck(alltarget==328 and robust==323 and len(amb)==5)
    guards=json.load(open(P/'guard-tests.json'));ck(len(guards)==5)
    for g in guards:ck(g['rejected'] and g['inputBitwiseUnchanged'])
    ck(guards[-1]['origin']==895 and guards[-1]['mismatch']['numberDifferences']>=1 and guards[-1]['mismatch']['rootSignDifferences']>=1)
    (P/'near-threshold.json').write_text(json.dumps(dict(scope='same actual finite carrier bank envelope; Q226 raw target bank resolved separately',targetPaths=alltarget,robustPaths=robust,ambiguous=amb,previousBoundSHA=sha(Q/'threshold-bounds.json'),previousRawTargetSHA=sha(Q/'target-raw-control.json')),indent=2,allow_nan=False)+'\n')
    result=dict(status='PASS',checks=checks,worst=dict(worst),banks=len(seen),rawPaths=rawPaths,packets=groups,phaseGroups=phasecount,positive=positive,trace=trace,strict=strict,growingFallback=len(seen)-strict,rootExactBanks=actualRootExactBanks,rootDeltaCount=nDelta,maxRootErrorSec=maxRoot,totalRHS=nfev,sourceCount=int(np.count_nonzero(bk['initial'])),targetPaths=alltarget,targetThresholdRobust=robust,targetAmbiguous=len(amb),targetRelease=float(cumulative[895]),targetActive=float(active[895]),guardChecks=len(guards),scope='independent actual receiver and source receipts/ledger; not a new whole coupled weather run')
    (P/'verification.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(result)
if __name__=='__main__':main()
