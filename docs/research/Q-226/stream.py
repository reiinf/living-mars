"""Receiver-bounded exact remap and Q220 same-seed history grouping; no global raw materialization."""
from pathlib import Path
import math,time,collections,json,resource,sys,tempfile,hashlib
import numpy as np
from archive import *
import phase
TARGET=895;TOL=.002;RAW_BANK_CAP=30000;GROUP_DISK_CAP=1000000;BANK_BYTES_CAP=4_000_000;GROUP_CHUNK=21000
def readold(j):
    r=json.load(open(S/'fine.json'))[j-1];a=np.concatenate([np.load(S/f)['rows']for f in r['files']])
    return r,a
def fromrows(a,post=True):
    out=[[[] for _ in range(2)]for _ in range(nc)]
    for c,l,s,b,k,i,n,fi,fn,t in a:
        if not post or fn>0:out[int(c)][int(l)].append((int(s),int(b),int(k),float(fi if post else i),float(fn if post else n)))
    return out
def seeds(x):
    out=[[[] for _ in range(2)]for _ in range(nc)]
    for c,l,k in np.argwhere(x['openingN']>0):
        c,l,k=map(int,(c,l,k));i=x['openingI'][c,l,k];n=x['openingN'][c,l,k];assert i>0
        out[c][l].append(((c*2+l)*6+k,-1,k,float(i),float(n)))
    return out
def total(v):
    v=np.asarray(v);return float(np.longdouble(A)@np.sum(v.astype(np.longdouble),axis=tuple(range(1,v.ndim))))
def origins(ps):
    d=np.zeros(3840)
    for c,L in enumerate(ps):
        for ll in L:
            for s,br,k,i,n in ll:d[s]+=n*A[c]
    return d
def hmaps(x):
    out={};inv=[[[] for _ in range(2)] for _ in range(nc)]
    for l in range(2):
        f=x['faceF'][:,l];don=np.where(f>=0,m.l,m.r);rec=np.where(f>=0,m.r,m.l);coeff=x['dt']*abs(f)/x['localQ'][don,l,0]
        for c in range(nc):
            dest=collections.defaultdict(float);ids=np.flatnonzero(don==c);fout=float(np.sum(coeff[ids]))/A[c];assert 0<=fout<=1
            dest[c]=1.-fout
            for e in ids:dest[int(rec[e])]+=float(coeff[e]/A[c])
            assert abs(sum(dest.values())-1)<1e-14
            out[c,l]=tuple((d,f*A[c]/A[d])for d,f in dest.items()if f>0)
            for d,w in out[c,l]:inv[d][l].append((c,w))
    return out,inv
def fractions(x,c,l,k):
    ratio=x['mixMass'][c]/x['q0'][c,:,0];ru=float(ratio[0] if l==0 else 1-ratio[1]);rl=1-ru
    f=ru*x['fallFrac'][c,k];low=rl+f;up=ru*(1-x['fallFrac'][c,k]);gr=low*x['groundFrac'][c,k];lo=low*(1-x['groundFrac'][c,k])
    assert min(f,lo,up,gr)>=0 and abs(lo+up+gr-1)<1e-14
    return lo,up,gr,f
def ground(ps,x):
    i=np.zeros((nc,6));n=i.copy();fall=i.copy();fn=i.copy();ori=np.zeros(3840)
    for c,L in enumerate(ps):
        for l,ll in enumerate(L):
            for s,b,k,ii,nn in ll:
                lo,up,gr,f=fractions(x,c,l,k);fall[c,k]+=ii*f;fn[c,k]+=nn*f;i[c,k]+=ii*gr;n[c,k]+=nn*gr;ori[s]+=nn*gr*A[c]
    return i,n,fall,fn,ori
def remap(ps,x,spool=None,cap=RAW_BANK_CAP,groupcap=GROUP_DISK_CAP,compare=None):
    """Output one group-bank at a time; branch IDs follow exact Q220 forward insertion order."""
    hm,inv=hmaps(x);preI=np.zeros((nc,2,6));preN=preI.copy();number=0;raw=0;peakRaw=0;peakGroups=0;merges=0;maxspan=0.;areaError=0.;sha256=hashlib.sha256();compChecks=0;targetpaths=0
    for d in range(nc):
        for ll in range(2):
            buckets=collections.defaultdict(list);seen=set();localRaw=0
            for c,w in inv[d][ll]:
                for l in (0,1):
                    for s,b,k,i,n in ps[c][l]:
                        lo,up,gr,f=fractions(x,c,l,k);fr=(lo,up)[ll]
                        if fr==0:continue
                        ii=i*fr*w;nn=n*fr*w;assert ii>0 and nn>0
                        key=(s,b,k);assert key not in seen;seen.add(key);localRaw+=1
                        if localRaw>cap:raise ValueError('receiver bank path cap; entire remap rejects')
                        buckets[s,k,b if s==TARGET else -1].append((s,b,k,ii,nn))
            peakRaw=max(peakRaw,localRaw);raw+=localRaw;rows=[]
            for key,gg in buckets.items():
                gg.sort(key=lambda t:t[3]/t[4]);start=0
                while start<len(gg):
                    a=gg[start][3]/gg[start][4];end=start+1
                    while end<len(gg) and gg[end][3]/gg[end][4]<=a*(1+TOL):end+=1
                    gr=gg[start:end];ii=math.fsum(t[3]for t in gr);nn=math.fsum(t[4]for t in gr);assert ii>0 and nn>0
                    if len(gr)>1:
                        maxspan=max(maxspan,gr[-1][3]/gr[-1][4]/a-1)
                        area0=math.fsum(t[4]*(R0**3+t[3]/CO/t[4])**(2/3)for t in gr)
                        area1=nn*(R0**3+ii/CO/nn)**(2/3);areaError=max(areaError,abs(area0-area1)/area0);merges+=len(gr)-1
                    s,b,k,_,_=gr[0];rows.append((s,number,k,ii,nn));number+=1
                    if s==TARGET:targetpaths+=1
                    if number>groupcap:raise ValueError('compressed disk group cap; entire stage rejects')
                    preI[d,ll,k]+=ii;preN[d,ll,k]+=nn;start=end
            arr=np.asarray(rows,float).reshape(-1,5);peakGroups=max(peakGroups,len(arr));assert arr.nbytes<BANK_BYTES_CAP
            sha256.update(np.asarray([d,ll],dtype='<i4').tobytes()+arr.tobytes())
            if spool is not None and len(arr):np.save(spool/f'{d}-{ll}.npy',arr,allow_pickle=False)
            if compare is not None:
                exp=np.asarray(compare[d][ll],float).reshape(-1,5);assert np.array_equal(arr,exp),(d,ll,arr.shape,exp.shape,float(np.max(abs(arr-exp),initial=0)) if arr.shape==exp.shape else None)
                compChecks+=arr.size
    stats=dict(rawPaths=raw,groupCount=number,peakRawBank=peakRaw,peakGroupBank=peakGroups,merges=merges,maxRatioSpread=maxspan,maxAreaError=areaError,targetPaths=targetpaths,groupSHA=sha256.hexdigest(),exactComparisonScalars=compChecks)
    return preI,preN,stats
def qcorrect(x,preI,led,prev):
    groundI,_,fallI,_,_=led
    delta=mix(prev,x['mixMass'],x['q0'][:,:,0]);vf=fallI.sum(axis=1)-x['fallI'].sum(axis=1);vg=groundI.sum(axis=1)-x['groundI'].sum(axis=1)
    dp=x['uf']*vf[:,None];dg=x['ug']*vg[:,None];delta[:,0]+=dp-dg;delta[:,1]-=dp
    delta,_=face(delta,x['faceF'],x['localQ'],x['dt'])
    q=x['archivedQ'].copy()+delta;q[:,:,6]=q[:,:,5]-preI.sum(axis=2);assert np.all(q[:,:,6]>=0);delta[:,:,6:]=0.
    residual=[]
    for j in [0,4,5]:
        lhs=np.longdouble(A)@delta[:,:,j].sum(axis=1).astype(np.longdouble);rhs=np.longdouble(A)@prev[:,:,j].sum(axis=1).astype(np.longdouble)-np.longdouble(A)@dg[:,j].astype(np.longdouble)
        scale=max(1.,abs(lhs),abs(rhs),float(A@np.abs(dg[:,j])));er=float(abs(lhs-rhs)/scale);assert er<2e-10;residual.append(er)
    pp=pressure(q)
    return q,pp,delta,dict(groundDeltaKg=total(vg),maxLayerWaterDelta=float(abs(delta[:,:,5]).max()),maxLayerEnergyDelta=float(abs(delta[:,:,4]).max()),maxPressureChangePa=float(np.max(abs(pp-pressure(x['archivedQ'])))),bulkRelativeResidual=max(residual))
def phasebank(c,l,arr,q,p,dt):
    seed=arr[:,0].astype(int);br=arr[:,1].astype(int);bins=arr[:,2].astype(int);i=arr[:,3];n=arr[:,4];ratio=i/n;grp=[]
    for k in range(6):
        ids=np.flatnonzero((bins==k)&(seed!=TARGET));ids=ids[np.argsort(ratio[ids])]
        while len(ids):
            u=np.searchsorted(ratio[ids],ratio[ids[0]]*(1+TOL),side='right');grp.append(ids[:u]);ids=ids[u:]
    grp += [np.array([j]) for j in np.flatnonzero(seed==TARGET)]
    I=np.array([math.fsum(i[g]) for g in grp]);N=np.array([math.fsum(n[g]) for g in grp])
    r=np.cbrt(R0**3+i/(CO*n));rr=np.cbrt(R0**3+I/(CO*N))
    maxrad=0.
    for g,r0 in zip(grp,rr):maxrad=max(maxrad,float(np.max(abs(r[g]-r0)/r0)))
    aa=n@(r*r);bb=N@(rr*rr);areaerr=abs(aa-bb)/aa
    b=phase.bank(M,K,q,p,I,N,dt,'LSODA')
    fi=np.empty_like(i);fn=np.empty_like(n);tm=np.empty_like(n)
    for j,g in enumerate(grp):
        if len(g)==1:fi[g]=b['I'][j];fn[g]=b['N'][j]
        else:fi[g]=b['I'][j]*n[g]/N[j];fn[g]=n[g] if b['N'][j]>0 else 0.
        tm[g]=b['times'][j]
    assert np.all((fi>0)==(fn>0)) and np.all(fn<=n)
    ids=np.column_stack((np.full(len(arr),c),np.full(len(arr),l),seed,br,bins)).astype(np.int32)
    vals=np.column_stack((i,n,fi,fn,tm));assert np.all(vals[:,:4]>=0) and np.all(tm<=dt)
    return ids,vals,dict(groups=len(grp),Smax=b['Smax'],maxRadiusSpread=maxrad,maxInitialAreaError=areaerr,nfev=b['nfev'],events=int(np.count_nonzero(fn==0)))
def rowwriter(tag):
    files=[];ids=[];vals=[];nn=0
    def flush(whole=False):
        nonlocal ids,vals,nn
        a=np.concatenate(ids)if ids else np.empty((0,5),np.int32);b=np.concatenate(vals)if vals else np.empty((0,5))
        n=len(a)if whole else len(a)//GROUP_CHUNK*GROUP_CHUNK
        for o in range(0,n,GROUP_CHUNK):
            f=P/f'{tag}-{len(files):02d}.npz';np.savez_compressed(f,ids=a[o:min(n,o+GROUP_CHUNK)],vals=b[o:min(n,o+GROUP_CHUNK)])
            assert f.stat().st_size<900000;files.append(dict(file=f.name,rows=min(n-o,GROUP_CHUNK),sha=sha(f)))
        ids=[a[n:]] if len(a)>n else [];vals=[b[n:]] if len(b)>n else [];nn=len(a)-n
    def append(a,b):
        nonlocal nn
        ids.append(a);vals.append(b);nn+=len(a)
        if nn>=GROUP_CHUNK:flush()
    def end():flush(True);return files
    return append,end
def free_transport(tags,x):
    h,_=hmaps(x);out=[[collections.defaultdict(float) for _ in range(2)]for _ in range(nc)]
    for c,L in enumerate(tags):
        for l,ps in enumerate(L):
            ru=float(x['mixMass'][c]/x['q0'][c,0,0] if l==0 else 1-x['mixMass'][c]/x['q0'][c,1,0])
            for (s,k),n in ps.items():
                for ll,f in [(0,1-ru),(1,ru)]:
                    if f==0:continue
                    for d,w in h[c,ll]:
                        nn=n*f*w;assert nn>0
                        out[d][ll][s,k]+=nn
    return out
def free_add(tags,a):
    for c,l,s,br,k,i,n,fi,fn,t in a:
        if fn==0.:tags[int(c)][int(l)][int(s),int(k)]+=float(n)
def free_orig(tags):
    a=np.zeros(3840)
    for c,L in enumerate(tags):
        for ps in L:
            for (s,k),n in ps.items():a[s]+=n*A[c]
    return a
def control():
    ps=None;prev=np.zeros((nc,2,8));summary=[];tags=[[collections.defaultdict(float)for _ in range(2)]for _ in range(nc)]
    for j in range(1,4):
        x=load(j);r,a=readold(j)
        if ps is None:ps=seeds(x)
        led=ground(ps,x);cmp=fromrows(a,post=False)
        preI,preN,stats=remap(ps,x,compare=cmp)
        q,pp,delta,cor=qcorrect(x,preI,led,prev);old=np.load(S/r['bank'])
        # Q220 exact same donor ordering/math. Check complete prephase q, pressure and correction bitwise.
        for k,b in [('q',q),('p',pp),('bulkDelta',delta),('groundI',led[0]),('groundN',led[1])]:assert np.array_equal(old[k],b),(j,k,np.max(abs(old[k]-b)))
        ps=fromrows(a);prev=delta;tags=free_transport(tags,x);free_add(tags,a);assert np.max(abs(free_orig(tags)-old['free'])/np.maximum(old['initial'],1e-250))<3e-12
        summary.append(dict(stage=j,outputPackets=sum(len(pp)for L in ps for pp in L),**stats,prephaseQExact=True,pressureExact=True,bulkDeltaExact=True,groundExact=True))
        print('control',j,stats,flush=True)
    (P/'controls.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    return ps,prev,tags
def main():
    start=time.monotonic();ps,prev,tags=control();x=load(4);r,a=readold(3);bk=np.load(S/r['bank']);led=ground(ps,x)
    before=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    with tempfile.TemporaryDirectory(prefix='q226-remap-') as td:
        spool=Path(td);preI,preN,stats=remap(ps,x,spool=spool);assert stats['rawPaths']==760436
        q,pp,delta,cor=qcorrect(x,preI,led,prev)
        print('stage4 remap accepted',stats,'RSS',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
        (P/'remap.json').write_text(json.dumps(dict(**stats,rawCap=RAW_BANK_CAP,groupDiskCap=GROUP_DISK_CAP,beforeRSSKiB=before,afterRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,spoolBytes=sum(k.stat().st_size for k in spool.iterdir()),correction=cor),indent=2,allow_nan=False)+'\n')
        # Preserve positive groups and releases; write durable row chunks incrementally, no resident output global packet list.
        tags=free_transport(tags,x);active=np.zeros(3840);released=bk['released'].copy();grounded=bk['ground'].copy()+led[4];initial=bk['initial'];phaseI=np.zeros((nc,2,6));phaseN=phaseI.copy();relmap=np.zeros((nc,2));freestage=np.zeros(3840);phaseStats=[];traces=0;postcount=0;append,end=rowwriter('stage4')
        for c in range(nc):
            for l in range(2):
                f=spool/f'{c}-{l}.npy'
                if not f.exists():continue
                arr=np.load(f);cpu=time.process_time();ids,vals,b=phasebank(c,l,arr,q[c,l],pp[c,l],x['dt']);cpu=time.process_time()-cpu
                for (cc,ll,s,br,k),(i,n,fi,fn,t) in zip(ids,vals):
                    if fn>0:active[s]+=fn*A[c];phaseI[c,l,k]+=fi;phaseN[c,l,k]+=fn;postcount+=1;traces+=int(fn*A[c]<1)
                    else:released[s]+=n*A[c];freestage[s]+=n*A[c];tags[c][l][s,k]+=n;relmap[c,l]+=n
                append(ids,vals);phaseStats.append(dict(c=c,l=l,packets=len(arr),CPU=cpu,**b))
                if len(phaseStats)%25==0:print('phase',len(phaseStats),c,l,len(arr),'CPU',cpu,flush=True)
        files=end()
        free=free_orig(tags);err=float(np.max(abs(active+grounded+free-initial)/np.maximum(initial,1e-250)));ferr=float(np.max(abs(free-released)/np.maximum(initial,1e-250)));assert err<3e-12 and ferr<3e-12
        assert np.all(q[:,:,5]>=phaseI.sum(axis=2))
        np.savez_compressed(P/'stage4-bank.npz',q=q,p=pp,bulkDelta=delta,active=active,ground=grounded,free=free,initial=initial,released=released,releaseMap=relmap,groundI=led[0],groundN=led[1],phaseI=phaseI,phaseN=phaseN)
        tf=np.asarray([(c,l,s,k,n)for c,L in enumerate(tags)for l,d in enumerate(L)for (s,k),n in d.items()],float)
        ff=[]
        for i in range(0,len(tf),40000):
            f=P/f'free-{len(ff):02d}.npz';np.savez_compressed(f,rows=tf[i:i+40000]);assert f.stat().st_size<900000;ff.append(dict(file=f.name,rows=min(40000,len(tf)-i),sha=sha(f)))
        obj=dict(status='complete',acceptedTime=24600.,rawPaths=stats['rawPaths'],groups=stats['groupCount'],phaseGroups=sum(b['groups']for b in phaseStats),banks=len(phaseStats),outputPackets=postcount,tracePackets=traces,phaseCPU=sum(b['CPU']for b in phaseStats),wall=time.monotonic()-start,maxRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,stageRelease=math.fsum(freestage),cumulativeRelease=math.fsum(released),targetRelease= released[TARGET],targetActive=active[TARGET],targetGround=grounded[TARGET],targetInitial=initial[TARGET],originResidual=err,freeResidual=ferr,groundKg=total(led[0]),activeMantleKg=total(phaseI),bankSHA=sha(P/'stage4-bank.npz'),files=files,freeFiles=ff,phaseStats=phaseStats)
        (P/'results.json').write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n');print({k:v for k,v in obj.items()if k not in ('files','freeFiles','phaseStats')},flush=True)
if __name__=='__main__':main()
