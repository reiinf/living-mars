"""Independent fourth-stage recipient, finite-bulk, source/free/count and archive audit."""
from pathlib import Path
import math,collections,hashlib,json,sys,tempfile
import numpy as np
from archive import *
P=Path(__file__).resolve().parent;S226=loadmod("q226_stream",P/"stream.py");Q220=D/'Q-220';count=0;worst=collections.defaultdict(float)
def ck(x,n=1):
    global count
    assert bool(x);count+=n
def close(a,b,tag,tol=4e-11,scale=1e-250):
    err=abs(a-b)/max(abs(a),abs(b),scale);worst[tag]=max(worst[tag],float(err));ck(err<=tol)
def sh(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def old(j):
    r=json.load(open(Q220/'fine.json'))[j-1];a=np.concatenate([np.load(Q220/f)['rows']for f in r['files']])
    return r,a
def prior(a):
    d=collections.defaultdict(dict)
    for c,l,s,b,k,i,n,fi,fn,t in a:
        if fn>0:d[int(c),int(l)][int(s),int(b),int(k)]=(fi,fn)
    return d
def opening(x):
    d=collections.defaultdict(dict)
    for c,l,k in np.argwhere(x['openingN']>0):d[c,l][((c*2+l)*6+k,-1,k)]=(x['openingI'][c,l,k],x['openingN'][c,l,k])
    return d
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
    out=collections.defaultdict(list);maxspan=0.;ma=0.;exactGroups=0;ulpGroups=0
    for (s,k,br),a in b.items():
        a.sort(key=lambda t:t[0]/t[1])
        ratios=np.asarray([ii/nn for ii,nn in a]);
        for tol,typ in [(0.,'exact'),(16*np.finfo(float).eps,'ulp')]:
            jj=0;gg=0
            while jj<len(ratios):gg+=1;jj=int(np.searchsorted(ratios,ratios[jj]*(1+tol),side='right'))
            if typ=='exact':exactGroups+=gg
            else:ulpGroups+=gg
        while a:
            z=a[0][0]/a[0][1];j=1
            while j<len(a) and a[j][0]/a[j][1]<=1.002*z:j+=1
            g=a[:j];i,n=map(math.fsum,zip(*g));span=g[-1][0]/g[-1][1]/z-1.;maxspan=max(maxspan,span)
            a0=math.fsum(nn*(R0**3+ii/CO/nn)**(2/3)for ii,nn in g);a1=n*(R0**3+i/CO/n)**(2/3);ma=max(ma,abs(a0-a1)/a0)
            out[s,k].append((i,n,g[0][0]/g[0][1],g[-1][0]/g[-1][1],len(g)));a=a[j:]
    return out,raw,maxspan,ma,exactGroups,ulpGroups
def actual_ground(x,pr):
    gi=np.zeros((nc,6));gn=gi.copy();fi=gi.copy();ori=np.zeros(3840)
    for (c,l),ps in pr.items():
        a,b=x['mixMass'][c]/x['q0'][c,:,0];ff=x['fallFrac'][c];gf=x['groundFrac'][c]
        for (s,br,k),(i,n) in ps.items():
            up=a if l==0 else 1-b;f=up*ff[k];g=(1-up+f)*gf[k]
            fi[c,k]+=i*f;gi[c,k]+=i*g;gn[c,k]+=n*g;ori[s]+=n*g*A[c]
    return gi,gn,fi,ori
def stage_rows(r):
    # stream output chunks sorted by bank; concatenate only one current bank.
    bank=None;parts=[];vs=[]
    for f in r['files']:
        p=P/f['file'];ck(sh(p)==f['sha'])
        from compact import decode
        a,b=decode(p,f.get('start',0));ck(a.dtype==np.int32 and len(a)==f['rows'] and a.shape==b.shape);ck(np.isfinite(b).all())
        k=np.column_stack((a[:,0],a[:,1]));bounds=np.r_[0,np.flatnonzero(np.any(k[1:]!=k[:-1],axis=1))+1,len(a)]
        for i,j in zip(bounds[:-1],bounds[1:]):
            t=tuple(a[i,:2])
            if bank is not None and t!=bank:
                yield bank,np.concatenate(parts),np.concatenate(vs);parts=[];vs=[]
            bank=t;parts.append(a[i:j]);vs.append(b[i:j])
    if parts:yield bank,np.concatenate(parts),np.concatenate(vs)
def finite_phase(ids,vals,bk,dt):
    c,l=ids[0,:2];ck(np.all(ids[:,:2]==[c,l]));s,br,k=ids[:,2:].T;i,n,fi,fn,t=vals.T
    ck(np.all((i>0)&(n>0)&(fi>=0)&(fn>=0)),len(n));ck(np.all((fi>0)==(fn>0)),len(n))
    ck(np.all((fn==n)|(fn==0.)),len(n));rel=n-fn;ck(np.all((t>=0)==(fn==0.)),len(n));ck(np.all(t<=dt),len(n))
    ck(np.all(s%6==k));ck(len(set(br))==len(br))
    ck(sum(i)<=bk['q'][c,l,5] and sum(fi)<=bk['q'][c,l,5])
    return i,n,fi,fn,rel
def transfer_free(tags,x):
    # independent recipient free transfer, no ground or settling.
    out=collections.defaultdict(dict)
    for c in range(nc):
        for l in (0,1):
            dct=collections.defaultdict(float)
            for d,w in donors(x,l,c).items():
                a,b=x['mixMass'][d]/x['q0'][d,:,0]
                v=(a,1-b)if l==1 else (1-a,b)
                for ll in (0,1):
                    f=w*v[ll]
                    if f==0:continue
                    for k,n in tags.get((d,ll),{}).items():dct[k]+=f*n
            if dct:out[c,l]=dct
    return out
def add_old(tags,a):
    for c,l,s,br,k,i,n,fi,fn,t in a:
        if fn==0.:
            q=tags.setdefault((int(c),int(l)),collections.defaultdict(float));q[int(s),int(k)]=q.get((int(s),int(k)),0.)+n
def life_bounds(x,Tmin,Tmax,Pa,d,W,ice,sub=48):
    """Conservative Riemann lifetime envelope for any common W/H trajectory,
    if f envelopes are monotonic in radius. No time extrapolation of atmosphere."""
    x=np.asarray(x,float);assert np.all(x>0) and Tmin<=Tmax
    z=np.log1p(x/(CO*R0**3));u=z[:,None]*(np.arange(sub+1)/sub)[None,:]
    xx=CO*R0**3*np.expm1(u);rad=R0*np.exp(u/3);dx=np.diff(xx,axis=1)
    # K and diffusion extrema at temperature endpoints. Use independent T bounds,
    # not a false common-temperature optimization.
    pmin=M.pv(Pa,d,W-ice);pmax=M.pv(Pa,d,W)
    amin=2*M.SIGMA/(M.RHO*M.p.Rv*Tmax);amax=2*M.SIGMA/(M.RHO*M.p.Rv*Tmin)
    kmin=4*math.pi*rad*rad/math.sqrt(2*math.pi*M.p.Rv*Tmax);kmax=4*math.pi*rad*rad/math.sqrt(2*math.pi*M.p.Rv*Tmin)
    dmin=4*math.pi*rad*M.D0*(Tmin/273.15)**1.5*M.PREF/Pa/(M.p.Rv*Tmin);dmax=4*math.pi*rad*M.D0*(Tmax/273.15)**1.5*M.PREF/Pa/(M.p.Rv*Tmax)
    flo=(M.psat(Tmin)*np.exp(amin/rad)-pmax)/(1/kmin+1/dmin);fhi=(M.psat(Tmax)*np.exp(amax/rad)-pmin)/(1/kmax+1/dmax)
    ck(np.all(flo>0) and np.all(fhi>=flo));ck(np.all(dx>=0))
    ck(np.all(np.diff(flo,axis=1)>=-1e-14*flo[:,:-1]) and np.all(np.diff(fhi,axis=1)>=-1e-14*fhi[:,:-1]))
    lower=np.sum(dx/fhi[:,1:],axis=1)*(1-2e-12);upper=np.sum(dx/flo[:,:-1],axis=1)*(1+2e-12)
    ck(np.all(upper>=lower));return lower,upper

def independent_bounds(c,l,ids,vals,bk,history_min=None,history_max=None,history_n=None):
    """Finite shared-bank lifetime envelope for grouped starts, not history approximation proof."""
    s,br,k=ids[:,2:].T;i,n,fi,fn,t=vals.T;q=bk['q'][c,l];W=float(q[5]);d=float(q[0]-W);H=float(q[4]-.5*np.dot(q[1:4],q[1:4])/q[0]);Pa=float(bk['p'][c,l])
    ice=float(i.sum());Tmin=M.temp(H,d,W,0.);Tmax=M.temp(H,d,W,ice);Smax=M.pv(Pa,d,W)/M.psat(Tmin);aval=2*M.SIGMA/(M.RHO*M.p.Rv*Tmin*R0)
    deriv=aval/(1-Smax) if Smax<1 else None
    strict=Smax<1 and deriv<1
    if strict:
        ck(Tmin<=Tmax and M.latent(Tmin)>0 and M.latent(Tmax)>0)
        kinetic=4*math.pi*R0*R0/math.sqrt(2*math.pi*M.p.Rv*Tmax)
        dif=M.D0*(Tmin/273.15)**1.5*M.PREF/Pa
        diffusion=4*math.pi*R0*dif/(M.p.Rv*Tmin)
        fmin=(M.psat(Tmin)-M.pv(Pa,d,W))/(1/kinetic+1/diffusion);ck(fmin>0)
    else:fmin=0.
    ratio=i/n;history_min=ratio if history_min is None else history_min;history_max=ratio if history_max is None else history_max;history_n=np.ones(len(ratio),int) if history_n is None else history_n
    merged=0;ambig=0;ambigN=0.;safe=0;maxspan=0.;worstTime=0.;gg=[];statuses=[];historyAffected=0;rawAffected=0
    for kk in range(6):
        js=np.flatnonzero((k==kk)&(s!=895));js=js[np.argsort(ratio[js])]
        while len(js):
            u=np.searchsorted(ratio[js],ratio[js[0]]*1.002,side='right');g=js[:u];js=js[u:]
            if len(g)<2 and history_n[g[0]]==1:continue
            merged+=1;historyAffected+=int(np.any(history_n[g]>1));rawAffected+=int(np.sum(history_n[g]));span=float(max(history_max[g])-min(history_min[g]));maxspan=max(maxspan,span)
            ck(np.all((fn[g]>0)==(fn[g[0]]>0)))
            if strict:
                if fn[g[0]]==0.:
                    dt=span/fmin;worstTime=max(worstTime,dt);ok=(float(t[g[0]])+dt)<50.
                else:ok=min(fi[g]/fn[g])>span
            else:ok=False
            if ok:safe+=1
            else:ambig+=1;ambigN+=math.fsum(n[g])
            gg.append(g);statuses.append(fn[g[0]]==0.)
    # Rigorous (up to floating directed slack) outer envelope over any
    # strictly undersaturated finite shared W/H path with these starts.
    globallySafe=0;globAmbigN=0.;targetSafe=0;targetAmbigN=0.;targetN=0.;tt=np.flatnonzero(s==895)
    if strict and gg:
        lower,_=life_bounds(np.array([min(history_min[g])for g in gg]),Tmin,Tmax,Pa,d,W,ice)
        _,upper=life_bounds(np.array([max(history_max[g])for g in gg]),Tmin,Tmax,Pa,d,W,ice)
        for g,rel,lo,hi in zip(gg,statuses,lower,upper):
            # Can't contradict outer bounds even for compressed candidate.
            ck(not(rel and lo>50.00000001) and not(not rel and hi<49.99999999))
            if (rel and hi<50.)or(not rel and lo>50.):globallySafe+=1
            else:globAmbigN+=math.fsum(n[g])
    else:globAmbigN=math.fsum(n[g].sum()for g in gg)
    targetN=float(math.fsum(n[tt]))
    if strict and len(tt):
        lower,upper=life_bounds(ratio[tt],Tmin,Tmax,Pa,d,W,ice)
        for j,lo,hi in zip(tt,lower,upper):
            rel=fn[j]==0.;ck(not(rel and lo>50.00000001) and not(not rel and hi<49.99999999))
            if (rel and hi<50.)or(not rel and lo>50.):targetSafe+=1
            else:targetAmbigN+=n[j]
    else:targetAmbigN=targetN
    return dict(c=int(c),l=int(l),groups=merged,historyAffectedGroups=historyAffected,rawAffectedPaths=rawAffected,safeSameEnvironment=safe,ambiguous=ambig,ambiguousN=ambigN,robustFiniteBankGroups=globallySafe,ambiguousFiniteBankGroups=merged-globallySafe,ambiguousFiniteBankN=globAmbigN,targetGroups=len(tt),targetRobustGroups=targetSafe,targetAmbiguousN=targetAmbigN,targetN=targetN,Smax=float(Smax),monotoneDerivativeBound=deriv,maximumSpecificMantleSpread=maxspan,maxLifetimeMarginBoundSec=worstTime)

def main():
    r=json.load(open(P/'results.json'));ck(r['status']=='complete' and r['acceptedTime']==24600.)
    x=load(4);r3,a3=old(3);pr=prior(a3);prev=np.load(Q220/r3['bank']);bk=np.load(P/'stage4-bank.npz');ck(sh(P/'stage4-bank.npz')==r['bankSHA'])
    gI,gN,fI,go=actual_ground(x,pr);ground=prev['ground']+go;active=np.zeros(3840);release=prev['released'].copy();phaseI=np.zeros((nc,2,6));phaseN=phaseI.copy();relmap=np.zeros((nc,2));preI=phaseI.copy();preN=phaseI.copy();stageN=0.;preMass=0.;phaseMass=0.;postMass=0.;nraw=0;groups=0;trace=0;branches=0;bounds=[];exactGroups=0;ulpGroups=0
    tags=collections.defaultdict(dict)
    for j in range(1,4):
        tags=transfer_free(tags,load(j));_,a=old(j);add_old(tags,a)
    tags=transfer_free(tags,x)
    it=iter(stage_rows(r));got=next(it,None)
    for c in range(nc):
        for l in (0,1):
            exp,raw,span,ar,ex,ulp=recipient(c,l,x,pr);nraw+=raw;exactGroups+=ex;ulpGroups+=ulp;ck(span<=.002000001 and ar<1.2e-7)
            if not exp:
                ck(got is None or got[0]!=(c,l));continue
            ck(got is not None and got[0]==(c,l));_,ids,vals=got;groups+=len(ids);i,n,fi,fn,rel=finite_phase(ids,vals,bk,x['dt'])
            ck(np.array_equal(ids[:,3],np.arange(branches,branches+len(ids),dtype=np.int32)));branches+=len(ids)
            obs=collections.defaultdict(list);history_min=np.empty_like(i);history_max=np.empty_like(i);history_n=np.zeros(len(i),int)
            for j,(s,k,ii,nn) in enumerate(zip(ids[:,2],ids[:,4],i,n)):obs[s,k].append((ii,nn,j))
            ck(obs.keys()==exp.keys())
            for key,arr in obs.items():
                ee=exp[key];ck(len(arr)==len(ee))
                for (a,b,j),(aa,bb,lo,hi,num) in zip(sorted(arr,key=lambda t:t[0]/t[1]),sorted(ee,key=lambda t:t[0]/t[1])):
                    close(a,aa,'receiverI');close(b,bb,'receiverN');history_min[j]=lo;history_max[j]=hi;history_n[j]=num
            for (cc,ll,s,br,k),(ii,nn,ff,ffn,t) in zip(ids,vals):
                preI[c,l,k]+=ii;preN[c,l,k]+=nn;phaseI[c,l,k]+=ff;phaseN[c,l,k]+=ffn
                if ffn>0:active[s]+=ffn*A[c];trace+=int(ffn*A[c]<1)
                else:
                    release[s]+=nn*A[c];relmap[c,l]+=nn;stageN+=nn*A[c];q=tags.setdefault((c,l),collections.defaultdict(float));q[int(s),int(k)]=q.get((int(s),int(k)),0.)+nn
            ck(np.all(history_n>0));bounds.append(independent_bounds(c,l,ids,vals,bk,history_min,history_max,history_n));preMass+=math.fsum(i)*A[c];phaseMass+=math.fsum(i-fi)*A[c];postMass+=math.fsum(fi)*A[c]
            got=next(it,None)
    ck(got is None and groups==r['groups'] and nraw==760436 and trace==r['tracePackets'])
    # Pre-phase mantle and phase exchange conserved; no dropped positive packet.
    incoming=float(np.sum(a3[:,7]*A[a3[:,0].astype(int)],dtype=np.longdouble));groundM=float(np.longdouble(A)@gI.sum(axis=1).astype(np.longdouble))
    close(incoming,preMass+groundM,'transport mantle');close(preMass,phaseMass+postMass,'phase mantle')
    free=np.zeros(3840)
    expected={(c,l,s,k):n for (c,l),ps in tags.items()for (s,k),n in ps.items()}
    for f in r['freeFiles']:
        p=P/f['file'];ck(sh(p)==f['sha']);a=np.load(p)['rows'];ck(len(a)==f['rows'])
        for c,l,s,k,n in a:
            key=tuple(map(int,(c,l,s,k)));close(n,expected.pop(key),'free recipient',tol=4e-11);free[int(s)]+=n*A[int(c)]
    ck(not expected)
    for aa,bb,k in [(gI,bk['groundI'],'groundI'),(gN,bk['groundN'],'groundN'),(ground,bk['ground'],'ground origin'),(active,bk['active'],'active origin'),(release,bk['released'],'release origin'),(relmap,bk['releaseMap'],'release map'),(free,bk['free'],'free origin'),(phaseI,bk['phaseI'],'phaseI'),(phaseN,bk['phaseN'],'phaseN'),(active+ground+free,bk['initial'],'origin balance'),(free,release,'free release')]:
        for aa1,bb1 in zip(aa.ravel(),bb.ravel()):close(aa1,bb1,k)
    close(stageN,r['stageRelease'],'stage release')
    # Independent bulk perturbation transport: direct receiver mass coefficients.
    delta=prev['bulkDelta'].copy();a=x['mixMass']/x['q0'][:,0,0];b=x['mixMass']/x['q0'][:,1,0];dv=a[:,None]*delta[:,0]-b[:,None]*delta[:,1];delta[:,0]-=dv;delta[:,1]+=dv
    dp=x['uf']*(fI.sum(axis=1)-x['fallI'].sum(axis=1))[:,None];dg=x['ug']*(gI.sum(axis=1)-x['groundI'].sum(axis=1))[:,None];delta[:,0]+=dp-dg;delta[:,1]-=dp
    bef=delta.copy()
    for l in (0,1):
        for c in range(nc):
            delta[c,l]=math.fsum([]) # clear, sum below
            for d,w in donors(x,l,c).items():delta[c,l]+=bef[d,l]*w
    delta[:,:,6:]=0.
    for k in range(6):
        er=float(np.max(abs(delta[:,:,k]-bk['bulkDelta'][:,:,k])));worst[f'bulk {k}']=er;ck(er<(2e-7 if k==4 else 2e-12))
    q=bk['q'];ck(np.allclose(q[:,:,6],q[:,:,5]-preI.sum(axis=2),rtol=3e-12,atol=1e-15));ck(np.array_equal(pressure(q),bk['p']))
    for k in (0,1,2,3,4,5,7):ck(np.array_equal(q[:,:,k],x['archivedQ'][:,:,k]+bk['bulkDelta'][:,:,k]))
    # Explicit cap tests on fresh temp spool, old input bytes unchanged, no published artifacts.
    ps=S226.fromrows(a3);f0=hashlib.sha256(a3.tobytes()).hexdigest()
    for key,kwargs in [('raw',dict(cap=100)),('group',dict(groupcap=100))]:
        with tempfile.TemporaryDirectory(prefix='q226-guard-')as tmp:
            try:S226.remap(ps,x,spool=Path(tmp),**kwargs);raise AssertionError('missing cap')
            except ValueError as e:ck('cap' in str(e))
        ck(hashlib.sha256(a3.tobytes()).hexdigest()==f0);ck(S226.fromrows(a3)==ps)
    out=dict(status='PASS',checks=count,maximumErrors=dict(worst),rawPaths=nraw,groups=groups,exactRatioGroups=exactGroups,nearULPRatioGroups=ulpGroups,trace=trace,stageRelease=stageN,targetRelease=float(release[895]),targetActive=float(active[895]),targetGround=float(ground[895]),capRejections=2,scope='independent transport/ledger and same-environment threshold bound; no full weather claim')
    (P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    (P/'threshold-bounds.json').write_text(json.dumps(bounds,separators=(',',':'),allow_nan=False)+'\n')
    print(out)
if __name__=='__main__':main()
