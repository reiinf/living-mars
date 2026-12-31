"""Bounded two-step provenance experiment on exact Q192 transport, no live solver changes."""
from pathlib import Path
import sys,time,json,math,collections,resource
import numpy as np
P=Path(__file__).resolve().parent; D=P.parent
sys.path.insert(0,str(D/'Q-200'))
import transfers as T
from joint import bank
K=T.K;m=T.m;z=T.z;A=m.area
TARGET=((318,1),(243,1)); nc=m.n
PACKET_CAP=60000  # fixed experiment guard, no truncation/rebinning after cap
# packet=(original seed, first stage phase bank, cohort bin, kg/m2, count/m2).
# Branch IDs distinguish different phase histories of the same original seed.
# Same-provenance paths can be combined ONLY before a shared phase operation.

def sample(name):
    r=json.load(open(D/'Q-192'/f'{name.split("-")[0]}.json'));meta=r['steps'][0]['sample'] if name.endswith('first') else r['latestSample'];return np.load(D/'Q-192'/meta['file'])
def empty():return [[[] for _ in range(2)] for _ in range(nc)]
def seeds(x):
    out=empty()
    for c,l,k in np.argwhere(x['openingN']>0):
        c,l,k=map(int,(c,l,k));i=x['openingI'][c,l,k];n=x['openingN'][c,l,k];assert i>0
        out[c][l].append(((c*2+l)*6+k,-1,k,float(i),float(n)))
    return out

def project(P):
    i=np.zeros((nc,2,6));n=i.copy()
    for c,L in enumerate(P):
        for l,ps in enumerate(L):
            for _,_,k,a,b in ps:i[c,l,k]+=a;n[c,l,k]+=b
    return i,n

def count(P):return sum(len(ps) for L in P for ps in L)
def total(v):return float(np.longdouble(A)@np.sum(v.astype(np.longdouble),axis=tuple(range(1,v.ndim))))
def close(a,b,tol=2e-12):
    a=np.asarray(a);b=np.asarray(b);err=float(np.max(abs(a-b)/np.maximum(abs(b),1e-250)));assert err<tol,(err,a.shape);return err

def horizontal(x):
    out={}; F=x['faceF'];dt=x['dt']
    for l in range(2):
        f=F[:,l];don=np.where(f>=0,m.l,m.r);rec=np.where(f>=0,m.r,m.l);coeff=dt*abs(f)/x['localQ'][don,l,0]
        for c in range(nc):
            dest=collections.defaultdict(float)
            ids=np.flatnonzero(don==c);fout=float(np.sum(coeff[ids]))/A[c];assert 0<=fout<=1
            dest[c]=1.-fout
            for e in ids:dest[int(rec[e])]+=float(coeff[e]/A[c])
            assert abs(sum(dest.values())-1)<1e-14
            out[c,l]=tuple((d,f*A[c]/A[d]) for d,f in dest.items() if f>0)
    return out

def move(P,x,cap=PACKET_CAP):
    out=empty();h=horizontal(x);groundI=np.zeros((nc,6));groundN=groundI.copy();fallI=groundI.copy();fallN=groundI.copy();originGround=collections.defaultdict(float)
    ratio=x['mixMass'][:,None]/x['q0'][:,:,0];ff=x['fallFrac'];gf=x['groundFrac']
    raw=0
    for c,L in enumerate(P):
        for l,ps in enumerate(L):
            ru=float(ratio[c,0] if l==0 else 1-ratio[c,1]);rl=1-ru
            for seed,branch,k,i,n in ps:
                f=ru*ff[c,k];low=rl+f;up=ru*(1-ff[c,k]);gr=low*gf[c,k];lo=low*(1-gf[c,k]);assert min(f,lo,up,gr)>=0 and abs(lo+up+gr-1)<1e-14
                fallI[c,k]+=i*f;fallN[c,k]+=n*f;groundI[c,k]+=i*gr;groundN[c,k]+=n*gr;originGround[seed]+=n*gr*A[c]
                for ll,frac in ((0,lo),(1,up)):
                    if frac==0:continue
                    for d,w in h[c,ll]:
                        ni=i*frac*w;nn=n*frac*w
                        assert ni>0 and nn>0,('positive underflow',seed,branch,k,ni,nn)
                        raw+=1
                        if raw>cap:raise ValueError("Q206 bounded remap packet cap: reject entire stage, never drop packets")
                        out[d][ll].append((seed,branch,k,ni,nn))
    # Within one remap a packet may reach a cell along multiple paths with identical I/N.
    # Keep paths separate unless exactly the same origin AND phase history; mixing may only be exact in real arithmetic.
    out2=empty(); maxMerge=0.
    for c,L in enumerate(out):
        for l,ps in enumerate(L):
            groups=collections.defaultdict(list)
            for p in ps:groups[p[:3]].append(p[3:])
            for key,vals in groups.items():
                is_,ns=zip(*vals);i=math.fsum(is_);n=math.fsum(ns);r=i/n
                maxMerge=max(maxMerge,max(abs(a/b-r)/r for a,b in vals))
                out2[c][l].append((*key,i,n))
    assert maxMerge<1e-13
    outI,outN=project(out2);inI,inN=project(P)
    for a,b,gr in ((inI,outI,groundI),(inN,outN,groundN)):
        assert abs(total(a)-total(b)-total(gr))<2e-12*max(total(a),1)
    return out2,dict(groundI=groundI,groundN=groundN,fallI=fallI,fallN=fallN,mergeRel=maxMerge,preMerge=count(out),postMerge=count(out2),originGround=originGround)

def unit_energy(name,x):
    f=sample(name);q=f['q0'];dt=x['dt'];I=f['I0'];N=f['N0']
    with K.X.K.K.scoped():
        qmix,_,ff=K.C.vertical_mix(q,z,m,dt,1000.,K.C.OMEGA,K.p)
        I,_=K.transport_mix(I,ff['mixMass'],q[:,:,0]);N,_=K.transport_mix(N,ff['mixMass'],q[:,:,0]);qmix,_=K.sync(qmix,I);g=K.validate(qmix,I,N,z,True)
        def unit(g,l):
            u=g['u'][:,l];h=np.array([K.M.hi(t) for t in g['T'][:,l]])+.5*np.sum(u*u,axis=1);p=np.zeros((nc,8));p[:,0]=p[:,5]=1.;p[:,1:4]=u;p[:,4]=h;return p
        fall=unit(g,1);F=f['fallCohortI'];Fn=N[:,1]*x['fallFrac'];pack=fall*F.sum(axis=1)[:,None]
        qmix[:,0]+=pack;qmix[:,1]-=pack;I[:,0]+=F;I[:,1]-=F;N[:,0]+=Fn;N[:,1]-=Fn;qmix,_=K.sync(qmix,I)
        ground=unit(K.validate(qmix+f['rad_dq'],I,N,z,True),0)
    return fall,ground

def corrected_bank(name,x,act,packets,led):
    i,n=project(packets);q=act['q'].copy();dvf=led['fallI'].sum(axis=1)-x['fallI'].sum(axis=1);dvg=led['groundI'].sum(axis=1)-x['groundI'].sum(axis=1)
    uf,ug=unit_energy(name,x);dq=np.zeros_like(q);dp=uf*dvf[:,None];dg=ug*dvg[:,None];dq[:,0]+=dp-dg;dq[:,1]-=dp
    dq,_=K.transport_face(dq,x['faceF'],x['localQ'],m,x['dt'])
    # Pressure/energy and terrestrial work terms not re-solved; archived bulk state plus conservative advective correction of changed sedimentation only.
    q+=dq;q[:,:,6]=q[:,:,5]-i.sum(axis=2);assert np.all(q[:,:,6]>=0)
    # Corrected water and enthalpy each conserved against finite ground delta (no external added stock).
    for j in [0,4,5]:
        a=(A.astype(np.longdouble)@dq[:,:,j].sum(axis=1).astype(np.longdouble));b=(A.astype(np.longdouble)@dg[:,j].astype(np.longdouble));assert abs(a+b)<1e-12*max(1.,abs(a),abs(b),float(A@np.abs(dg[:,j])))
    with K.X.K.K.scoped():_,g=K.K138.geom(q,z,K.p)
    pp=np.column_stack((g['Pb'],g['Pi']))
    return q,pp,dict(groundDeltaKg=total(dvg),maxLayerWaterDelta=float(abs(dq[:,:,5]).max()),maxLayerEnergyDelta=float(abs(dq[:,:,4]).max()),groundEnergyDeltaJ=total(dg[:,4]),maxPressureChangePa=float(np.max(abs(pp-pressure(act['q'])))))

def pressure(q):
    with K.X.K.K.scoped():_,g=K.K138.geom(q,z,K.p)
    return np.column_stack((g['Pb'],g['Pi']))

def phase(P,q,pp,act,dt,stage,method='LSODA',outside=True):
    out=empty();freeTags=empty();release=np.zeros((nc,2,6));ri=np.zeros_like(release);originRelease=collections.defaultdict(float);targetRows=[];endI0,endN0=project(P)
    for c,L in enumerate(P):
        for l,ps in enumerate(L):
            if not ps:continue
            I=np.array([v[3] for v in ps]);N=np.array([v[4] for v in ps]);target=(c,l) in TARGET
            if target:
                sol=bank(q[c,l],pp[c,l],I,N,dt,method);ni=sol['I'];nn=sol['N'];times=sol['times'];r=sol['release']
                targetRows.append(dict(c=c,l=l,packets=len(ps),Smax=sol['Smax'],released=float(r.sum()),mantleInitial=float(I.sum()),mantleFinal=float(ni.sum()),events=int((r>0).sum()),eventsFromPriorTargets=float(sum(r[j] for j,p in enumerate(ps) if p[1] in (318*2+1,243*2+1))),rows=[dict(seed=int(p[0]),branch=int(p[1]),bin=int(p[2]),beforeI=float(p[3]),beforeN=float(p[4]),afterI=float(ni[j]),afterN=float(nn[j]),event=float(times[j])) for j,p in enumerate(ps)]))
            elif outside:
                # Prescribed actual Q192 phase closure outside target banks.
                # Mass rescaled by bin, entire archived released bins remove every source count. No atom-level provenance claimed for this boundary closure.
                ratios=np.divide(act['endI'][c,l],endI0[c,l],out=np.zeros(6),where=endI0[c,l]>0);alive=act['endN'][c,l]>0
                ni=np.array([I[j]*ratios[p[2]] for j,p in enumerate(ps)]);nn=np.array([N[j] if alive[p[2]] else 0. for j,p in enumerate(ps)]);r=N-nn
                assert np.all((ni>0)==(nn>0))
            else:ni=I;nn=N;r=np.zeros_like(N)
            assert np.array_equal(N,nn+r)
            for j,(seed,branch,k,i,n) in enumerate(ps):
                release[c,l,k]+=r[j];ri[c,l,k]+=i-ni[j];originRelease[seed]+=r[j]*A[c]
                if r[j]>0:freeTags[c][l].append((seed,stage*nc*2+c*2+l,k,0.,float(r[j])))
                if nn[j]>0:out[c][l].append((seed,c*2+l if stage==0 else branch,k,float(ni[j]),float(nn[j])))
    return out,release,ri,originRelease,targetRows,freeTags

def by_origin(P):
    o=collections.defaultdict(float)
    for c,L in enumerate(P):
        for ps in L:
            for seed,_,_,_,n in ps:o[seed]+=n*A[c]
    return o

def check_origin(initial,final,ground,release):
    a=by_origin(initial);b=by_origin(final);err=0.
    for k,n in a.items():err=max(err,abs(n-b.get(k,0)-ground.get(k,0)-release.get(k,0))/n)
    assert err<2e-12;return err,len(a)

def free_tags_move(P,x):
    out=empty();h=horizontal(x);ratio=x['mixMass'][:,None]/x['q0'][:,:,0];raw=0
    for c,L in enumerate(P):
        for l,ps in enumerate(L):
            ru=float(ratio[c,0] if l==0 else 1-ratio[c,1]);rl=1-ru
            for seed,branch,k,_,n in ps:
                for ll,frac in ((0,rl),(1,ru)):
                    if frac==0:continue
                    for d,w in h[c,ll]:
                        nn=n*frac*w;assert nn>0,('free count underflow',seed,branch,k,nn)
                        raw+=1
                        if raw>PACKET_CAP:raise ValueError('Q206 free tag cap; reject entire stage')
                        out[d][ll].append((seed,branch,k,0.,nn))
    return out

def append_tags(a,b):
    for c,L in enumerate(b):
        for l,ps in enumerate(L):a[c][l].extend(ps)
    return a

def check_free_tags(P,released):
    q=by_origin(P);assert set(q)=={k for k,v in released.items() if v>0}
    err=max((abs(q[k]-v)/v for k,v in released.items() if v>0),default=0.)
    assert err<2e-12;return err,len(q)

def free_step(u,x):
    u,_=K.transport_mix(u,x['mixMass'],x['q0'][:,:,0]);u,_=K.transport_face(u,x['faceF'],x['localQ'],m,x['dt']);assert np.all(u>=0);return u

def add_release(u,r):
    u=u.copy();u[:,:,:,0]+=r.reshape(nc,2,2,3).sum(axis=3);return u

def run(names,method):
    assert 1<=len(names)<=2, "Q206 bounded horizon only"
    history=[];P0=None;ground=collections.defaultdict(float);released=collections.defaultdict(float);P=None;u=None;Ng=None;freeTags=empty();previous=None
    for step,name in enumerate(names):
        x=T.detail(name);act=T.recover(name);f=sample(name)
        if step==0:P=P0=seeds(x);u=f['U0'].copy();Ng=f['Ng0'].copy();init=total(f['N0'])+total(u)+total(Ng)
        if previous is not None:
            assert np.array_equal(previous['q'],f['q0'])
        previous=f
        incoming=P;P,led=move(P,x);preI,preN=project(P)
        if step==0:
            parity={key:close(a,b) for key,a,b in [('I',preI,x['preI']),('N',preN,x['preN']),('fallI',led['fallI'],x['fallI']),('fallN',led['fallN'],x['fallN']),('groundI',led['groundI'],x['groundI']),('groundN',led['groundN'],x['groundN'])]};q=act['q'];pp=pressure(q);correction=None
        else:q,pp,correction=corrected_bank(name,x,act,P,led);parity=None
        u=free_step(u,x);freeTags=free_tags_move(freeTags,x);Ng+=led['groundN'];
        for k,v in led['originGround'].items():ground[k]+=v
        P,r,ri,orr,rows,tags=phase(P,q,pp,act,x['dt'],step,method,outside=step==0);postI,postN=project(P)
        freeTags=append_tags(freeTags,tags);assert count(freeTags)<=PACKET_CAP
        if step==0:
            mask=np.ones((nc,2),dtype=bool)
            for c,l in TARGET:mask[c,l]=False
            close(postI[mask],act['endI'][mask]);close(postN[mask],act['endN'][mask])
        u=add_release(u,r)
        # Shared finite W/H, vapor computed as difference of exact packet sum.
        vapor=q[:,:,5]-postI.sum(axis=2);assert np.all(vapor>=0)
        for row in rows:
            c,l=row['c'],row['l'];row.update(W=float(q[c,l,5]),H=float(q[c,l,4]-.5*np.dot(q[c,l,1:4],q[c,l,1:4])/q[c,l,0]),pressure=float(pp[c,l]),vaporBefore=float(q[c,l,5]-preI[c,l].sum()),vaporAfter=float(vapor[c,l]),pooledArchiveRelease=float(act['release'][c,l].sum()),previousTargetPacketCount=sum(1 for p in incoming[c][l] if p[1] in (637,487)))
            assert abs((row['vaporAfter']-row['vaporBefore'])-ri[c,l].sum())<=1e-15
        for k,v in orr.items():released[k]+=v
        residual=abs(total(postN)+total(u)+total(Ng)-init)/init;assert residual<2e-12
        originResidual,ns=check_origin(P0,P,ground,released);freeResidual,freeOrigins=check_free_tags(freeTags,released)
        # Whole moving active mantle budget; phase exchange is exactly its negative contribution to shared local vapor.
        inI,_=project(incoming);lhs=total(inI)-total(led['groundI'])-total(ri)-total(postI);assert abs(lhs)<2e-12*max(total(inI),1)
        history.append(dict(name=name,step=step,dt=float(x['dt']),inputPackets=count(incoming),transportedPackets=led['postMerge'],unmergedPaths=led['preMerge'],outputPackets=count(P),mergeRatioError=led['mergeRel'],projectionError=parity,bankCorrection=correction,targets=rows,groundKg=total(led['groundI']),groundCounts=total(led['groundN']),releasedAll=total(r),originCountResidual=originResidual,originCountChecked=ns,globalNResidual=residual,freeTagCount=count(freeTags),freeTagOriginResidual=freeResidual,freeTagOrigins=freeOrigins,globalIceResidualKg=lhs,activeMantleKg=total(postI),activeCount=total(postN),freeCount=total(u),groundCount=total(Ng),tracePacketCount=sum(1 for c,L in enumerate(P) for ps in L for p in ps if p[4]*A[c]<1)))
        print(method,name,'packets',count(P),'targets',[(a['c'],a['released'],a['eventsFromPriorTargets']) for a in rows],'origin',originResidual,flush=True)
    return history

def main():
    start=time.monotonic();a=run(['coarse-first'],'LSODA');b=run(['refined-first','refined-last'],'LSODA');c=run(['coarse-first'],'DOP853');d=run(['refined-first','refined-last'],'DOP853');out=dict(packetCap=PACKET_CAP,coarse=a,refined=b,coarseIndependent=c,refinedIndependent=d,wall=time.monotonic()-start,maxRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    (P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
