"""Independent reverse donor projection, per-origin conservation and sampled scalar ODE.
The full reference and compressed candidate have separately traced entire two-step paths."""
from pathlib import Path
import math,collections,sys,json
import numpy as np
from scipy.integrate import solve_ivp
P=Path(__file__).resolve().parent;D=P.parent
sys.path.insert(0,str(D/'Q-200'));import packets as Q
# explicitly import Q206 and Q212 under distinct names
import importlib.util
def load(name,p):
    sp=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);return m
X=load('q212_q206',D/'Q-206/run.py')
J=load('q212_q200joint',D/'Q-200/joint.py')
A=Q.m.area;K=X.K;counts=0;worst=collections.defaultdict(float)
def ck(v):
    global counts
    assert bool(v);counts+=1
def close(a,b,k,tol=3e-12,scale=1e-250):
    err=abs(a-b)/max(abs(a),abs(b),scale);worst[k]=max(worst[k],err);ck(err<=tol)
def read(name,kind):
    r=json.load(open(P/f'lsoda-{kind}-{name}.json'));a=np.concatenate([np.load(P/p)['rows'] for p in r['files']])
    ck(a.shape[1]==10);return r,a
def opening(x):
    return {(c,l):{((c*2+l)*6+k,-1,k):(x['openingI'][c,l,k],x['openingN'][c,l,k]) for k in range(6) if x['openingN'][c,l,k]>0} for c in range(X.nc) for l in range(2)}
def rowdict(a,after=False,first=True):
    d=collections.defaultdict(dict)
    for c,l,seed,branch,k,i,n,fi,fn,t in a:
        c,l,seed,branch,k=map(int,(c,l,seed,branch,k));key=(seed,c*2+l if after and first else branch,k)
        if after and fn==0.:continue
        ck(key not in d[c,l]);d[c,l][key]=(fi,fn) if after else (i,n)
    return d
def backward(x,prior):
    expected=collections.defaultdict(dict);ground=collections.defaultdict(float);massGround=0.;massFall=0.
    # independent donor projection: for each receiving bank, list horizontal donors and
    # reconstruct local vertical/settling fractions in those donors.
    for l in (0,1):
        f=x['faceF'][:,l];don=np.where(f>=0,Q.m.l,Q.m.r);rec=np.where(f>=0,Q.m.r,Q.m.l);co=x['dt']*abs(f)/x['localQ'][don,l,0]
        for c in range(X.nc):
            inc={c:1.-float(co[don==c].sum())/A[c]}
            for e in np.flatnonzero(rec==c):
                d=int(don[e]);inc[d]=inc.get(d,0.)+float(co[e]/A[c])
            for d,h in inc.items():
                a,b=x['mixMass'][d]/x['q0'][d,:,0];ff=x['fallFrac'][d];gf=x['groundFrac'][d]
                v=(a*(1-ff),(1-b)*(1-ff)) if l==1 else ((1-a+a*ff)*(1-gf),(b+(1-b)*ff)*(1-gf))
                for ll in (0,1):
                    for key,(i,n) in prior.get((d,ll),{}).items():
                        k=key[2];w=h*v[ll][k]
                        if w==0:continue
                        ck(w>0 and key not in expected[c,l]);expected[c,l][key]=(i*w,n*w)
    # Ground ledger computed from individual source and independent vertical mixing formulas.
    for (c,l),ps in prior.items():
        a,b=x['mixMass'][c]/x['q0'][c,:,0];ff=x['fallFrac'][c];gf=x['groundFrac'][c]
        for (seed,branch,k),(i,n) in ps.items():
            upper=a if l==0 else 1.-b;f=upper*ff[k];g=(1-upper+f)*gf[k]
            massGround+=i*g*A[c];massFall+=i*f*A[c];ground[seed]+=n*g*A[c]
    return expected,ground,massGround,massFall
def reconstruct(a):
    d=X.empty()
    for c,l,seed,branch,k,i,n,fi,fn,t in a:
        if fn>0:
            c,l,seed,branch,k=map(int,(c,l,seed,branch,k));d[c][l].append((seed,c*2+l,k,fi,fn))
    return d
def by_origin(d):
    out=collections.defaultdict(float)
    for (c,l),ps in d.items():
        for (s,b,k),(i,n) in ps.items():out[s]+=n*A[c]
    return out
def reference_growth(q,Pa,I,N,dt):
    # independent raw mass as scaled amount, scalar M flux; valid here because all six
    # actual growing banks never deplete any packet, finite water remains strictly positive.
    W=float(q[5]);d=float(q[0]-W);H=float(q[4]-.5*np.dot(q[1:4],q[1:4])/q[0]);M=K.M
    def fun(t,y):
        ice=I*y;tot=float(ice.sum());ck(np.all(ice>=0) and tot<=W)
        T=M.temp(H,d,W,tot)
        return np.asarray([M.flux(T,Pa,d,W-tot+a,a,n,K.R0,1.) for a,n in zip(ice,N)])/I
    sol=solve_ivp(fun,(0.,dt),np.ones(len(I)),method='DOP853',rtol=3e-10,atol=2e-12);ck(sol.success and np.all(sol.y[:,-1]>0))
    return I*sol.y[:,-1]
def stage(name,kind,prior=None,old=None,initial=None,ground=None,released=None,sample=False):
    r,a=read(name,kind);x=Q.detail(name);act=Q.recover(name)
    if prior is None:
        prior=opening(x);initial=by_origin(prior);ground=collections.defaultdict(float);released=collections.defaultdict(float)
    exp,g,gm,fm=backward(x,prior);obs=rowdict(a)
    for k in set(exp)|set(obs):
        ck(set(exp.get(k,{}))==set(obs.get(k,{})))
        for key,(i,n) in obs.get(k,{}).items():
            e=exp[k][key];close(i,e[0],'reverseMantle');close(n,e[1],'reverseN')
    close(r['groundKg'],gm,'groundMass',tol=1e-12)
    for seed,n in g.items():ground[seed]+=n
    bankTotals=collections.defaultdict(lambda:[[],[],[]]);ri=collections.defaultdict(float)
    for c,l,seed,branch,k,i,n,fi,fn,t in a:
        ck(i>0 and n>0 and fi>=0 and fn>=0 and t>=-1)
        ck((fi>0)==(fn>0) and (fn==n or fn==0.) and (fn==0.)==(t>=0.))
        if t>=0:ck(t<=x['dt'])
        bankTotals[int(c),int(l)][0].append(i);bankTotals[int(c),int(l)][1].append(fi);bankTotals[int(c),int(l)][2].append(n-fn)
        released[int(seed)]+=(n-fn)*A[int(c)]
    allrelease=0.
    for row in r['banks']:
        c,l=row['c'],row['l'];i,fi,re=map(math.fsum,bankTotals[c,l]);close(i,row['mantleInitial'],'bankIce');close(fi,row['mantleFinal'],'bankIce');close(re,row['released'],'bankRelease')
        close(row['W'],row['vaporAfter']+fi,'waterBank',scale=1e-20);close(row['W'],row['vaporBefore']+i,'waterBank',scale=1e-20)
        if row['Smax']<1:ck(fi<=i*(1+1e-12))
        allrelease+=re*A[c]
    close(r['releasedAll'],allrelease,'releasedAll')
    after=rowdict(a,after=True,first=old is None)
    by=by_origin(after)
    for seed,n in initial.items():close(n,by.get(seed,0.)+ground.get(seed,0.)+released.get(seed,0.),'originN')
    if sample:
        # Exact second-phase corrected bulk reconstructed using prior post-phase packet values.
        if old is None:q=act['q'];pp=X.pressure(q)
        else:
            packs,replayled=X.move(reconstruct(old),x,cap=100000);q,pp,_=X.corrected_bank(name,x,act,packs,replayled)
        # 6 growing banks + 5 strongest/relevant strict releases + deterministic 2 quiet banks.
        growing=[(b['c'],b['l']) for b in r['banks'] if b['Smax']>=1]
        top=sorted([b for b in r['banks'] if b['Smax']<1],key=lambda b:A[b['c']]*b['released'],reverse=True)[:5]
        pick=growing+[(b['c'],b['l']) for b in top]+[(22,1),(319,1)]
        for c,l in dict.fromkeys(pick):
            rows=a[(a[:,0]==c)&(a[:,1]==l)];I,N=rows[:,5],rows[:,6]
            if not len(rows):continue
            if (c,l) not in growing:
                sol=J.bank(q[c,l],pp[c,l],I,N,x['dt'],'DOP853',rtol=2e-10,atol=2e-12)
                for j,p in enumerate(rows):
                    ck(sol['N'][j]==p[8]);e=abs(sol['times'][j]-p[9]);worst['eventSeconds']=max(worst['eventSeconds'],e);ck(e<3e-5)
                    e=abs(sol['I'][j]-p[7])/p[5];worst['sampleMantleRelativeInitial']=max(worst['sampleMantleRelativeInitial'],e);ck(e<3e-7)
            else:
                sol=reference_growth(q[c,l],pp[c,l],I,N,x['dt']);ck(np.array_equal(rows[:,8],N))
                for j,p in enumerate(rows):
                    e=abs(sol[j]-p[7])/max(p[5],sol[j]);worst['sampleGrowthRelative']=max(worst['sampleGrowthRelative'],e);ck(e<3e-7)
            print('sample',name,c,l,flush=True)
    print(kind,name,'reverse+origin',counts,flush=True)
    return a,after,initial,ground,released

def compare():
    out=[]
    for name in ['coarse-first','refined-first','refined-last']:
        r,a=read(name,'full');s,b=read(name,'merged')
        rr={(v['c'],v['l']):v for v in r['banks']};ss={(v['c'],v['l']):v for v in s['banks']}
        maxRel=0.;L1=0.;mL1=0.;releases=[];releaseSupportDiff=0;packetSupportDiff=0;packetIDsMissing=0;maxLocalMantle=0.
        for c,l in set(rr)|set(ss):
            p=rr.get((c,l),{});q=ss.get((c,l),{});n=p.get('released',0.);nn=q.get('released',0.)
            L1+=abs(nn-n)*A[c];mL1+=abs(q.get('mantleFinal',0)-p.get('mantleFinal',0))*A[c]
            if n>0 or nn>0:
                releases.append((abs(nn-n)*A[c],c,l,n,nn));maxRel=max(maxRel,abs(nn-n)/max(n,nn));releaseSupportDiff+=int((n>0)!=(nn>0))
            mf=p.get('mantleFinal',0);mg=q.get('mantleFinal',0);maxLocalMantle=max(maxLocalMantle,abs(mf-mg)/max(mf,mg,1e-300))
        ap={tuple(z[:5]):z[8]>0 for z in a};bp={tuple(z[:5]):z[8]>0 for z in b};packetIDsMissing=len(set(ap)^set(bp));packetSupportDiff=int(sum(ap[k]!=bp[k] for k in set(ap)&set(bp)))
        out.append(dict(name=name,fullRelease=r['releasedAll'],compressedRelease=s['releasedAll'],releaseMapL1Relative=L1/max(r['releasedAll'],1e-300),maxReleaseBank=sorted(releases,reverse=True)[:5],mantleMapL1Relative=mL1/r['activeMantleKg'],fullGroups=r['compression']['groups'],compressedGroups=s['compression']['groups'],actualRadiusBound=s['compression']['maxRadiusSpread'],actualInitialAreaError=s['compression']['maxInitialAreaError'],actualInitialFluxError=s['compression']['maxInitialFluxErrorScaled'],maxLocalReleaseRelative=maxRel,maxLocalMantleRelative=maxLocalMantle,releaseSupportDiff=releaseSupportDiff,packetIDsMissing=packetIDsMissing,packetSupportDiff=packetSupportDiff,compressedAccepted=L1/max(r['releasedAll'],1e-300)<.002 and mL1/r['activeMantleKg']<.002 and maxRel<.02 and maxLocalMantle<.02 and releaseSupportDiff==0 and packetIDsMissing==0 and packetSupportDiff==0))
    return out
if __name__=='__main__':
    for kind in ['full','merged']:
        stage('coarse-first',kind,sample=kind=='full' and '--static' not in sys.argv)
        a,prev,ini,g,r=stage('refined-first',kind,sample=kind=='full' and '--static' not in sys.argv)
        stage('refined-last',kind,prev,a,ini,g,r,sample=kind=='full' and '--static' not in sys.argv)
    # Cell257 independent dual solver known exact original endpoint. Per-bank alternatives
    # on separately frozen states cannot be summed into a release trajectory.
    cells=json.load(open(P/'cell257.json'))
    for run in cells:
        ck(run['exactEndpoint'])
        for b in run['banks']:
            p=b['pooled'];s=b['split'];t=b['control']
            ck(s['remainingN']==t['remainingN']);ck(p['released']==b['actualPooledReleased'])
            close(sum(s['openingN']),sum(p['openingN']),'cell257N');close(sum(s['openingIce']),sum(p['openingIce']),'cell257I')
            for m1,m2 in zip(s['time'],t['time']):ck(abs(m1-m2)<1e-5)
    stats=compare()
    report=dict(checks=counts,worst=dict(worst),compression=stats,cell257Runs=len(cells),cell257Banks=sum(len(r['banks']) for r in cells))
    if '--static' not in sys.argv:(P/'verification.json').write_text(json.dumps(report,indent=2,allow_nan=False,default=lambda x:x.item())+'\n')
    print(json.dumps(report,indent=2,default=lambda x:x.item()))
