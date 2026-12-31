"""Finite conditional source-cohort trace over Q192 or actual 50s pooled carrier.
Merge only same-origin similar I/N outside protected dominant seed; no clipping or positive cutoff.
"""
from pathlib import Path
import math,collections,sys,json,time,resource,importlib.util
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent;CARRIER_DIR=P
from carrier import T,K,m,z,A,load as load50
def imp(name,p):
    sp=importlib.util.spec_from_file_location(name,p);x=importlib.util.module_from_spec(sp);sp.loader.exec_module(x);return x
X=imp('q220_q206',D/'Q-206/run.py');Fast=imp('q220_fast',D/'Q-212/phase_fast.py')
nc=m.n;TARGET=895;TOL=.002;CAP=600000
def read(n):
    x=T.detail(n);act=T.recover(n);uf,ug=X.unit_energy(n,x);f=X.sample(n)
    return x,act,uf,ug,f
def flat(Ps):
    return np.asarray([(c,l,s,b,k,i,n)for c,L in enumerate(Ps)for l,ps in enumerate(L)for s,b,k,i,n in ps],float).reshape(-1,7)
def same_origin_group(Ps,tol=TOL):
    out=X.empty();maxRatio=0.;areaError=0.;merges=0;number=0
    for c,L in enumerate(Ps):
        for l,ps in enumerate(L):
            groups=collections.defaultdict(list)
            for s,b,k,i,n in ps:
                # The protected seed has an independent history per path.
                groups[s,k,b if s==TARGET else -1].append((s,b,k,i,n))
            for key,gg in groups.items():
                gg.sort(key=lambda t:t[3]/t[4]);start=0
                while start<len(gg):
                    a=gg[start][3]/gg[start][4];end=start+1
                    while end<len(gg) and gg[end][3]/gg[end][4]<=a*(1+tol):end+=1
                    gr=gg[start:end];ii=math.fsum(t[3]for t in gr);nn=math.fsum(t[4]for t in gr);assert ii>0 and nn>0
                    if len(gr)>1:
                        maxRatio=max(maxRatio,gr[-1][3]/gr[-1][4]/a-1)
                        area0=math.fsum(t[4]*(K.R0**3+t[3]/K.CO/t[4])**(2/3)for t in gr)
                        area1=nn*(K.R0**3+ii/K.CO/nn)**(2/3);areaError=max(areaError,abs(area0-area1)/area0);merges+=len(gr)-1
                    s,b,k,_,_=gr[0];out[c][l].append((s,number,k,ii,nn));number+=1
                    start=end
    return out,dict(merged=merges,maxRatioSpread=maxRatio,maxAreaError=areaError,count=number)
def free_move(tags,x):
    h=X.horizontal(x);ratio=x['mixMass'][:,None]/x['q0'][:,:,0];d=[[collections.defaultdict(float) for _ in range(2)] for _ in range(nc)]
    for c,L in enumerate(tags):
        for l,ps in enumerate(L):
            up=float(ratio[c,0] if l==0 else 1-ratio[c,1])
            for s,k,n in ps:
                for ll,f in [(0,1-up),(1,up)]:
                    if f==0:continue
                    for dest,w in h[c,ll]:
                        nn=n*f*w;assert nn>0
                        d[dest][ll][s,k]+=nn
    return d
def release_phase(Ps,q,p,dt):
    out=X.empty();rels=[[collections.defaultdict(float)for _ in range(2)]for _ in range(nc)]
    rows=[];stats=dict(groups=0,banks=0,maxRadiusSpread=0.,maxInitialAreaError=0.,nfev=0);release=np.zeros((nc,2,6));event=0
    for c,L in enumerate(Ps):
        for l,ps in enumerate(L):
            if not ps:continue
            i=np.array([v[3]for v in ps]);n=np.array([v[4]for v in ps]);bins=np.array([v[2]for v in ps]);seed=np.array([v[0]for v in ps]);ratio=i/n;grp=[]
            for k in range(6):
                ids=np.flatnonzero((bins==k)&(seed!=TARGET));ids=ids[np.argsort(ratio[ids])]
                while len(ids):
                    u=np.searchsorted(ratio[ids],ratio[ids[0]]*(1+TOL),side='right');grp.append(ids[:u]);ids=ids[u:]
            grp+= [np.array([j]) for j in np.flatnonzero(seed==TARGET)]
            I=np.array([math.fsum(i[g]) for g in grp]);N=np.array([math.fsum(n[g]) for g in grp])
            stats['groups']+=len(grp);stats['banks']+=1
            r=np.cbrt(K.R0**3+i/(K.CO*n));rr=np.cbrt(K.R0**3+I/(K.CO*N))
            for g,r0 in zip(grp,rr):stats['maxRadiusSpread']=max(stats['maxRadiusSpread'],float(np.max(abs(r[g]-r0)/r0)))
            aa=n@(r*r);bb=N@(rr*rr);stats['maxInitialAreaError']=max(stats['maxInitialAreaError'],abs(aa-bb)/aa)
            b=Fast.bank(K.M,K,q[c,l],p[c,l],I,N,dt,'LSODA');stats['nfev']+=b['nfev']
            fi=np.empty_like(i);fn=np.empty_like(n);tm=np.empty_like(n)
            for j,g in enumerate(grp):
                if len(g)==1:fi[g]=b['I'][j];fn[g]=b['N'][j]
                else:fi[g]=b['I'][j]*n[g]/N[j];fn[g]=n[g] if b['N'][j]>0 else 0.
                tm[g]=b['times'][j]
            assert np.all((fi>0)==(fn>0)) and np.all(fn<=n)
            for j,(s,br,k,ii,nn) in enumerate(ps):
                rel=nn-fn[j];release[c,l,k]+=rel
                if rel>0:rels[c][l][s,k]+=rel;event+=1
                if fn[j]>0:out[c][l].append((s,br,k,float(fi[j]),float(fn[j])))
                rows.append((c,l,s,br,k,ii,nn,fi[j],fn[j],tm[j]))
    stats['events']=event
    return out,rels,release,np.array(rows),stats
def origin_arr(Ps):
    a=np.zeros(3840)
    for c,L in enumerate(Ps):
        for ps in L:
            for s,br,k,i,n in ps:a[s]+=n*A[c]
    return a
def origin_free(d):
    a=np.zeros(3840)
    for c,L in enumerate(d):
        for ps in L:
            for (s,k),n in ps.items():a[s]+=n*A[c]
    return a
def corrected(x,act,packets,led,uf,ug,prev):
    # Previous bulk perturbation transported as passive conserved q8 stock using archived
    # vertical and horizontal donor maps. No independent dry pressure-work/radiation/ground-vapour feedback.
    delta,_=K.transport_mix(prev,x['mixMass'],x['q0'][:,:,0]);vf=led['fallI'].sum(axis=1)-x['fallI'].sum(axis=1);vg=led['groundI'].sum(axis=1)-x['groundI'].sum(axis=1)
    dp=uf*vf[:,None];dg=ug*vg[:,None];delta[:,0]+=dp-dg;delta[:,1]-=dp
    delta,_=K.transport_face(delta,x['faceF'],x['localQ'],m,x['dt'])
    q=act['q'].copy()+delta;ii,_=X.project(packets);q[:,:,6]=q[:,:,5]-ii.sum(axis=2);assert np.all(q[:,:,6]>=0)
    # q6 a reconstructed diagnostic, not stored as independently carried bulk stock.
    delta[:,:,6:]=0.
    for j in [0,4,5]:
        lhs=np.longdouble(A)@delta[:,:,j].sum(axis=1).astype(np.longdouble);rhs=np.longdouble(A)@prev[:,:,j].sum(axis=1).astype(np.longdouble)-np.longdouble(A)@dg[:,j].astype(np.longdouble)
        scale=max(1.,abs(lhs),abs(rhs),float(A@np.abs(dg[:,j])))
        assert abs(lhs-rhs)<2e-10*scale
    p=X.pressure(q)
    return q,p,delta,dict(groundDeltaKg=X.total(vg),maxLayerWaterDelta=float(abs(delta[:,:,5]).max()),maxLayerEnergyDelta=float(abs(delta[:,:,4]).max()),maxPressureChangePa=float(np.max(abs(p-X.pressure(act['q'])))))
def save_rows(tag,rows):
    files=[]
    for j in range(0,len(rows),6500):
        p=P/f'{tag}-{j//6500}.npz';np.savez_compressed(p,rows=rows[j:j+6500]);assert p.stat().st_size<800000;files.append(p.name)
    return files
def main(mode):
    names=['coarse-first'] if mode=='coarse' else ['refined-first','refined-last'] if mode=='refined' else [1,2,3,4];history=[];ps=None;ground=np.zeros(3840);free=X.empty();prev=np.zeros((nc,2,8));released=np.zeros(3840);rmap=np.zeros((nc,2));initial=None
    for step,name in enumerate(names):
        if mode=='fine':
            # Wait for independently accepted actual carrier only, never extrapolate a missing day.
            st=time.monotonic()
            while True:
                try:
                    if len(json.load(open(CARRIER_DIR/'carrier.json'))['steps'])>=name:break
                except (FileNotFoundError,json.JSONDecodeError):pass
                if time.monotonic()-st>600:raise TimeoutError('missing accepted actual 50 s carrier')
                time.sleep(2.)
            x,act,uf,ug,f=load50(name)
        else:x,act,uf,ug,f=read(name)
        if ps is None:ps=X.seeds(x);initial=origin_arr(ps)
        old=ps
        ps,led=X.move(ps,x,cap=CAP)
        if step==0:
            preI,preN=X.project(ps);X.close(preI,x['preI']);X.close(preN,x['preN'])
        ps,comp=same_origin_group(ps)
        q,p,prev,delta=corrected(x,act,ps,led,uf,ug,prev)
        d=free_move(free,x)
        for k,v in led['originGround'].items():ground[k]+=v
        ps,rr,rel,rows,stats=release_phase(ps,q,p,x['dt'])
        for c in range(nc):
            for l in range(2):
                for key,n in rr[c][l].items():d[c][l][key]+=n;released[key[0]]+=n*A[c]
        free=[[[ (s,k,n)for (s,k),n in ps1.items()]for ps1 in L]for L in d]
        active=origin_arr(ps);fre=origin_free(d);den=np.maximum(initial,1e-250);er=float(np.max(abs(active+ground+fre-initial)/den));ferr=float(np.max(abs(fre-released)/den))
        assert er<2e-11 and ferr<2e-11
        ri=X.total(rows[:,5]-rows[:,7]) if False else float(np.sum((rows[:,5]-rows[:,7])*A[rows[:,0].astype(int)],dtype=np.longdouble))
        ii,_=X.project(old);fi,_=X.project(ps);massres=X.total(ii)-X.total(led['groundI'])-ri-X.total(fi);assert abs(massres)<2e-11*max(X.total(ii),1.)
        tag=f'{mode}-stage{step+1}'
        # Archive all group identities and accepted finite q/p/opening; count per-source ledger.
        files=save_rows(tag,rows)
        np.savez_compressed(P/f'{tag}-bank.npz',q=q,p=p,bulkDelta=prev,active=active,ground=ground,free=fre,initial=initial,released=released,releaseMap=rel.sum(axis=2),groundI=led['groundI'],groundN=led['groundN'])
        rmap+=rel.sum(axis=2)
        row=dict(step=step+1,name=name,dt=x['dt'],incoming=X.count(old),unmergedPaths=led['preMerge'],transported=led['postMerge'],compression=comp,phase=stats,output=X.count(ps),stageRelease=X.total(rel),cumulativeRelease=float(math.fsum(released)),targetRelease=float(released[TARGET]),targetActive=float(active[TARGET]),targetGround=float(ground[TARGET]),allOriginResidual=er,freeOriginResidual=ferr,groundKg=X.total(led['groundI']),mantleResidualKg=massres,activeMantleKg=X.total(fi),bulkCorrection=delta,tracePackets=sum(1 for c,L in enumerate(ps)for ps1 in L for k,b,k1,i,n in ps1 if n*A[c]<1),files=files,bank=f'{tag}-bank.npz')
        history.append(row);(P/f'{mode}.json').write_text(json.dumps(history,indent=2,allow_nan=False)+'\n')
        print(mode,step+1,'packets',row['transported'],'merged',comp['count'],'phasevars',stats['groups'],'targetrelease',row['targetRelease'],'global',row['cumulativeRelease'],flush=True)
if __name__=='__main__':main(sys.argv[1])
