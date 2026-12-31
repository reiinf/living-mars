"""Simultaneous conservative strictly-undersaturated phase control, conditional on frozen actual W/H/P."""
from recover import *
from scipy.integrate import solve_ivp
import math
M=K.M
def bank(q,Pa,I,N,dt,method='LSODA',rtol=1e-9,atol=1e-12):
    W=float(q[5]);d=float(q[0]-W);H=float(q[4]-.5*np.dot(q[1:4],q[1:4])/q[0])
    I=np.array(I,float);N=np.array(N,float);initialI=I.copy();initialN=N.copy();times=np.full_like(N,-1.);released=np.zeros_like(N)
    assert np.all((I>0)==(N>0)) and I.sum()<=W
    # T is monotone increasing in ice in this domain. Max vapor saturation is at all ice gone.
    Smax=M.pv(Pa,d,W)/M.psat(M.temp(H,d,W,0.));assert Smax<1.
    t=0.;nfev=0
    while t<dt and np.any(N>0):
        ids=np.flatnonzero(N>0);old=I[ids].copy();ne=N[ids];base=K.CO*ne*K.R0**3;x=np.log1p(old/base)
        def amount(y):return np.where(y>=1,old,base*np.expm1(x*np.clip(y,0,1)))
        def rhs(_,y):
            i=amount(y);total=float(i.sum());T=M.temp(H,d,W,total)
            f=np.array([M.flux(T,Pa,d,W-total+v,v,n,K.R0,1.) for v,n in zip(i,ne)])
            assert np.all(f<0)
            return f/(x*(base+i))
        events=[]
        for j in range(len(ids)):
            def event(_,y,j=j):return y[j]
            event.terminal=True;event.direction=-1;events.append(event)
        sol=solve_ivp(rhs,(t,dt),np.ones(len(ids)),events=events,method=method,rtol=rtol,atol=atol)
        assert sol.success
        nfev+=sol.nfev;end=sol.y[:,-1];new=amount(end)
        hit=[j for j,ev in enumerate(sol.t_events) if len(ev)]
        for j in range(len(ids)):
            if j in hit:
                assert abs(end[j])<1e-7
                I[ids[j]]=0.;released[ids[j]]=N[ids[j]];times[ids[j]]=sol.t[-1];N[ids[j]]=0.
            else:
                assert end[j]>0. and new[j]>0.;I[ids[j]]=new[j]
        t=float(sol.t[-1])
    assert np.array_equal(initialN,N+released) and np.all(I<=initialI) and I.sum()<=W
    return dict(I=I,N=N,release=released,times=times,Smax=Smax,nfev=nfev)
def replay(x,c,l,Pa,dt,method='LSODA'):
    q=x['q'][c,l];I=x['I'][c,l];N=x['N'][c,l]
    a=bank(q,Pa,I,N,dt,method);b=bank(q,Pa,I,N,dt/2,method);cc=bank(q,Pa,b['I'],b['N'],dt/2,method)
    assert np.array_equal(a['release'], b['release']+cc['release'])
    err=float(np.max(abs(a['I']-cc['I'])));assert err<=max(I.max()*5e-7,1e-25)
    t=np.where(b['times']>=0,b['times'],np.where(cc['times']>=0,cc['times']+dt/2,-1.))
    assert np.max(abs(a['times']-t))<max(dt*1e-6,1e-9)
    return a,err,float(np.max(abs(a['times']-t)))
def main():
    out=[]
    for name in ['coarse-first','refined-first','refined-last']:
        x=recover(name);_,g=K.K138.geom(x['q'],z,K.p);pp=np.column_stack((g['Pb'],g['Pi']))
        dt=200. if name=='coarse-first' else 100.
        for c,l in [(318,1),(243,1),(319,1),(304,0),(300,0),(316,0)]:
            I=x['I'][c,l];N=x['N'][c,l]
            if not np.all((I>0)==(N>0)) or not np.any(N>0):continue
            q=x['q'][c,l];Pa=float(pp[c,l]);W=q[5];d=q[0]-W;H=q[4]-.5*np.dot(q[1:4],q[1:4])/q[0]
            if M.pv(Pa,d,W)/M.psat(M.temp(H,d,W,0.))>=1.:continue
            a,err,terr=replay(x,c,l,Pa,dt);b,_,_=replay(x,c,l,Pa,dt,'DOP853')
            assert np.array_equal(a['release'],b['release'])
            assert np.max(abs(a['I']-b['I']))<=max(I.max()*5e-7,1e-25)
            row=dict(name=name,cell=c,layer=l,dt=dt,Pa=Pa,Smax=a['Smax'],I=I.tolist(),N=N.tolist(),archiveRelease=x['release'][c,l].tolist(),archiveTimes=x['eventTime'][c,l].tolist(),jointRelease=a['release'].tolist(),jointTimes=a['times'].tolist(),fixedBankSplitMantleError=err,fixedBankSplitEventError=terr,independentSolverMantleError=float(np.max(abs(a['I']-b['I']))),independentSolverEventError=float(np.max(abs(a['times']-b['times']))))
            out.append(row);print(name,c,l,'archive',sum(row['archiveRelease']),'joint',sum(row['jointRelease']), 'err',terr,row['independentSolverEventError'],flush=True)
    (P/'joint.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
