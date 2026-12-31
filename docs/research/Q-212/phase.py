"""Finite conditional signed phase for extant cohorts, frozen bulk W,H,P.
No activation; all positive mass/count and event roots explicit."""
import numpy as np, math
from scipy.integrate import solve_ivp

def bank(M,K,q,Pa,I,N,dt,method='LSODA',rtol=2e-9,atol=2e-11):
    W=float(q[5]);d=float(q[0]-W);H=float(q[4]-.5*np.dot(q[1:4],q[1:4])/q[0])
    I=np.array(I,float);N=np.array(N,float);i0=I.copy();n0=N.copy()
    assert np.all((I>0)==(N>0)) and I.sum()<=W and Pa>0
    Smax=M.pv(Pa,d,W)/M.psat(M.temp(H,d,W,0.));S0=M.pv(Pa,d,W-I.sum())/M.psat(M.temp(H,d,W,I.sum()))
    times=np.full_like(N,-1.);rel=np.zeros_like(N);t=0.;nfev=0;minV=W-I.sum();maxI=I.sum()
    while t<dt and np.any(N>0):
        ids=np.flatnonzero(N>0);old=I[ids].copy();ne=N[ids];base=K.CO*ne*K.R0**3
        # A log radius transform for both growth and shrinkage; normalise each initial positive mantle to 1.
        x=np.log1p(old/base);assert np.all(x>0) and np.all(np.isfinite(x))
        def amount(y):
            return base*np.expm1(x*np.maximum(y,0))
        def rhs(_,y):
            nonlocal minV,maxI
            i=amount(y);total=float(i.sum())
            # Strictly finite boundary: W conserved, no evaporated mass sent outside. Trial
            # solver states beyond W are rejected rather than clipped into an accepted state.
            if not (0<=total<=W*(1+1e-12)):raise ValueError(('finite stock trial',total,W))
            V=max(0.,W-total);minV=min(minV,V);maxI=max(maxI,total)
            T=M.temp(H,d,W,total);r=np.cbrt(K.R0**3+i/(K.CO*ne))
            delta=M.pv(Pa,d,V)-M.psat(T)*np.exp(2*M.SIGMA/(M.RHO*M.p.Rv*T*r))
            D=M.D0*(T/273.15)**1.5*M.PREF/Pa
            kinetic=4*math.pi*r*r/math.sqrt(2*math.pi*M.p.Rv*T);diffusion=4*math.pi*r*D/(M.p.Rv*T)
            f=ne*delta/(1/kinetic+1/diffusion)
            if Smax<1.:assert (f<0).all()
            return f/(x*(base+i))
        events=[]
        for j in range(len(ids)):
            def event(_,y,j=j):return y[j]
            event.terminal=True;event.direction=-1;events.append(event)
        sol=solve_ivp(rhs,(t,dt),np.ones(len(ids)),events=events,method=method,rtol=rtol,atol=atol)
        assert sol.success
        nfev+=sol.nfev;end=sol.y[:,-1];new=amount(end)
        hit=[j for j,ev in enumerate(sol.t_events) if len(ev)]
        # Roots coincident to floating-point tolerance may not all be reported as terminal.
        # Avoid threshold clipping: only explicitly crossed nonpositive coordinates (if
        # numerically simultaneous) may be zero; positive survivors remain.
        hit=sorted(set(hit)|set(np.flatnonzero(end<=0.)))
        for j in range(len(ids)):
            if j in hit:
                assert abs(end[j])<1e-7
                I[ids[j]]=0.;rel[ids[j]]=N[ids[j]];times[ids[j]]=sol.t[-1];N[ids[j]]=0.
            else:
                assert end[j]>0. and new[j]>0.;I[ids[j]]=new[j]
        t=float(sol.t[-1])
    assert np.array_equal(n0,N+rel) and np.all(I>=0) and I.sum()<=W and np.all((I>0)==(N>0))
    if Smax<1.:assert np.all(I<=i0*(1+1e-14))
    return dict(I=I,N=N,release=rel,times=times,Smax=Smax,S0=S0,nfev=nfev,minV=minV,maxI=maxI)
