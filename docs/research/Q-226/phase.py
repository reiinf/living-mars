"""Dense strict undersaturated phase with component-only dense root evaluation.
Uses same finite bank/RHS as Q212, LSODA; fallback terminal phase for nonstrict.
"""
from pathlib import Path
import math,sys,importlib.util
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
D=Path(__file__).resolve().parent.parent
sp=importlib.util.spec_from_file_location('q226_terminal',D/'Q-212/phase.py');base=importlib.util.module_from_spec(sp);sp.loader.exec_module(base)
def bank(M,K,q,Pa,I,N,dt,method='LSODA',rtol=2e-9,atol=2e-11):
    W=float(q[5]);d=float(q[0]-W);H=float(q[4]-.5*np.dot(q[1:4],q[1:4])/q[0])
    Smax=M.pv(Pa,d,W)/M.psat(M.temp(H,d,W,0.))
    if Smax>=1:return base.bank(M,K,q,Pa,I,N,dt,method,rtol,atol)
    I=np.array(I,float);N=np.array(N,float);i0=I.copy();n0=N.copy()
    assert np.all((I>0)==(N>0)) and sum(I)<=W
    S0=M.pv(Pa,d,W-I.sum())/M.psat(M.temp(H,d,W,I.sum()))
    b=K.CO*N*K.R0**3;x=np.log1p(I/b);assert np.all(x>0)
    R0=K.R0**3
    def amount(y):return b*np.expm1(x*np.maximum(y,0.))
    minV=W-I.sum();maxI=I.sum()
    def temp(i):
        aa=i*M.p.Rv*.00728332;bb=M.p.cp*d+M.p.cpv*W-i*M.p.Rv*3.53068
        cc=W*(M.p.vapour_offset+M.p.href)-H-i*M.p.Rv*5723.265
        T=-2*cc/(bb+math.sqrt(bb*bb-4*aa*cc))
        assert 155<=T<=273.16 and abs(M.h(T,d,W,i)-H)<=1e-6
        return T
    def rhs(t,y):
        nonlocal minV,maxI
        ice=amount(y);i=float(ice.sum());assert 0<=i<=W
        V=W-i;minV=min(minV,V);maxI=max(maxI,i)
        T=temp(i);r=np.cbrt(R0+ice/(K.CO*N))
        delta=M.pv(Pa,d,V)-M.psat(T)*np.exp(2*M.SIGMA/(M.RHO*M.p.Rv*T*r));D=M.D0*(T/273.15)**1.5*M.PREF/Pa
        kinetic=4*math.pi*r*r/math.sqrt(2*math.pi*M.p.Rv*T);diffusion=4*math.pi*r*D/(M.p.Rv*T);f=N*delta/(1/kinetic+1/diffusion);assert np.all(f<0)
        return f/(x*(b+ice))
    sol=solve_ivp(rhs,(0.,dt),np.ones(len(I)),method=method,rtol=rtol,atol=atol,dense_output=True);assert sol.success
    end=sol.y[:,-1];new=amount(end);time=np.full_like(N,-1.);rel=np.zeros_like(N)
    for j in np.flatnonzero(end<=0):
        k=int(np.flatnonzero(sol.y[j]<=0)[0]);assert k>0
        lo,hi=sol.t[k-1:k+1]
        if method=='LSODA':
            ip=sol.sol.interpolants[k-1]
            # LsodaDenseOutput._call_impl is dot(yh, ((t - self.t)/h)^p).
            # Evaluate the one component and polynomial order, not the whole n-vector.
            fn=lambda t: float(np.dot(ip.yh[j],((t-ip.t)/ip.h)**ip.p))
        else:fn=lambda t:sol.sol(t)[j]
        # At segment boundaries the piecewise choice differs at most by
        # floating roundoff; require a valid sign bracket, fallback to original
        # exact full-vector dense evaluation if a rounding discrepancy.
        if fn(lo)*fn(hi)>0:fn=lambda t:sol.sol(t)[j]
        tt=brentq(fn,lo,hi,xtol=5e-14,rtol=4*np.finfo(float).eps)
        time[j]=tt;new[j]=0.;rel[j]=N[j];N[j]=0.
    assert np.array_equal(n0,N+rel) and np.all(new<=i0*(1+1e-14)) and new.sum()<=W and np.all((new>0)==(N>0))
    return dict(I=new,N=N,release=rel,times=time,Smax=Smax,S0=S0,nfev=sol.nfev,minV=minV,maxI=maxI)
