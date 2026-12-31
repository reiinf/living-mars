"""Unmerged DOP853 oracle: same Q212 RHS and dense interpolation per accepted
step, without retaining full trajectory. Growing case uses actual Q212 fallback.
"""
import math,time,resource
import numpy as np
from scipy.integrate import DOP853
from scipy.optimize import brentq
MAX_RAW=10000;MAX_STEPS=150000;MAX_RHS=2500000;RSS_KIB=650000
def guard():
    if resource.getrusage(resource.RUSAGE_SELF).ru_maxrss>RSS_KIB:raise MemoryError("raw oracle RSS cap")
def bank(M,K,q,Pa,I,N,dt,terminal,rtol=3e-10,atol=2e-12):
    if len(I)>MAX_RAW:raise ValueError("raw oracle path cap")
    guard()
    W=float(q[5]);d=float(q[0]-W);H=float(q[4]-.5*np.dot(q[1:4],q[1:4])/q[0])
    Smax=M.pv(Pa,d,W)/M.psat(M.temp(H,d,W,0.))
    if Smax>=1:
        out=terminal.bank(M,K,q,Pa,I,N,dt,'DOP853',rtol,atol);guard()
        if out['nfev']>MAX_RHS:raise ValueError("oracle RHS cap")
        out.update(steps=None,storedDenseHistories=None,fallback=True);return out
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
        kinetic=4*math.pi*r*r/math.sqrt(2*math.pi*M.p.Rv*T);diffusion=4*math.pi*r*D/(M.p.Rv*T)
        f=N*delta/(1/kinetic+1/diffusion);assert np.all(f<0)
        return f/(x*(b+ice))
    solver=DOP853(rhs,0.,np.ones(len(I)),dt,rtol=rtol,atol=atol)
    times=np.full_like(N,-1.);rel=np.zeros_like(N);steps=0
    while solver.status=='running':
        lo=float(solver.t);left=solver.y.copy();solver.step();assert solver.status!='failed'
        hi=float(solver.t);steps+=1
        # Dense evaluation every accepted step matches solve_ivp(...dense_output=True)
        interp=solver.dense_output()
        hits=np.flatnonzero((left>0)&(solver.y<=0))
        for j in hits:
            assert times[j]<0
            times[j]=brentq(lambda t:interp(t)[j],lo,hi,xtol=5e-14,rtol=4*np.finfo(float).eps)
        del interp
        if steps>MAX_STEPS or solver.nfev>MAX_RHS:raise ValueError("oracle time integration cap")
        if steps%128==0:guard()
    guard();end=solver.y.copy();new=amount(end)
    for j in np.flatnonzero(end<=0):assert times[j]>=0;new[j]=0.;rel[j]=N[j];N[j]=0.
    assert np.all((times>=0)==(end<=0))
    assert np.array_equal(n0,N+rel) and np.all(new<=i0*(1+1e-14)) and new.sum()<=W and np.all((new>0)==(N>0))
    return dict(I=new,N=N,release=rel,times=times,Smax=Smax,S0=S0,nfev=solver.nfev,minV=minV,maxI=maxI,steps=steps,storedDenseHistories=0,fallback=False)
