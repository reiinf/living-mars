"""Bounded strict undersaturated phase with one-step dense root evaluation.
Uses same finite bank/RHS as Q212, LSODA; fallback terminal phase for nonstrict.
"""
from pathlib import Path
import math,sys,importlib.util,resource
import numpy as np
from scipy.integrate import solve_ivp,LSODA
from scipy.optimize import brentq
D=Path(__file__).resolve().parent.parent
sp=importlib.util.spec_from_file_location('q226_terminal',D/'Q-212/phase.py');base=importlib.util.module_from_spec(sp);sp.loader.exec_module(base)
MAX_STEPS=50000;MAX_RHS=150000;MAX_GROUPS=4000;WORKER_RSS_KIB=524288
def guard():
    if resource.getrusage(resource.RUSAGE_SELF).ru_maxrss>WORKER_RSS_KIB:raise MemoryError('Q232 worker RSS limit; reject whole replay')
def bank(M,K,q,Pa,I,N,dt,method='LSODA',rtol=2e-9,atol=2e-11):
    if len(I)>MAX_GROUPS:raise ValueError('Q232 phase group limit')
    guard()
    W=float(q[5]);d=float(q[0]-W);H=float(q[4]-.5*np.dot(q[1:4],q[1:4])/q[0])
    Smax=M.pv(Pa,d,W)/M.psat(M.temp(H,d,W,0.))
    if Smax>=1:
        b=base.bank(M,K,q,Pa,I,N,dt,method,rtol,atol);guard()
        if b['nfev']>MAX_RHS:raise ValueError('Q232 terminal fallback RHS limit')
        return b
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
    if method!='LSODA':
        raise ValueError('bounded strict streaming verifies LSODA only')
    solver=LSODA(rhs,0.,np.ones(len(I)),dt,rtol=rtol,atol=atol)
    time=np.full_like(N,-1.);rel=np.zeros_like(N);steps=0;maximumWork=0
    while solver.status=='running':
        lo=float(solver.t);left=solver.y.copy();solver.step();assert solver.status!='failed'
        hi=float(solver.t);steps+=1
        if steps>MAX_STEPS or solver.nfev>MAX_RHS:raise ValueError('Q232 phase integrator step/RHS limit')
        if steps%128==0:guard()
        # Identical step sequence to solve_ivp. Request dense interpolation only
        # while actual components cross zero; do not retain dense output histories.
        hit=np.flatnonzero((left>0)&(solver.y<=0))
        if len(hit):
            ip=solver.dense_output()
            for j in hit:
                fn=lambda t: float(np.dot(ip.yh[j],((t-ip.t)/ip.h)**ip.p))
                if fn(lo)*fn(hi)>0:fn=lambda t:ip(t)[j]
                tt=brentq(fn,lo,hi,xtol=5e-14,rtol=4*np.finfo(float).eps)
                assert time[j]<0;time[j]=tt
            del ip
        maximumWork=max(maximumWork,len(solver.y))
    guard();end=solver.y.copy();new=amount(end)
    for j in np.flatnonzero(end<=0):
        assert time[j]>=0;new[j]=0.;rel[j]=N[j];N[j]=0.
    assert np.all((time>=0)==(end<=0))
    assert np.array_equal(n0,N+rel) and np.all(new<=i0*(1+1e-14)) and new.sum()<=W and np.all((new>0)==(N>0))
    return dict(I=new,N=N,release=rel,times=time,Smax=Smax,S0=S0,nfev=solver.nfev,minV=minV,maxI=maxI,acceptedSteps=steps,retainedDenseHistories=0)
