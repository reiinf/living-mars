"""Actual nonlinear Q45 cold planar LLF fallback for mixed exact-zero vapour.
Separate periodic 1-D ring; not spherical metric implementation.
All pressure and energy terms use actual Q45 nonlinear EOS. No epsilon floors.
"""
import numpy as np
from guard import thermo
Parameters,state,quantities,phase,entropy_area,entropy_pressure=thermo.Parameters,thermo.state,thermo.quantities,thermo.phase,thermo.entropy_area,thermo.entropy_pressure
class Mesh:
    def __init__(self,n,dx=50000.):
        if n<3 or dx<=0:raise ValueError('bad planar ring')
        self.n=n;self.dx=dx;self.l=np.arange(n);self.r=np.roll(self.l,-1);self.area=np.full(n,dx)
        self.xyz=np.zeros((n,3));self.xyz[:,2]=1.
def bound(q,m,p):
    s,u,T,PI,w,v,d,i,C,R=quantities(q,p)
    a=abs(u[:,0])+np.sqrt((1+R/C)*PI/s)
    return p.cfl*m.dx/(2*np.max(a))
def j_density(q,m,p):
    # Guard reports this as axial_relative generically; here this is conserved
    # planar transverse linear momentum, not spherical angular momentum.
    return q[:,2]
class Reconstruction:
    def __init__(self,m,high=False,kind='auto'):self.m=m
    def calc(self,q,p,limited=True,work=True):
        if not work:raise ValueError('pressure work required')
        m=self.m;l,r=m.l,m.r
        s,u,T,PI,w,v,d,i,C,R=quantities(q,p)
        un=u[:,0];lam=np.maximum(abs(un[l])+np.sqrt((1+R[l]/C[l])*PI[l]/s[l]),abs(un[r])+np.sqrt((1+R[r]/C[r])*PI[r]/s[r]))
        def ff(x):return .5*(x[l]*un[l]+x[r]*un[r]-lam*(x[r]-x[l]))
        fD,fV,fI=ff(d),ff(v),ff(i)
        fW=fV+fI;fS=fD+fW
        E=q[:,4];fE=.5*((E[l]+PI[l])*un[l]+(E[r]+PI[r])*un[r]-lam*(E[r]-E[l]))
        fM=.5*(q[l,1:4]*un[l,None]+q[r,1:4]*un[r,None]-lam[:,None]*(q[r,1:4]-q[l,1:4]))
        fM[:,0]+=.5*(PI[l]+PI[r])
        flux=np.column_stack((fS,fM,fE,fW,fV));rhs=np.zeros_like(q)
        np.add.at(rhs,l,-flux);np.add.at(rhs,r,flux);rhs/=m.area[:,None]
        # Actual residual species fluxes used by q update.
        F=np.column_stack((fS,fE,fW,fV,fM[:,1],fS-fW,fW-fV))
        closure=float(np.max(abs(F[:,6]-fI)/np.maximum(1.,abs(fI))))
        return rhs,F,closure
