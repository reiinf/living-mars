"""Independent longdouble stable-family q8 inversion/entropy.
Does not read the sphere adapter's T or entropy values. Uses Q45 published
caloric functions and explicit stable family; validates represented manifold.
"""
import numpy as np
from guard import thermo,components,LD
def primitives(q,p,kind):
    q=np.asarray(q)
    m=np.asarray(components(q),LD);d,v,i,l=m.T
    if kind=='ice':
        if np.any(l!=0):raise ValueError('liquid outside cold family')
        c=i;lo=max(p.Tmin,thermo.MIN);hi=min(p.Tmax,thermo.TM)
    elif kind=='liquid':
        if np.any(i!=0):raise ValueError('ice outside warm family')
        c=l;lo=max(p.Tmin,thermo.TM);hi=min(p.Tmax,thermo.MAX)
    else:raise ValueError('explicit stable kind required')
    q=np.asarray(q,LD);s=q[:,0];u=q[:,1:4]/s[:,None];H=q[:,4]-s*np.sum(u*u,axis=1)/2
    # Invert independently with monotone bisection. No adapter's root/temperature.
    def f(T):return p.cp*d*T+v*thermo.phase_enthalpy(T,'vapour',p)+c*thermo.phase_enthalpy(T,kind,p)
    a=np.full(len(q),lo,LD);b=np.full(len(q),hi,LD)
    tol=LD(2e-13)*np.maximum(1.,abs(H))
    if np.any(H<f(a)-tol) or np.any(H>f(b)+tol):raise ValueError('independent enthalpy bracket')
    for _ in range(60):
        x=(a+b)/2;great=f(x)>H;a=np.where(great,a,x);b=np.where(great,x,b)
    T=(a+b)/2;R=p.R*d+p.Rv*v
    return s,u,d,v,c,T,R
def ent(q,p,kind,pressure=False):
    s,u,d,v,c,T,R=primitives(q,p,kind)
    S=d*thermo.phase_entropy(T,'dry',p)+v*thermo.phase_entropy(T,'vapour',p)+c*thermo.phase_entropy(T,kind,p)
    if pressure:
        pref=thermo.psat(LD(p.tref),'ice');pd=p.g*s*p.R*d/R/pref;pv=p.g*s*p.Rv*v/R/pref
    else:pd=d;pv=v
    return S-thermo._xln(p.R*d,pd)-thermo._xln(p.Rv*v,pv)
