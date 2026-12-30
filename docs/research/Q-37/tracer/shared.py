"""Passive finite water ledger with accepted dry-core SSPRK2 face fluxes.
Absolute inventories kg, face mass rate kg/s, cell masses kg. No latent feedback.
"""
import numpy as np
LS=2.834e6
RV=461.5
EPS=18.01528/44.01


def stage(m, flux, dt, l, r, inventory):
    """One positive donor-cell Euler stage; shared directed dry mass flux."""
    m,flux,inventory=map(lambda x:np.asarray(x,float),(m,flux,inventory))
    l,r=np.asarray(l,int),np.asarray(r,int)
    n=len(m)
    if m.ndim!=1 or inventory.ndim!=2 or inventory.shape[1]!=n or flux.shape!=l.shape or r.shape!=l.shape: raise ValueError('shape')
    if not all(np.isfinite(x).all() for x in (m,flux,inventory)) or np.any(m<=0) or np.any(inventory<0) or not np.isfinite(dt) or dt<0: raise ValueError('state')
    if np.any(l<0) or np.any(r<0) or np.any(l>=n) or np.any(r>=n): raise ValueError('mesh')
    donor=np.where(flux>=0,l,r); receiver=np.where(flux>=0,r,l)
    transfer=np.abs(flux)*dt
    out=np.bincount(donor,weights=transfer,minlength=n)
    incoming=np.bincount(receiver,weights=transfer,minlength=n)
    if np.any(out>m): raise ValueError('outgoing donor mass exceeds available mass')
    next_m=m-out+incoming
    ratio=inventory/m
    next_x=np.array([c*(m-out)+np.bincount(receiver,weights=transfer*c[donor],minlength=n) for c in ratio])
    return next_m,next_x,float(np.max(out/m))


def rk2(m0,m1,mf,flux1,flux2,dt,l,r,inventory):
    m0,m1,mf=map(lambda x:np.asarray(x,float),(m0,m1,mf))
    if m0.shape!=m1.shape or m0.shape!=mf.shape or not np.isfinite(m1).all() or not np.isfinite(mf).all() or np.any(m1<=0) or np.any(mf<=0): raise ValueError('stage masses')
    pred1,x1,frac1=stage(m0,flux1,dt,l,r,inventory)
    err1=float(np.max(abs(pred1-m1)/m0))
    if err1>2e-12: raise ValueError('first stage mass mismatch')
    pred2,x2,frac2=stage(m1,flux2,dt,l,r,x1)
    err2=float(np.max(abs(.5*(pred2+m0)-mf)/m0))
    if err2>2e-12: raise ValueError('second stage mass mismatch')
    return .5*(inventory+x2),x1,x2,dict(stage1_mass_error=err1,stage2_mass_error=err2,stage1_donor_fraction=frac1,stage2_donor_fraction=frac2)


def partition(w,T,p):
    """Equilibrium over ice, diagnostic at **dry core** temperature, no feedback.
    Constant-latent-heat ideal approximation, cold dilute mixing ratios by dry mass.
    Not prognostic moist enthalpy: retrieved diagnostic latent inventory LS*v is
    NOT included in E, so do not sum it into core conservation or interpret as heat.
    """
    w,T,p=map(lambda x:np.asarray(x,float),(w,T,p))
    if not all(np.isfinite(x).all() for x in (w,T,p)) or np.any(w<0) or np.any(w>1e-2) or np.any(T<150) or np.any(T>250) or np.any(p<=0): raise ValueError('cold dilute domain')
    es=611.657*np.exp(LS/RV*(1/273.16-1/T))
    v=np.minimum(w,EPS*es/p)
    return v,w-v


class Ledger:
    def __init__(self,m0,water,uniform=.25):
        self.ext=np.array([np.broadcast_to(water,m0.shape),np.broadcast_to(uniform,m0.shape)])*m0
        self.initial=self.ext.sum(axis=1)
        self.uniform=uniform
        self.steps=0
        self.stats={k:0. for k in ('stage1_mass_error','stage2_mass_error','stage1_donor_fraction','stage2_donor_fraction','inventory_error','uniform_error','stage1_uniform_error','stage2_uniform_error')}
    def callback(self,old_sigma,stage1_sigma,final_sigma,mass_flux1,mass_flux2,dt,mesh):
        m0,m1,mf=(x*mesh.area for x in (old_sigma,stage1_sigma,final_sigma))
        xn,x1,x2,stats=rk2(m0,m1,mf,mass_flux1,mass_flux2,dt,mesh.l,mesh.r,self.ext)
        stats['inventory_error']=max(float(np.max(abs(x.sum(axis=1)-self.initial)/np.maximum(1.,abs(self.initial)))) for x in (xn,x1,x2))
        stats['uniform_error']=float(np.max(abs(xn[1]/mf-self.uniform)))
        stats['stage1_uniform_error']=float(np.max(abs(x1[1]/m1-self.uniform)))
        stats['stage2_uniform_error']=float(np.max(abs(x2[1]/(2*mf-m0)-self.uniform)))
        self.ext=xn
        self.steps+=1
        for k,v in stats.items(): self.stats[k]=max(self.stats[k],v)
