"""Research-only conservative bounded mixing-ratio FCT on accepted SSPRK2 dry mass flux.

Inventories are extensive component masses (kg), shape (species, cells).
A partition should explicitly include residual carrier mass (e.g. dry+vapour+ice)
so each face uses ONE shared limiter. Independent tracers can use separate
partitions. No clipping, global rescaling or state modification.
"""
import numpy as np
from dataclasses import dataclass

def scatter(n,l,r,f):
    return np.bincount(r,weights=f,minlength=n)-np.bincount(l,weights=f,minlength=n)

class Geometry:
    def __init__(self,m):
        self.m=m;n=m.n;l,r=m.l,m.r;E=len(l)
        ids=np.r_[l,r];nb=np.r_[r,l];ed=np.tile(np.arange(E),2)
        ix=np.argsort(ids,kind='stable')
        self.nb=nb[ix].reshape(n,3);self.ed=ed[ix].reshape(n,3)
        xyz=m.xyz
        # Independently build local tangent frames and logarithm-map geometry.
        axis=np.eye(3)[np.argmin(np.abs(xyz),axis=1)]
        e1=np.cross(axis,xyz);e1/=np.linalg.norm(e1,axis=1)[:,None]
        e2=np.cross(xyz,e1);basis=np.stack((e1,e2),axis=1)
        def tangent(points):
            dot=np.sum(points*xyz[:,None,:],axis=2)
            v=points-dot[:,:,None]*xyz[:,None,:];sn=np.linalg.norm(v,axis=2)
            return np.einsum('nki,nji->nkj',v,basis)*(np.arctan2(sn,dot)/sn)[:,:,None]
        X=tangent(xyz[self.nb]);faces=tangent(m.mid[self.ed])
        self.weights=np.einsum('nki,nij->nkj',faces,np.linalg.pinv(X))
        self.left_idx=np.argmax(self.ed[l]==np.arange(E)[:,None],axis=1)
        self.right_idx=np.argmax(self.ed[r]==np.arange(E)[:,None],axis=1)

    def faces(self,c):
        # c shape (species, cells); all gradients are linear combinations,
        # so a partition's reconstructed concentrations sum to one up to roundoff.
        cn=c.T;neigh=cn[self.nb]
        inc=np.einsum('nkj,njs->nks',self.weights,neigh-cn[:,None,:])
        face=cn[:,None,:]+inc
        l,r=self.m.l,self.m.r
        return face[l,self.left_idx].T,face[r,self.right_idx].T

@dataclass
class StageStats:
    mass_residual: float
    partition_residual: float
    positivity_min: float
    lower_bound_error: float
    upper_bound_error: float
    donor_fraction: float
    limited_fraction: float
    correction_L1_kg: float

def _validate(mass,target,F,dt,X,geometry):
    m=geometry.m
    if mass.shape!=(m.n,) or target.shape!=(m.n,) or F.shape!=m.l.shape or X.ndim!=2 or X.shape[1]!=m.n:
        raise ValueError('shape')
    if not all(np.isfinite(v).all() for v in (mass,target,F,X)) or not np.isfinite(dt) or dt<=0 or np.min(mass)<=0 or np.min(target)<=0 or np.min(X)<0:
        raise ValueError('nonfinite/nonpositive carrier or negative inventory')
    scale=np.maximum(mass,1.)
    part=float(np.max(abs(X.sum(axis=0)-mass)/scale))
    if part>1e-10:raise ValueError('component masses must partition carrier')
    pred=mass+dt*scatter(m.n,m.l,m.r,F)
    residual=float(np.max(abs(pred-target)/scale))
    if residual>1e-10:raise ValueError('accepted carrier face-flux mismatch')
    return residual

def _donor(mass,F,dt,X,m):
    donor=np.where(F>=0,m.l,m.r);receiver=np.where(F>=0,m.r,m.l)
    amount=abs(F)*dt;out=np.bincount(donor,weights=amount,minlength=m.n)
    frac=out/mass
    if np.max(frac)>1.:raise ValueError('gross outgoing mass exceeds carrier')
    c=X/mass
    lo=X*(1-frac)
    for k in range(X.shape[0]):
        lo[k]+=np.bincount(receiver,weights=amount*c[k,donor],minlength=m.n)
    return lo,c,donor,receiver,float(np.max(frac))

def stage(mass,target,F,dt,X,geometry,method='fct'):
    """One accepted Euler stage, using exactly the supplied net mass rate kg/s.

    method='donor', 'fct' (upwind linear high candidate), or 'center'
    (average reconstructed traces, still FCT bounded). No hidden time step.
    """
    mass,target,F,X=map(lambda v:np.asarray(v,float),(mass,target,F,X));m=geometry.m
    residual=_validate(mass,target,F,dt,X,geometry)
    low,c,donor,receiver,frac=_donor(mass,F,dt,X,m)
    lower=np.minimum(c,np.min(c[:,geometry.nb],axis=2))
    upper=np.maximum(c,np.max(c[:,geometry.nb],axis=2))
    if method=='donor':
        corrected=low;alpha=np.ones(len(F));anti=np.zeros((len(X),len(F)))
    elif method in ('fct','center'):
        l,r=m.l,m.r
        cl,cr=geometry.faces(c)
        hi=np.where(F[None,:]>=0,cl,cr) if method=='fct' else .5*(cl+cr)
        # signed correction to low-order l->r flux. Sum over species ≈0.
        anti=(hi-c[:,donor])*F[None,:]*dt
        # For each cell, outgoing l contributes -anti, incoming r +anti.
        Ppos=np.zeros_like(X);Pneg=np.zeros_like(X)
        for k,A in enumerate(anti):
            plus=np.maximum(A,0.);minus=np.maximum(-A,0.)
            Ppos[k]=np.bincount(l,weights=minus,minlength=m.n)+np.bincount(r,weights=plus,minlength=m.n)
            Pneg[k]=np.bincount(l,weights=plus,minlength=m.n)+np.bincount(r,weights=minus,minlength=m.n)
        qpos=np.maximum(0.,upper*target-low)
        qneg=np.maximum(0.,low-lower*target)
        rp=np.minimum(1.,np.divide(qpos,Ppos,out=np.ones_like(qpos),where=Ppos>0.))
        rn=np.minimum(1.,np.divide(qneg,Pneg,out=np.ones_like(qneg),where=Pneg>0.))
        # One coefficient for all species and both edge cells (partition).
        theta=np.where(anti>0,np.minimum(rn[:,l],rp[:,r]),np.where(anti<0,np.minimum(rp[:,l],rn[:,r]),1.))
        alpha=np.min(theta,axis=0)
        # Roundoff safety only at limited faces; mathematical bounds unchanged.
        alpha=np.where(alpha<1.,alpha*(1-32*np.finfo(float).eps),alpha)
        # Accumulate positive and negative corrections separately to reduce
        # cancellation; no clipping of final masses.
        corrected=low.copy()
        for k,A in enumerate(anti*alpha):
            positive=np.maximum(A,0.);negative=np.maximum(-A,0.)
            outgoing=np.bincount(l,weights=positive,minlength=m.n)+np.bincount(r,weights=negative,minlength=m.n)
            incoming=np.bincount(l,weights=negative,minlength=m.n)+np.bincount(r,weights=positive,minlength=m.n)
            corrected[k]=low[k]-outgoing+incoming
        # Rare floating-point boundary crossings can arise in exact zero pools
        # if subtraction rounded upward. Re-evaluate the *whole face correction*
        # at a slightly safer factor; this remains conservative and local.
        if np.min(corrected)<0:
            bad=np.any(corrected<0,axis=0)
            alpha=np.where(bad[l]|bad[r],alpha*(1-128*np.finfo(float).eps),alpha)
            corrected=low.copy()
            for k,A in enumerate(anti*alpha):
                corrected[k]+=scatter(m.n,l,r,A)
        if np.min(corrected)<0:raise ValueError('negative corrected inventory')
    else:raise ValueError('unknown method')
    finalratio=corrected/target
    stats=StageStats(residual,float(np.max(abs(corrected.sum(axis=0)-target)/target)),float(np.min(corrected)),
      float(np.max(np.maximum(0.,lower-finalratio))),float(np.max(np.maximum(0.,finalratio-upper))),
      frac,float(np.mean(alpha<1.-1e-12)),float(np.sum(abs(anti*alpha))))
    if max(stats.partition_residual,stats.lower_bound_error,stats.upper_bound_error)>1e-10:raise ValueError('FCT stage invariant exceeded')
    return corrected,stats

def rk2(m0,m1,mf,F1,F2,dt,X,geometry,method='fct'):
    """Two Euler stages; final convex combination matches accepted carrier SSPRK2."""
    target2=2*mf-m0
    x1,s1=stage(m0,m1,F1,dt,X,geometry,method)
    x2,s2=stage(m1,target2,F2,dt,x1,geometry,method)
    out=.5*(X+x2)
    if np.min(out)<0 or np.max(abs(out.sum(axis=0)-mf)/mf)>1e-10:raise ValueError('SSPRK2 partition invalid')
    return out,s1,s2

class Ledger:
    """Q39 dry accepted-stage callback; no dry state/flux mutation."""
    def __init__(self,m,initial_sigma,ratios,method='fct',geometry=None):
        self.geo=geometry or Geometry(m);self.method=method
        ratios=np.asarray(ratios,float);mass=initial_sigma*m.area
        if ratios.ndim!=2 or ratios.shape[1]!=m.n or ratios.min()<0 or np.max(abs(ratios.sum(axis=0)-1.))>1.e-12:
            raise ValueError('ratios must partition carrier')
        self.initial_ratios=ratios;self.X=ratios*mass;self.initial=self.X.sum(axis=1)
        self.mass=mass;self.n=0;self.stats={k:0. for k in ('mass_residual','partition_residual','lower_bound_error','upper_bound_error','donor_fraction','inventory_relative_residual','global_bound_error')}
        self.stats['min_inventory']=float(self.X.min());self.stats['limited_fraction_sum']=0.;self.stats['correction_L1_kg']=0.
    def callback(self,old_sigma,stage1_sigma,final_sigma,mass_flux1,mass_flux2,dt,mesh):
        m0,m1,mf=(v*mesh.area for v in (old_sigma,stage1_sigma,final_sigma))
        out,*stats=rk2(m0,m1,mf,mass_flux1,mass_flux2,dt,self.X,self.geo,self.method)
        r=out/mf;self.X=out;self.mass=mf;self.n+=1
        for st in stats:
            for k in ('mass_residual','partition_residual','lower_bound_error','upper_bound_error','donor_fraction'):
                self.stats[k]=max(self.stats[k],getattr(st,k))
            self.stats['min_inventory']=min(self.stats['min_inventory'],st.positivity_min)
            self.stats['limited_fraction_sum']+=st.limited_fraction
            self.stats['correction_L1_kg']+=st.correction_L1_kg
        self.stats['inventory_relative_residual']=max(self.stats['inventory_relative_residual'],float(np.max(abs(self.X.sum(axis=1)-self.initial)/np.maximum(abs(self.initial),1.))))
        self.stats['global_bound_error']=max(self.stats['global_bound_error'],float(np.max(np.maximum(self.initial_ratios.min(axis=1)[:,None]-r,r-self.initial_ratios.max(axis=1)[:,None]))))
    def summary(self):
        return dict(steps=self.n,method=self.method,**self.stats,limited_fraction_mean=self.stats['limited_fraction_sum']/max(1,2*self.n))
