"""Research MUSCL+SSPRK2 on Q33 geometry; no global rescaling."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'Q-33'/'sphere'))
from model import Mesh,Parameters,state,transport,dt_bound,equilibrium,energy,run as original_run

class Reconstruction:
    def __init__(self,m):
        self.m=m
        # oriented edge per cell incidence, sorted by cell.
        ids=np.r_[m.l,m.r]; nb=np.r_[m.r,m.l]; ed=np.tile(np.arange(len(m.l)),2)
        ix=np.argsort(ids,kind='stable')
        self.nb=nb[ix].reshape(m.n,3); self.ed=ed[ix].reshape(m.n,3)
        r=m.xyz
        # choose tangent basis avoiding poles by adaptively selecting Cartesian axis
        axis=np.eye(3)[np.argmin(np.abs(r),axis=1)]
        x=np.cross(axis,r); x/=np.linalg.norm(x,axis=1)[:,None]; y=np.cross(r,x)
        self.basis=np.stack((x,y),axis=1)
        def tangent_coords(s):
            # exact log map at cell center; small angles, three neighbors/edges
            dot=np.sum(r[:,None,:]*s,axis=2)
            v=s-dot[:,:,None]*r[:,None,:]
            sn=np.linalg.norm(v,axis=2)
            return np.einsum('nki,nji->nkj',v,self.basis)*(np.arctan2(sn,dot)/sn)[:,:,None]
        X=tangent_coords(r[self.nb])
        self.L=np.linalg.pinv(X)
        self.face=tangent_coords(m.mid[self.ed])
        # face output index mapping
        self.left_idx=np.argmax(self.ed[m.l]==np.arange(len(m.l))[:,None],axis=1)
        self.right_idx=np.argmax(self.ed[m.r]==np.arange(len(m.r))[:,None],axis=1)
    def calc(self,q,z,p,limited=True):
        m=self.m; s=q[:,0]; v=q[:,1:]/s[:,None]
        phi=np.log(s)+p.g*z/p.cs2
        vp=np.einsum('nki,nji->nkj',v[:,None,:],self.basis)[:,0,:]
        vnb=transport(v[self.nb].reshape(-1,3),m.xyz[self.nb].reshape(-1,3),np.repeat(m.xyz,3,axis=0)).reshape(m.n,3,3)
        vn=np.einsum('nki,nji->nkj',vnb,self.basis)
        base=np.column_stack((phi,vp)); neigh=np.concatenate((phi[self.nb][:,:,None],vn),axis=2)
        slope=np.einsum('njk,nkd->njd',self.L,neigh-base[:,None,:])
        inc=np.einsum('nkj,njd->nkd',self.face,slope)
        if limited:
            mn=np.minimum(base,neigh.min(axis=1)); mx=np.maximum(base,neigh.max(axis=1))
            eps=1e-14
            ratio=np.where(inc>eps,(mx-base)[:,None,:]/np.maximum(inc,eps),
                  np.where(inc< -eps,(mn-base)[:,None,:]/np.minimum(inc,-eps),1.))
            fac=np.clip(ratio.min(axis=1),0,1)
            inc*=fac[:,None,:]
        vals=base[:,None,:]+inc
        l,r=m.l,m.r
        left=vals[l,self.left_idx]; right=vals[r,self.right_idx]
        u=transport(np.einsum('ni,nij->nj',left[:,1:],self.basis[l]),m.xyz[l],m.mid)
        v=transport(np.einsum('ni,nij->nj',right[:,1:],self.basis[r]),m.xyz[r],m.mid)
        h=np.maximum(z[l],z[r])
        a=np.exp(left[:,0]-p.g*h/p.cs2); b=np.exp(right[:,0]-p.g*h/p.cs2)
        n=m.normal; un=np.sum(u*n,axis=1); vn=np.sum(v*n,axis=1)
        lam=np.maximum(abs(un),abs(vn))+np.sqrt(p.cs2)
        # use shear-aware dissipation as in Q33; second order reconstruction independent improvement
        jump=b[:,None]*v-a[:,None]*u
        normal=np.sum(jump*n,axis=1)[:,None]*n
        diff=lam[:,None]*normal+np.maximum(abs(un),abs(vn))[:,None]*(jump-normal)
        F=.5*(a*un+b*vn-lam*(b-a))
        M=.5*((a*un)[:,None]*u+(b*vn)[:,None]*v-diff)
        # Hydrostatic rest source reference must be the CELL equilibrium projection,
        # not reconstructed state (that would cancel the pressure gradient).
        a0=s[l]*np.exp(-p.g*(h-z[l])/p.cs2); b0=s[r]*np.exp(-p.g*(h-z[r])/p.cs2)
        P=.5*p.cs2*(a+b)
        Ml=transport(M+(P-p.cs2*a0)[:,None]*n,m.mid,m.xyz[l])
        Mr=transport(M+(P-p.cs2*b0)[:,None]*n,m.mid,m.xyz[r])
        L=m.length
        rhs=m.accumulate(np.column_stack((-F,-Ml))*L[:,None],np.column_stack((F,Mr))*L[:,None])/m.area[:,None]
        # projection eliminates only radial roundoff in tangent-aligned RHS.
        rhs[:,1:]-=np.sum(rhs[:,1:]*m.xyz,axis=1)[:,None]*m.xyz
        return rhs
def rotate(q,m,p,dt):
    out=q.copy(); mom=q[:,1:]; a=2*p.rotation*m.xyz[:,2]*dt
    out[:,1:]=np.exp(-p.drag*dt)*(np.cos(a)[:,None]*mom-np.sin(a)[:,None]*np.cross(m.xyz,mom))
    return out
def run(q,z,m,p,seconds,limited=True):
    rec=Reconstruction(m); q=q.copy(); t=0.; steps=0; retries=0; min_s=float(q[:,0].min()); initial=energy(q,z,m,p)
    while t<seconds:
        dt=min(dt_bound(q,m,p)*.8,seconds-t)
        while True:
            x=rotate(q,m,p,dt/2)
            y=x+dt*rec.calc(x,z,p,limited)
            if np.isfinite(y).all() and np.min(y[:,0])>0:
                out=.5*(x+y+dt*rec.calc(y,z,p,limited))
                if np.isfinite(out).all() and np.min(out[:,0])>0: break
            dt*=.5; retries+=1
            if dt<1.e-6:raise RuntimeError('positivity failed')
        q=rotate(out,m,p,dt/2); t+=dt; steps+=1; min_s=min(min_s,float(q[:,0].min()))
    return q,dict(steps=steps,retries=retries,min_sigma=min_s,energy_change=(energy(q,z,m,p)-initial)/initial)
