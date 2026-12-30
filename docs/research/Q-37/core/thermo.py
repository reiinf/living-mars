"""Research-only hydrostatic column Euler: dry mass, tangent momentum, total E.
Q33 spherical geometry; Q35 MUSCL reconstruction, split Coriolis, SSPRK2.
Not a live IX mechanism. One conservative, time-stage-resolved mass/energy flux.
"""
import sys
import importlib.util
from pathlib import Path
from dataclasses import dataclass
import numpy as np

_spec=importlib.util.spec_from_file_location('q33_mesh',Path(__file__).resolve().parents[2]/'Q-33'/'sphere'/'model.py')
_geo=importlib.util.module_from_spec(_spec);sys.modules[_spec.name]=_geo;_spec.loader.exec_module(_geo)
Mesh,transport=_geo.Mesh,_geo.transport

@dataclass(frozen=True)
class Parameters:
    R: float=188.92
    cp: float=735.
    g: float=3.71
    rotation: float=7.088e-5
    drag: float=0.
    cfl: float=.35
    @property
    def gamma(self):return 1+self.R/self.cp

def state(s,T,mesh,p,u=None,z=None):
    s,T=np.broadcast_to(s,(mesh.n,)),np.broadcast_to(T,(mesh.n,))
    z=np.zeros(mesh.n) if z is None else np.broadcast_to(z,(mesh.n,))
    u=np.zeros((mesh.n,3)) if u is None else np.asarray(u,float)
    return np.column_stack((s,s[:,None]*u,s*(p.cp*T+.5*np.sum(u*u,axis=1)+p.g*z)))

def vars(q,p,z=None):
    s=q[:,0]; u=q[:,1:4]/s[:,None]
    T=(q[:,4]/s-.5*np.sum(u*u,axis=1)-(0. if z is None else p.g*z))/p.cp
    if not np.all(np.isfinite(q)) or np.min(s)<=0 or np.min(T)<=0:
        raise ValueError('invalid mass/energy/temperature')
    return s,u,T,p.R*s*T

def bound(q,m,p,z=None):
    s,u,T,P=vars(q,p,z)
    a=np.linalg.norm(u,axis=1)+np.sqrt(p.gamma*p.R*T)
    f=np.maximum(a[m.l],a[m.r])*m.length
    return p.cfl*np.min(m.area/m.accumulate(f,f))

class Reconstruction:
    def __init__(self,m,axial=False):
        self.m=m;self.axial=axial
        if axial:
            k=np.cross([0.,0.,1.],m.xyz);self.coslat=np.linalg.norm(k,axis=1)
            if self.coslat.min()<1e-8:raise ValueError("axial variant unsupported for pole-centered cell")
            self.east=k/self.coslat[:,None];self.north=np.cross(m.xyz,self.east)
            self.K=m.radius*np.cross([0.,0.,1.],m.mid)
            self.torque=np.sinc(m.length/(2*np.pi*m.radius))*np.sum(self.K*m.normal,axis=1)
            self.cface2=1-m.mid[:,2]**2
            self.terrain_torque_rate=0.
        ids=np.r_[m.l,m.r]; nb=np.r_[m.r,m.l]; ed=np.tile(np.arange(len(m.l)),2)
        ix=np.argsort(ids,kind='stable')
        self.nb=nb[ix].reshape(m.n,3);self.ed=ed[ix].reshape(m.n,3)
        r=m.xyz
        axis=np.eye(3)[np.argmin(np.abs(r),axis=1)]
        x=np.cross(axis,r);x/=np.linalg.norm(x,axis=1)[:,None];y=np.cross(r,x)
        self.basis=np.stack((x,y),axis=1)
        def tangent_coords(s):
            dot=np.sum(r[:,None,:]*s,axis=2);v=s-dot[:,:,None]*r[:,None,:]
            sn=np.linalg.norm(v,axis=2)
            return np.einsum('nki,nji->nkj',v,self.basis)*(np.arctan2(sn,dot)/sn)[:,:,None]
        self.L=np.linalg.pinv(tangent_coords(r[self.nb]))
        self.face=tangent_coords(m.mid[self.ed])
        self.left_idx=np.argmax(self.ed[m.l]==np.arange(len(m.l))[:,None],axis=1)
        self.right_idx=np.argmax(self.ed[m.r]==np.arange(len(m.r))[:,None],axis=1)

    def calc(self,q,z,p,limited=True,work=True):
        """Return RHS per area and common edge mass/energy fluxes (kg/s,W).
        Terrain: neighbor sigma is isothermally shifted onto local elevation
        before reconstruction; each reconstructed face shifts to max(z_l,z_r).
        This assumes locally hydrostatic vertical columns, not real terrain geometry.
        """
        m=self.m; s,v,T,P=vars(q,p,z)
        ln=np.log(s)
        vp=np.einsum('ni,nji->nj',v,self.basis)
        vnb=transport(v[self.nb].reshape(-1,3),m.xyz[self.nb].reshape(-1,3),np.repeat(m.xyz,3,axis=0)).reshape(m.n,3,3)
        vn=np.einsum('nki,nji->nkj',vnb,self.basis)
        shifted=ln[self.nb]+p.g*(z[self.nb]-z[:,None])/(p.R*T[self.nb])
        base=np.column_stack((ln,vp,np.log(T)))
        neigh=np.concatenate((shifted[:,:,None],vn,np.log(T[self.nb])[:,:,None]),axis=2)
        diff=neigh-base[:,None,:]
        slope=np.einsum('njk,nkd->njd',self.L,diff)
        inc=np.einsum('nkj,njd->nkd',self.face,slope)
        if limited:
            mn=np.minimum(base,neigh.min(axis=1));mx=np.maximum(base,neigh.max(axis=1))
            eps=1e-14
            ratio=np.where(inc>eps,(mx-base)[:,None,:]/np.maximum(inc,eps),
                  np.where(inc< -eps,(mn-base)[:,None,:]/np.minimum(inc,-eps),1.))
            inc*=np.clip(ratio.min(axis=1),0,1)[:,None,:]
        vals=base[:,None,:]+inc
        l,r=m.l,m.r
        left=vals[l,self.left_idx];right=vals[r,self.right_idx]
        u=transport(np.einsum('ni,nij->nj',left[:,1:3],self.basis[l]),m.xyz[l],m.mid)
        v=transport(np.einsum('ni,nij->nj',right[:,1:3],self.basis[r]),m.xyz[r],m.mid)
        # Work in increments around original cell values to preserve exact
        # floating-point equality for uniform/rest states without exp(log(x)).
        TL=T[l]*np.exp(left[:,3]-base[l,3]);TR=T[r]*np.exp(right[:,3]-base[r,3])
        h=np.maximum(z[l],z[r])
        a=s[l]*np.exp(left[:,0]-base[l,0]-p.g*(h-z[l])/(p.R*TL))
        b=s[r]*np.exp(right[:,0]-base[r,0]-p.g*(h-z[r])/(p.R*TR))
        n=m.normal;un=np.sum(u*n,axis=1);vn=np.sum(v*n,axis=1)
        lam=np.maximum(abs(un)+np.sqrt(p.gamma*p.R*TL),abs(vn)+np.sqrt(p.gamma*p.R*TR))
        lamt=np.maximum(abs(un),abs(vn))
        F=.5*(a*un+b*vn-lam*(b-a))
        jump=b[:,None]*v-a[:,None]*u
        normal=np.sum(jump*n,axis=1)[:,None]*n
        momentum=.5*((a*un)[:,None]*u+(b*vn)[:,None]*v-lam[:,None]*normal-lamt[:,None]*(jump-normal))
        PL=p.R*a*TL;PR=p.R*b*TR
        Pface=.5*(PL+PR)
        # source = pressure of *cell* isothermal column evaluated at interface
        # minus local pressure (which cancels against tangent metric closure).
        P0L=P[l]*np.exp(-p.g*(h-z[l])/(p.R*T[l]))
        P0R=P[r]*np.exp(-p.g*(h-z[r])/(p.R*T[r]))
        Ml=transport(momentum+(Pface-P0L)[:,None]*n,m.mid,m.xyz[l])
        Mr=transport(momentum+(Pface-P0R)[:,None]*n,m.mid,m.xyz[r])
        EL=a*(p.cp*TL+.5*np.sum(u*u,axis=1)+p.g*h)
        ER=b*(p.cp*TR+.5*np.sum(v*v,axis=1)+p.g*h)
        # acoustic dissipation of thermal + normal KE, advective dissipation
        # of transverse KE consistent with shear-aware momentum flux.
        KL=.5*a*np.sum((u-un[:,None]*n)**2,axis=1)
        KR=.5*b*np.sum((v-vn[:,None]*n)**2,axis=1)
        H=.5*((EL+(PL if work else 0))*un+(ER+(PR if work else 0))*vn
              -lam*(ER-EL-(KR-KL))-lamt*(KR-KL))
        L=m.length
        rhs=m.accumulate(np.column_stack((-F,-Ml,-H))*L[:,None],
                         np.column_stack((F,Mr,H))*L[:,None])/m.area[:,None]
        rhs[:,1:4]-=np.sum(rhs[:,1:4]*m.xyz,axis=1)[:,None]*m.xyz
        if self.axial:
            # Prognostic absolute axial moment per area, linear in sigma and
            # tangent momentum. Common flux includes pressure torque, using
            # exact edge integral of Killing vector for constant face pressure.
            R=m.radius;O=p.rotation
            JA=np.sum(self.K*momentum,axis=1)+O*R*R*self.cface2*F
            JL=JA+(Pface-P0L)*self.torque
            JR=JA+(Pface-P0R)*self.torque
            jrate=m.accumulate(-JL*L,JR*L)/m.area
            self.terrain_torque_rate=float(np.sum((P0L-P0R)*self.torque*L))
            east_rate=(jrate-O*R*R*self.coslat**2*rhs[:,0])/(R*self.coslat)
            # Meridional momentum retains parallel-transport flux. Add
            # only northward Coriolis (eastward is already in absolute J).
            # Both components go through the same SSPRK2 stages, so a separate
            # split rotation would double-count the absolute moment balance.
            north_rate=np.sum(rhs[:,1:4]*self.north,axis=1)-2*O*m.xyz[:,2]*np.sum(q[:,1:4]*self.east,axis=1)
            rhs[:,1:4]=east_rate[:,None]*self.east+north_rate[:,None]*self.north
        return rhs,F*L,H*L

def rotate(q,m,p,dt):
    out=q.copy(); mom=q[:,1:4];a=2*p.rotation*m.xyz[:,2]*dt
    out[:,1:4]=np.exp(-p.drag*dt)*(np.cos(a)[:,None]*mom-np.sin(a)[:,None]*np.cross(m.xyz,mom))
    return out

def axial_density(q,m,p):
    return m.radius*np.sum(np.cross([0.,0.,1.],m.xyz)*q[:,1:4],axis=1)+p.rotation*m.radius**2*(1-m.xyz[:,2]**2)*q[:,0]

def drag_only(q,m,p,dt):
    out=q.copy();out[:,1:4]*=np.exp(-p.drag*dt)
    return out

def run(q,z,m,p,seconds,limited=True,on_step=None,heat=None,work=True,on_flux=None,axial=False):
    """Accepted SSPRK2 stages are exposed once, after positivity acceptance.
    mass_flux1/2 include length and have units kg/s, signed left to right.
    on_flux additionally receives energy_flux1/2 (W) and heat1/2 (W/m²).
    Callbacks must not mutate supplied arrays or mesh.
    """
    if not np.isfinite(seconds) or seconds<0 or min(p.cp,p.R,p.g)<=0 or not 0<p.cfl<=.45 or p.drag<0:
        raise ValueError('invalid inputs')
    q=np.asarray(q,float).copy();z=np.broadcast_to(z,(m.n,)).astype(float)
    if q.shape!=(m.n,5) or not np.isfinite(z).all():raise ValueError('shape or terrain')
    vars(q,p,z)
    if np.max(abs(np.sum(q[:,1:4]*m.xyz,axis=1)))>1e-10*max(1,np.max(abs(q[:,1:4]))):raise ValueError('non-tangent momentum')
    a=m.area;mass0=float(a@q[:,0]);E0=float(a@q[:,4])
    rec=Reconstruction(m,axial=axial);t=0.;steps=0;retries=0;Q=0.
    rot=drag_only if axial else rotate
    J0=float(a@axial_density(q,m,p));terrain_J=0.;drag_J=0.
    mins=float(q[:,0].min());minT=float(vars(q,p,z)[2].min())
    peak=float(np.linalg.norm(vars(q,p,z)[1],axis=1).max());defect=0.
    zero=np.zeros(m.n)
    while t<seconds:
        dt=min(seconds-t,bound(q,m,p,z)*.8)
        while True:
            x=rot(q,m,p,dt/2)
            try:
                rhs1,F1,H1=rec.calc(x,z,p,limited,work)
                torque1=rec.terrain_torque_rate if axial else 0.
                Q1=zero if heat is None else np.broadcast_to(heat(t),(m.n,))
                rhs1[:,4]+=Q1
                y=x+dt*rhs1
                vars(y,p,z)
                rhs2,F2,H2=rec.calc(y,z,p,limited,work)
                torque2=rec.terrain_torque_rate if axial else 0.
                Q2=zero if heat is None else np.broadcast_to(heat(t+dt),(m.n,))
                rhs2[:,4]+=Q2
                ye=y+dt*rhs2
                vars(ye,p,z)
                out=.5*(x+ye)
                nxt=rot(out,m,p,dt/2)
                ss,uu,TT,_=vars(nxt,p,z)
                break
            except (ValueError,FloatingPointError):
                dt*=.5;retries+=1
                if dt<1.e-6:raise RuntimeError('positivity failed')
        if on_step is not None or on_flux is not None:
            kw=dict(old_sigma=q[:,0].copy(),stage1_sigma=y[:,0].copy(),final_sigma=nxt[:,0].copy(),
                    mass_flux1=F1,mass_flux2=F2,dt=dt,mesh=m)
            if on_step is not None:on_step(**kw)
            if on_flux is not None:on_flux(**kw,energy_flux1=H1,energy_flux2=H2,heat1=Q1,heat2=Q2,
                                            old_energy=q[:,4].copy(),stage1_energy=y[:,4].copy(),final_energy=nxt[:,4].copy())
        if axial:
            terrain_J+=.5*dt*(torque1+torque2)
            drag_J+=float(a@(m.radius*np.sum(np.cross([0.,0.,1.],m.xyz)*
                    (x[:,1:4]-q[:,1:4]+nxt[:,1:4]-out[:,1:4]),axis=1)))
        q=nxt;t+=dt;steps+=1
        Q+=float(a@(.5*(Q1+Q2))*dt)
        defect=max(defect,float(np.max(abs(np.sum(q[:,1:4]*m.xyz,axis=1)))))
        mins=min(mins,float(ss.min()),float(y[:,0].min()),float(ye[:,0].min()))
        minT=min(minT,float(TT.min()),float(vars(y,p,z)[2].min()),float(vars(ye,p,z)[2].min()))
        peak=max(peak,float(np.linalg.norm(uu,axis=1).max()))
        if steps>1_000_000:raise RuntimeError('runtime guard')
    mass=float(a@q[:,0]);E=float(a@q[:,4])
    J1=float(a@axial_density(q,m,p))
    info=dict(steps=steps,retries=retries,minT=minT,min_sigma=mins,peak_speed=peak,
                  tangent_absolute_defect=defect,mass_relative=(mass-mass0)/mass0,heat_J=Q,
                  energy_relative_residual=(E-E0-Q)/max(abs(E0),1.))
    if axial:
        info.update(axial_terrain_Nms=terrain_J,axial_drag_Nms=drag_J,
                    axial_relative_residual=(J1-J0-terrain_J-drag_J)/max(abs(J0),1.))
    return q,info
