"""Research: locally well-balanced absolute-J/thermal column operator.
All face flux corrections are local; no global equilibrium estimate, reset,
projection/rescaling, or prescribed evolution. Flat sphere only; nonflat
terrain explicitly falls back to original Q37 (not a new terrain result).
"""
import importlib.util
import sys
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss

_spec=importlib.util.spec_from_file_location('q39_private_q37',Path(__file__).resolve().parents[2]/'Q-37'/'core'/'thermo.py')
_q37=importlib.util.module_from_spec(_spec);sys.modules[_spec.name]=_q37;_spec.loader.exec_module(_q37)
Mesh,Parameters,state,vars,transport=_q37.Mesh,_q37.Parameters,_q37.state,_q37.vars,_q37.transport
_Q37Rec=_q37.Reconstruction

class Reconstruction(_Q37Rec):
    def __init__(self,m,axial=False,entropy_viscosity=0.):
        super().__init__(m,axial)
        self.entropy_viscosity=float(entropy_viscosity)
        if not 0<=self.entropy_viscosity<=1:raise ValueError("entropy viscosity must lie in [0,1]")
        if not axial:return
        # Edge direction τ = r_mid × n gives (e_z × r_mid)·n = d(sinφ)/dθ.
        a=m.length/(2*m.radius);tau=np.cross(m.mid,m.normal)
        minus=np.cos(a)[:,None]*m.mid-np.sin(a)[:,None]*tau
        plus=np.cos(a)[:,None]*m.mid+np.sin(a)[:,None]*tau
        # Shared vertex coordinates: verify topology, not a physical correction.
        # An edge's approximate endpoints arise from the same exact geometry.
        pts=np.concatenate((minus,plus));key=np.round(pts,11)
        unique,ids=np.unique(key,axis=0,return_inverse=True)
        if len(unique)!=m.n//2+2:
            raise ValueError('face endpoint reconstruction failed topology check')
        E=len(m.l);self.vm=ids[:E];self.vp=ids[E:]
        zz=np.bincount(ids,pts[:,2])/np.bincount(ids)
        self.zm=zz[self.vm];self.zp=zz[self.vp]
        # All three oriented cell edges form a closed cycle (Eulerian streamfunction).
        cell=np.r_[m.l,m.l,m.r,m.r];vert=np.r_[self.vm,self.vp,self.vm,self.vp]
        signs=np.r_[np.ones(E),-np.ones(E),-np.ones(E),np.ones(E)]
        ckey=cell.astype(np.int64)*len(unique)+vert
        ix=np.argsort(ckey);keysort=ckey[ix]
        start=np.r_[0,np.flatnonzero(keysort[1:]!=keysort[:-1])+1]
        if np.max(abs(np.add.reduceat(signs[ix],start)))!=0:raise ValueError('streamfunction topology not closed')
        x,w=leggauss(12)
        self.gw=w[None,:]
        self.gz=.5*(self.zp+self.zm)[:,None]+.5*(self.zp-self.zm)[:,None]*x
        self.gc2=np.maximum(0.,1-self.gz*self.gz)
        self.gfactor=.5*(self.zp-self.zm)
        self.kface=np.cross([0.,0.,1.],m.mid)

    def calc(self,q,z,p,limited=True,work=True):
        if not self.axial:
            return super().calc(q,z,p,limited,work)
        m=self.m;R=m.radius;O=p.rotation;z0=float(z[0])
        if np.any(z!=z0):raise ValueError('balanced mode requires constant terrain')
        s,u,T,P=vars(q,p,z)
        l,r=m.l,m.r;n=m.normal;L=m.length
        c=self.coslat;c2=c*c
        U=np.sum(u*self.east,axis=1)/c # equatorial velocity of each local reference
        A=(.5*U*U+O*R*U)/(p.R*T)
        B=np.log(s)-A*c2
        # Reconstruct the invariant local equilibrium coordinates, and the
        # residual vector (meridional flow) in parallel-transport coordinates.
        # B,U,T are constant for an arbitrary member of the stationary family.
        residual=u-U[:,None]*np.cross([0.,0.,1.],m.xyz)
        vp=np.einsum('ni,nji->nj',residual,self.basis)
        vnb=transport(residual[self.nb].reshape(-1,3),m.xyz[self.nb].reshape(-1,3),
                      np.repeat(m.xyz,3,axis=0)).reshape(m.n,3,3)
        vn=np.einsum('nki,nji->nkj',vnb,self.basis)
        logt=np.log(T)
        base=np.column_stack((B,U,logt,vp))
        neigh=np.concatenate((B[self.nb][:,:,None],U[self.nb][:,:,None],
                              logt[self.nb][:,:,None],vn),axis=2)
        slope=np.einsum('njk,nkd->njd',self.L,neigh-base[:,None,:])
        inc=np.einsum('nkj,njd->nkd',self.face,slope)
        if limited:
            mn=np.minimum(base,neigh.min(axis=1));mx=np.maximum(base,neigh.max(axis=1));eps=1e-14
            ratio=np.where(inc>eps,(mx-base)[:,None,:]/np.maximum(inc,eps),
                  np.where(inc< -eps,(mn-base)[:,None,:]/np.minimum(inc,-eps),1.))
            inc*=np.clip(ratio.min(axis=1),0,1)[:,None,:]
        val=base[:,None,:]+inc
        vl=val[l,self.left_idx];vr=val[r,self.right_idx]
        def recon(side,idx):
            Tf=T[idx]*np.exp(side[:,2]-base[idx,2]);Uf=side[:,1]
            Af=(.5*Uf*Uf+O*R*Uf)/(p.R*Tf)
            sf=s[idx]*np.exp(side[:,0]-base[idx,0]+Af*self.cface2-A[idx]*c2[idx])
            uf=Uf[:,None]*self.kface+transport(np.einsum('ni,nij->nj',side[:,3:5],self.basis[idx]),m.xyz[idx],m.mid)
            return sf,Tf,uf
        a,TL,ul=recon(vl,l);b,TR,ur=recon(vr,r)
        un=np.sum(ul*n,axis=1);vn=np.sum(ur*n,axis=1)
        lam=np.maximum(abs(un)+np.sqrt(p.gamma*p.R*TL),abs(vn)+np.sqrt(p.gamma*p.R*TR))
        lamt=np.maximum(abs(un),abs(vn))
        F=.5*(a*un+b*vn-lam*(b-a))
        jump=b[:,None]*ur-a[:,None]*ul
        normal=np.sum(jump*n,axis=1)[:,None]*n
        M=.5*((a*un)[:,None]*ul+(b*vn)[:,None]*ur-lam[:,None]*normal-lamt[:,None]*(jump-normal))
        PL=p.R*a*TL;PR=p.R*b*TR;Pf=.5*(PL+PR)
        Ml=transport(M+(Pf-P[l])[:,None]*n,m.mid,m.xyz[l])
        Mr=transport(M+(Pf-P[r])[:,None]*n,m.mid,m.xyz[r])
        EL=a*(p.cp*TL+.5*np.sum(ul*ul,axis=1)+p.g*z0)
        ER=b*(p.cp*TR+.5*np.sum(ur*ur,axis=1)+p.g*z0)
        KL=.5*a*np.sum((ul-un[:,None]*n)**2,axis=1)
        KR=.5*b*np.sum((ur-vn[:,None]*n)**2,axis=1)
        H=.5*((EL+(PL if work else 0))*un+(ER+(PR if work else 0))*vn
              -lam*(ER-EL-(KR-KL))-lamt*(KR-KL))
        J=np.sum(self.K*M,axis=1)+O*R*R*self.cface2*F+Pf*self.torque
        # Local equilibrium face quadrature corrections: in axisymmetry the
        # edge integrals of all three conservative fluxes reduce to functions
        # of endpoint sinφ. Use local references on each side and average
        # corrections, so the final mass/E/J flux remains COMMON to both cells.
        # For a general field the correction is a midpoint quadrature error;
        # no reference value is computed from a global mean or initial state.
        def eq_correction(idx):
            eqs=s[idx]*np.exp(A[idx]*(self.cface2-c2[idx]))
            eqv=U[idx,None]*self.kface
            equn=np.sum(eqv*n,axis=1)
            eqF=eqs*equn;eqP=p.R*T[idx]*eqs
            eqH=eqF*(p.cp*T[idx]+.5*U[idx]**2*self.cface2+p.g*z0+(p.R*T[idx] if work else 0))
            eqJ=eqF*R*(U[idx]+O*R)*self.cface2+eqP*self.torque
            # 12 point Gaussian integration on sinφ range; all references are
            # evaluated relative to each cell, avoiding exponential overflow
            # from extrapolation to the equator. No global moment adjustment.
            dens=s[idx,None]*np.exp(A[idx,None]*(self.gc2-c2[idx,None]))
            I0=self.gfactor*np.sum(self.gw*dens,axis=1)
            Ic=self.gfactor*np.sum(self.gw*dens*self.gc2,axis=1)
            IF=U[idx]*R*I0
            IH=U[idx]*R*((p.cp*T[idx]+p.g*z0+(p.R*T[idx] if work else 0))*I0+.5*U[idx]**2*Ic)
            IJ=U[idx]*R**2*(U[idx]+O*R)*Ic+p.R*T[idx]*R**2*I0
            eqM=transport(eqF[:,None]*eqv+(eqP-P[idx])[:,None]*n,m.mid,m.xyz[idx])
            return IF-eqF*L,IH-eqH*L,IJ-eqJ*L,np.sum(eqM*self.north[idx],axis=1)
        fl,hl,jl,nl=eq_correction(l);fr,hr,jr,nr=eq_correction(r)
        FF=F*L+.5*(fl+fr);HH=H*L+.5*(hl+hr);JJ=J*L+.5*(jl+jr)
        # Optional local entropy-compatible first-order dissipation. Both
        # cell states are mapped to the SAME metric at the face with their
        # entropy conjugates (w_sigma,w_j,w_n,w_E) held fixed.
        # Since S is concave in these conserved variables, Delta w dot
        # [-beta lambda L Delta Q] >= 0. This proves only the added component,
        # not entropy stability of the complete corrected MUSCL method.
        nk=np.zeros(len(l));self.visc_entropy_rate=0.;self.visc_min_pair=0.
        if self.entropy_viscosity:
            V=np.sum(u*self.north,axis=1)
            def same_metric(idx):
                sf=s[idx]*np.exp(A[idx]*(self.cface2-c2[idx]))
                vf=V[idx];uf2=U[idx]**2*self.cface2+vf*vf
                j=sf*R*(U[idx]+O*R)*self.cface2
                E=sf*(p.cp*T[idx]+.5*uf2+p.g*z0)
                cwave=np.sqrt(uf2)+np.sqrt(p.gamma*p.R*T[idx])
                return np.column_stack((sf,j,sf*vf,E)),cwave
            ql,al=same_metric(l);qr,ar=same_metric(r)
            diff=-.5*self.entropy_viscosity*np.maximum(al,ar)[:,None]*(qr-ql)*L[:,None]
            FF+=diff[:,0];JJ+=diff[:,1];nk=diff[:,2];HH+=diff[:,3]
            w0=p.cp*np.log(T)-p.R*np.log(s)-p.cp-p.R+(.5*np.sum(u*u,axis=1)-p.g*z0+O*R*c*c*U)/T
            w=np.column_stack((w0,-U/(R*T),-V/T,1/T))
            pairs=np.sum((w[r]-w[l])*diff,axis=1)
            self.visc_entropy_rate=float(pairs.sum())
            self.visc_min_pair=float(pairs.min())
        rateS=m.accumulate(-FF,FF)/m.area
        rateE=m.accumulate(-HH,HH)/m.area
        rateJ=m.accumulate(-JJ+P[l]*self.torque*L,JJ-P[r]*self.torque*L)/m.area
        east=(rateJ-O*R*R*c2*rateS)/(R*c)
        # Standard local well-balanced source residual subtraction: the
        # reference is an analytic gradient-wind equilibrium of its own.
        # Its continuous north operator INCLUDING Coriolis is zero and
        # its *local* east velocity equals the original east component.
        # Thus explicit north Coriolis cancels exactly between actual/reference;
        # the reference flux subtraction supplies the matching metric source.
        # No subtraction of globally measured errors or arbitrary wind damping.
        north=m.accumulate((-np.sum(Ml*self.north[l],axis=1)+nl)*L-nk,
                           (np.sum(Mr*self.north[r],axis=1)-nr)*L+nk)/m.area
        rhs=np.column_stack((rateS,east[:,None]*self.east+north[:,None]*self.north,rateE))
        self.terrain_torque_rate=0.
        self.j_flux=JJ
        self.j_source=m.accumulate(P[l]*self.torque*L,-P[r]*self.torque*L)/m.area
        return rhs,FF,HH

_q37.Reconstruction=Reconstruction

def axial_density(q,m,p):
    return _q37.axial_density(q,m,p)

def donor_fraction(s,F,dt,m):
    """Gross outgoing dry mass fraction (one explicit accepted stage)."""
    return float(np.max(dt*m.accumulate(np.maximum(F,0.),np.maximum(-F,0.))/(m.area*s)))


def run(q,z,m,p,seconds,limited=True,on_step=None,heat=None,work=True,on_flux=None,on_jflux=None,entropy_viscosity=0.):
    """Same stage interface as Q37, reports explicit mode in statistics.
    on_jflux additionally reports actual stage J, common J flux, local metric
    source and both drag half-step changes. Only available on the flat kernel.
    """
    z=np.broadcast_to(z,(m.n,)).astype(float)
    if not np.all(z==z[0]):
        if on_jflux is not None or entropy_viscosity:raise ValueError('J ledger/entropy viscosity unavailable for Q37 terrain fallback')
        out,info=_q37.run(q,z,m,p,seconds,limited,on_step,heat,work,on_flux,axial=False)
        info['mode']='q37_terrain_fallback'
        info['donor_bound_enforced']=False
        return out,info
    if not np.isfinite(seconds) or seconds<0 or min(p.cp,p.R,p.g)<=0 or not 0<p.cfl<=.45 or p.drag<0:
        raise ValueError('invalid inputs')
    q=np.asarray(q,float).copy()
    if q.shape!=(m.n,5) or not np.isfinite(z).all():raise ValueError('shape or terrain')
    vars(q,p,z)
    if np.max(abs(np.sum(q[:,1:4]*m.xyz,axis=1)))>1e-10*max(1,np.max(abs(q[:,1:4]))):raise ValueError('non-tangent momentum')
    a=m.area;mass0=float(a@q[:,0]);E0=float(a@q[:,4]);j0=axial_density(q,m,p);J0=float(a@j0);Jabs0=float(a@abs(j0))
    rec=Reconstruction(m,True,entropy_viscosity=entropy_viscosity);t=0.;steps=0;retries=0;Q=0.;drag_J=0.
    viscS=0.;min_pair=0.;max_donor=0.;donor_retries=0
    mins=float(q[:,0].min());minT=float(vars(q,p,z)[2].min())
    peak=float(np.linalg.norm(vars(q,p,z)[1],axis=1).max());defect=0.
    zero=np.zeros(m.n)
    while t<seconds:
        dt=min(seconds-t,_q37.bound(q,m,p,z)*.8)
        while True:
            x=_q37.drag_only(q,m,p,dt/2)
            try:
                rhs1,F1,H1=rec.calc(x,z,p,limited,work)
                J1,Sj1=rec.j_flux,rec.j_source
                viscS1,pair1=rec.visc_entropy_rate,rec.visc_min_pair
                donor1=donor_fraction(x[:,0],F1,dt,m)
                if not donor1<=1-32*np.finfo(float).eps:
                    donor_retries+=1
                    raise ValueError('stage1 gross donor loss')
                Q1=zero if heat is None else np.broadcast_to(heat(t),(m.n,))
                rhs1[:,4]+=Q1
                y=x+dt*rhs1
                vars(y,p,z)
                rhs2,F2,H2=rec.calc(y,z,p,limited,work)
                J2,Sj2=rec.j_flux,rec.j_source
                viscS2,pair2=rec.visc_entropy_rate,rec.visc_min_pair
                donor2=donor_fraction(y[:,0],F2,dt,m)
                if not donor2<=1-32*np.finfo(float).eps:
                    donor_retries+=1
                    raise ValueError('stage2 gross donor loss')
                Q2=zero if heat is None else np.broadcast_to(heat(t+dt),(m.n,))
                rhs2[:,4]+=Q2
                ye=y+dt*rhs2
                vars(ye,p,z)
                out=.5*(x+ye)
                nxt=_q37.drag_only(out,m,p,dt/2)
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
        if on_jflux is not None:
            jold=axial_density(q,m,p);jx=axial_density(x,m,p);jy=axial_density(y,m,p)
            jout=axial_density(out,m,p);jfinal=axial_density(nxt,m,p)
            on_jflux(old_j=jold,stage1_j=jy,final_j=jfinal,j_flux1=J1,j_flux2=J2,
                     j_source1=Sj1,j_source2=Sj2,drag_j1=jx-jold,drag_j2=jfinal-jout,dt=dt,mesh=m)
        drag_J+=float(a@(m.radius*np.sum(np.cross([0.,0.,1.],m.xyz)*
                    (x[:,1:4]-q[:,1:4]+nxt[:,1:4]-out[:,1:4]),axis=1)))
        viscS+=dt*.5*(viscS1+viscS2);min_pair=min(min_pair,pair1,pair2)
        max_donor=max(max_donor,donor1,donor2)
        q=nxt;t+=dt;steps+=1
        Q+=float(a@(.5*(Q1+Q2))*dt)
        defect=max(defect,float(np.max(abs(np.sum(q[:,1:4]*m.xyz,axis=1)))))
        mins=min(mins,float(ss.min()),float(y[:,0].min()),float(ye[:,0].min()))
        minT=min(minT,float(TT.min()),float(vars(y,p,z)[2].min()),float(vars(ye,p,z)[2].min()))
        peak=max(peak,float(np.linalg.norm(uu,axis=1).max()))
        if steps>1_000_000:raise RuntimeError('runtime guard')
    mass=float(a@q[:,0]);E=float(a@q[:,4]);j=axial_density(q,m,p);J=float(a@j)
    j_residual=J-J0-drag_J;Jscale=max(1.,Jabs0,float(a@abs(j)),abs(drag_J))
    return q,dict(steps=steps,retries=retries,minT=minT,min_sigma=mins,peak_speed=peak,
                  tangent_absolute_defect=defect,mass_relative=(mass-mass0)/mass0,heat_J=Q,
                  energy_relative_residual=(E-E0-Q)/max(abs(E0),1.),
                  axial_terrain_Nms=0.,axial_drag_Nms=drag_J,
                  # Legacy normalization is retained for compatibility, but
                  # meaningless on a zero-net-J acoustic mode.
                  axial_relative_residual=j_residual/max(abs(J0),1.),
                  axial_residual_Nms=j_residual,axial_characteristic_Nms=Jscale,
                  axial_characteristic_relative_residual=j_residual/Jscale,
                  entropy_viscosity=entropy_viscosity,donor_bound_enforced=True,
                  max_gross_donor_fraction=max_donor,donor_retries=donor_retries,
                  viscosity_entropy_JkgK=viscS/mass0,viscosity_min_edge_rate_JKs=min_pair,
                  mode='q39_wellbalanced_flat')

def entropy(q,z,m,p):
    s,u,T,P=vars(q,p,z)
    return float(m.area@(s*(p.cp*np.log(T)-p.R*np.log(s))))

def equilibrium(m,p,U,T,mean_sigma=636/3.71,z=0.):
    """Test oracle only; run() never calls it."""
    c2=1-m.xyz[:,2]**2
    A=(.5*U*U+p.rotation*m.radius*U)/(p.R*T)
    s=np.exp(A*(c2-c2.max()));s*=mean_sigma*m.area.sum()/(m.area@s)
    return state(s,T,m,p,U*np.cross([0.,0.,1.],m.xyz),z)
