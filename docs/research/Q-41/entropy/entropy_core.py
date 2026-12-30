"""Q41 dry flat research: common entropy-conservative face flux + compatible
meridional geometry source and local semidiscrete entropy flux limiting.
No global fitting, rescale or state correction. Not a moist/terrain solver.
"""
from pathlib import Path
import sys,importlib.util
import numpy as np
from numpy.polynomial.legendre import leggauss
_spec=importlib.util.spec_from_file_location('q41_private_q39',Path(__file__).resolve().parents[2]/'Q-39'/'core'/'balanced.py')
_q39=importlib.util.module_from_spec(_spec);sys.modules[_spec.name]=_q39;_spec.loader.exec_module(_q39)
Mesh,Parameters,state,vars,transport=_q39.Mesh,_q39.Parameters,_q39.state,_q39.vars,_q39.transport
equilibrium,entropy,axial_density=_q39.equilibrium,_q39.entropy,_q39.axial_density
donor_fraction=_q39.donor_fraction

def logmean(a,b):
    """Stable positive logarithmic mean, exact at equality."""
    a,b=np.broadcast_arrays(a,b);m=.5*(a+b);x=(b-a)/(a+b)
    y=x*x;small=abs(x)<1e-4
    out=m*(1-y/3-4*y*y/45-44*y*y*y/945)
    den=np.log(b)-np.log(a)
    return np.divide(b-a,den,out=out,where=~small)

class Operator(_q39.Reconstruction):
    """Source-compatible first-order EC+LLF anchor or locally limited MUSCL.

    Quad nodes along an edge are shared by both cells. Local entropy potential
    uses cell-anchored endpoint primitives for the divergence-free zonal part;
    source exactly cancels the meridional part of the same potential.
    """
    def __init__(self,m,high_order=True,quad=8):
        super().__init__(m,True)
        self.high_order=bool(high_order)
        if quad<4 or quad%2:raise ValueError('even quadrature order >=4 required')
        x,w=leggauss(quad);a=m.length/(2*m.radius)
        t=a[:,None]*x
        tau=np.cross(m.mid,m.normal)
        nodes=np.cos(t)[:,:,None]*m.mid[:,None,:]+np.sin(t)[:,:,None]*tau[:,None,:]
        self.qc2=np.maximum(0.,1-nodes[:,:,2]**2)
        self.qc=np.sqrt(self.qc2)
        k=np.cross([0.,0.,1.],nodes)
        if np.min(np.linalg.norm(k,axis=2))<1e-12:raise ValueError('quadrature point at pole')
        east=k/np.linalg.norm(k,axis=2)[:,:,None];north=np.cross(nodes,east)
        self.qne=np.sum(east*m.normal[:,None,:],axis=2)
        self.qnn=np.sum(north*m.normal[:,None,:],axis=2)
        self.qlen=a[:,None]*w[None,:]*m.radius
        # Cell-local primitive evaluated at shared edge endpoints. Using the
        # same local anchor for every edge makes its circulation telescope
        # algebraically, even for an approximate Gaussian primitive.
        self.pnodes,self.pweights=leggauss(12)
        self.last=None
    def _integrate(self,v):
        return np.sum(v*self.qlen[:,:,None],axis=1) if v.ndim==3 else np.sum(v*self.qlen,axis=1)
    def _reference(self,s,T,U,V,A,c2,idx):
        ss=s[idx,None]*np.exp(A[idx,None]*(self.qc2-c2[idx,None]))
        return ss,np.broadcast_to(T[idx,None],ss.shape),np.broadcast_to(U[idx,None],ss.shape),np.broadcast_to(V[idx,None],ss.shape)
    def _reconstruct(self,s,T,U,V,A,c2,p,limited):
        B=np.log(s)-A*c2;logt=np.log(T)
        base=np.column_stack((B,U,logt,V))
        neigh=base[self.nb]
        slope=np.einsum('njk,nkd->njd',self.L,neigh-base[:,None,:])
        inc=np.einsum('nkj,njd->nkd',self.face,slope)
        if limited:
            mn=np.minimum(base,neigh.min(axis=1));mx=np.maximum(base,neigh.max(axis=1));eps=1e-14
            ratio=np.where(inc>eps,(mx-base)[:,None,:]/np.maximum(inc,eps),
                  np.where(inc< -eps,(mn-base)[:,None,:]/np.minimum(inc,-eps),1.))
            inc*=np.clip(ratio.min(axis=1),0,1)[:,None,:]
        vals=base[:,None,:]+inc
        l,r=self.m.l,self.m.r
        def at(idx,side):
            v=vals[idx,side]
            Tf=T[idx]*np.exp(v[:,2]-base[idx,2]);Uf=v[:,1]
            Af=(.5*Uf*Uf+p.rotation*self.m.radius*Uf)/(p.R*Tf)
            ss=s[idx,None]*np.exp(v[:,0,None]-B[idx,None]+Af[:,None]*self.qc2-A[idx,None]*c2[idx,None])
            return ss,np.broadcast_to(Tf[:,None],ss.shape),np.broadcast_to(Uf[:,None],ss.shape),np.broadcast_to(v[:,3,None],ss.shape)
        return at(l,self.left_idx),at(r,self.right_idx)
    def _ec(self,L,R,p,z0):
        """Pointwise exact two-state entropy-conservative ideal-gas flux.
        Transform ordinary face (rho,m_e,m_n,E) flux linearly to (rho,j,k,E).
        """
        a,Ta,Ua,Va=L;b,Tb,Ub,Vb=R
        eu=Ua*self.qc;ev=Ub*self.qc
        ba,bb=1/Ta,1/Tb
        bm=.5*(ba+bb);bl=logmean(ba,bb)
        rm=.5*(a+b);rl=logmean(a,b)
        em=.5*(eu+ev);nm=.5*(Va+Vb)
        un1=eu*self.qne+Va*self.qnn;un2=ev*self.qne+Vb*self.qnn
        F=rl*(em*self.qne+nm*self.qnn)
        P=p.R*rm/bm
        Me=F*em+P*self.qne;Mk=F*nm+P*self.qnn
        kmean=.25*(eu*eu+ev*ev+Va*Va+Vb*Vb)
        H=F*(p.cp/bl-kmean+p.g*z0)+em*Me+nm*Mk
        radius=self.m.radius;O=p.rotation
        J=radius*self.qc*Me+O*radius**2*self.qc2*F
        def cons(s,T,u,v):
            j=s*radius*self.qc*(u+O*radius*self.qc)
            return np.stack((s,j,s*v,s*(p.cp*T+.5*(u*u+v*v)+p.g*z0)),axis=2)
        ql=cons(a,Ta,eu,Va);qr=cons(b,Tb,ev,Vb)
        lam=np.maximum(abs(un1)+np.sqrt(p.gamma*p.R*Ta),abs(un2)+np.sqrt(p.gamma*p.R*Tb))
        D=-.5*lam[:,:,None]*(qr-ql)
        return self._integrate(np.stack((F,J,Mk,H),axis=2)),self._integrate(D),lam
    def _potentials(self,s,T,U,V,A,c2,idx,ref,p):
        """Discrete entropy potential, using local primitive for zonal flux.
        Outward meridional pressure integral is the physical k source average.
        """
        zc=self.m.xyz[idx,2]
        def integral(end):
            h=.5*(end-zc)
            tn=.5*(end+zc)[:,None]+h[:,None]*self.pnodes
            den=s[idx,None]*np.exp(A[idx,None]*(1-tn*tn-c2[idx,None]))
            return h*np.sum(den*self.pweights[None,:],axis=1)
        psi_e=-p.R*U[idx]*self.m.radius*(integral(self.zp)-integral(self.zm))
        I=self._integrate(ref[0]*self.qnn)
        pressure=p.R*T[idx]*I
        psi_n=-p.R*V[idx]*I
        return psi_e+psi_n,pressure,psi_e,psi_n
    def calc(self,q,z,p,limited=True):
        m=self.m;R=m.radius;O=p.rotation;z0=float(z[0])
        if np.any(z!=z0):raise ValueError('Q41 entropy operator restricted to flat sphere')
        s,u,T,_=vars(q,p,z)
        c=self.coslat;c2=c*c
        U=np.sum(u*self.east,axis=1)/c;V=np.sum(u*self.north,axis=1)
        A=(.5*U*U+O*R*U)/(p.R*T)
        w0=p.cp*np.log(T)-p.R*np.log(s)-p.cp-p.R+(.5*np.sum(u*u,axis=1)-p.g*z0+O*R*c2*U)/T
        w=np.column_stack((w0,-U/(R*T),-V/T,1/T))
        l,r=m.l,m.r;dw=w[r]-w[l]
        L=self._reference(s,T,U,V,A,c2,l);RR=self._reference(s,T,U,V,A,c2,r)
        C,D,lam=self._ec(L,RR,p,z0)
        pl,sl,zel,znl=self._potentials(s,T,U,V,A,c2,l,L,p)
        pr,sr,zer,znr=self._potentials(s,T,U,V,A,c2,r,RR,p)
        target=pr-pl
        # Algebraic local EC flux construction correcting only the difference
        # between arc quadrature and the telescoping reference primitive.
        # It enforces Tadmor's face identity BEFORE time update. No state or
        # global entropy target is ever adjusted. Roundoff-sized mismatches
        # are retained diagnostically to avoid division by nearly zero dw.
        raw=target-np.sum(dw*C,axis=1)
        sbar=.5*(s[l]+s[r]);tbar=.5*(T[l]+T[r]);cs=np.sqrt(p.gamma*p.R*tbar)
        # Entropy potentials can individually cancel to zero on latitude
        # edges; use their dimensional local characteristic flux scale, not
        # the near-zero residual itself, to distinguish arithmetic noise.
        phys_scale=p.R*sbar*m.length*np.maximum(cs,np.maximum(abs(U[l])+abs(V[l]),abs(U[r])+abs(V[r])))
        tol=256*np.finfo(float).eps*(abs(pl)+abs(pr)+np.sum(abs(dw*C),axis=1)+phys_scale+1.)
        sc=np.column_stack((sbar,sbar*R*np.maximum(np.sqrt(np.maximum(0,self.cface2)),.05)*np.maximum(cs,abs(O)*R),
                            sbar*cs,sbar*(p.cp*tbar+cs*cs+abs(p.g*z0))))
        v=dw*sc;den=np.sum(v*v,axis=1)
        active=abs(raw)>tol
        if np.any(active & (den<1e-30)):raise ValueError('unresolved EC quadrature near equal entropy variables')
        coef=np.divide(raw,den,out=np.zeros_like(raw),where=active)
        correction=coef[:,None]*sc*v
        characteristic=m.length*np.max(lam,axis=1)
        relcor=float(np.max(abs(correction)/(sc*characteristic[:,None])))
        if not np.isfinite(relcor) or relcor>.1:raise ValueError('EC quadrature correction too large')
        C+=correction
        ec_error=np.sum(dw*C,axis=1)-target
        low=C+D
        low_margin=np.sum(dw*low,axis=1)-target
        tol2=tol+256*np.finfo(float).eps*np.sum(abs(dw*D),axis=1)
        if np.any(low_margin < -tol2):raise ValueError('low-order face entropy condition failed')
        if self.high_order:
            LH,RH=self._reconstruct(s,T,U,V,A,c2,p,limited)
            CH,DH,_=self._ec(LH,RH,p,z0)
            high=CH+DH
            high_margin=np.sum(dw*high,axis=1)-target
            # One local face coefficient. Convex combination with the
            # entropy-compatible anchor enforces the same face inequality
            # measured with CELL entropy variables. No choice from global S.
            alpha=np.ones(len(l))
            bad=high_margin<0
            P=np.maximum(low_margin,0.)
            alpha[bad]=P[bad]/np.maximum(P[bad]-high_margin[bad],1e-300)
            alpha=np.clip(alpha,0,1)
            flux=low+alpha[:,None]*(high-low)
        else:
            alpha=np.zeros(len(l));flux=low
        margin=np.sum(dw*flux,axis=1)-target
        edge_scale=abs(pl)+abs(pr)+np.sum(abs(dw*flux),axis=1)+phys_scale+1.
        edge_tol=1024*np.finfo(float).eps*edge_scale
        if np.any(margin < -edge_tol):raise ValueError('limited face violates entropy condition')
        # north source = outgoing local pressure projection; it exactly
        # cancels the cell's meridional entropy-potential divergence because
        # w_k=-V/T. Its continuum limit is
        # -(Pi+rho*ue²)*tan(phi)/R-rho*f*ue.
        src=m.accumulate(sl,-sr)/m.area
        rate=m.accumulate(-flux,flux)/m.area[:,None]
        rate[:,2]+=src
        east=(rate[:,1]-O*R*R*c2*rate[:,0])/(R*c)
        rhs=np.column_stack((rate[:,0],east[:,None]*self.east+rate[:,2,None]*self.north,rate[:,3]))
        # Actual entropy derivative independently express in original tangent
        # momenta, not through the claimed edge identity.
        vs=p.cp*np.log(T)-p.R*np.log(s)-p.cp-p.R+(.5*np.sum(u*u,axis=1)-p.g*z0)/T
        vv=np.column_stack((vs,-u/T[:,None],1/T))
        actual=float(m.area@np.sum(vv*rhs,axis=1))
        pair=float(np.sum(margin))
        # Explicit source/primitive cancellation diagnostics.
        zdiv=m.accumulate(zel,-zer);ndiv=m.accumulate(znl,-znr)
        cancel=float(np.sum(m.area*w[:,2]*src-ndiv))
        budget_scale=float(np.sum(edge_scale)+np.sum(m.area*np.sum(abs(vv*rhs),axis=1)))
        self.last=dict(actual_entropy_rate=actual,pair_entropy_rate=pair,source_cancellation=cancel,
                       entropy_identity_relative=(actual-pair)/max(budget_scale,1.),
                       zonal_cell_residual_relative=float(np.max(abs(zdiv))/max(np.max(abs(zel))+np.max(abs(zer)),1.)),
                       meridional_source_relative=cancel/max(budget_scale,1.),
                       ec_face_error_relative=float(np.max(abs(ec_error)/edge_scale)),
                       minimum_face_margin_relative=float(np.min(margin/edge_scale)),
                       low_minimum_face_margin_relative=float(np.min(low_margin/edge_scale)),
                       max_ec_correction_relative=relcor,corrected_faces=int(np.count_nonzero(active)),
                       limited_faces=int(np.count_nonzero(alpha<1-1e-12)) if self.high_order else len(alpha),
                       mean_alpha=float(np.mean(alpha)),entropy_scale=budget_scale)
        self.j_flux=flux[:,1]
        self.j_source=np.zeros(m.n)
        return rhs,flux[:,0],flux[:,3]

def run(q,z,m,p,seconds,limited=True,on_step=None,heat=None,on_flux=None,on_jflux=None,
        on_entropy=None,high_order=True,quad=8):
    """Flat-only Q41 stage API; mass kg/s, energy W, axial angular flux N m.
    Semidiscrete entropy inequality is measured separately from time-step
    entropy. SSPRK2 positivity and gross donor bound only, not a fully discrete
    entropy theorem. Explicit heat/drag entropy not part of dry edge diagnostic.
    """
    z=np.broadcast_to(z,(m.n,)).astype(float)
    if not np.all(z==z[0]):raise ValueError('Q41 entropy operator requires flat sphere')
    if not np.all(np.isfinite([seconds,p.cp,p.R,p.g,p.rotation,p.drag,p.cfl])) or seconds<0 or min(p.cp,p.R,p.g)<=0 or not 0<p.cfl<=.45 or p.drag<0:
        raise ValueError('invalid inputs')
    q=np.asarray(q,float).copy()
    if q.shape!=(m.n,5) or not np.isfinite(z).all():raise ValueError('shape or terrain')
    vars(q,p,z)
    if np.max(abs(np.sum(q[:,1:4]*m.xyz,axis=1)))>1e-10*max(1,np.max(abs(q[:,1:4]))):raise ValueError('non-tangent momentum')
    a=m.area;M0=float(a@q[:,0]);E0=float(a@q[:,4]);j0=axial_density(q,m,p);J0=float(a@j0)
    op=Operator(m,high_order,quad);t=0.;steps=0;retries=0;Q=0.;dragJ=0.
    mins=float(q[:,0].min());minT=float(vars(q,p,z)[2].min());maxdonor=0.;zero=np.zeros(m.n)
    entropy_stats=dict(max_identity_relative=0.,max_zonal_relative=0.,max_source_relative=0.,
                       max_ec_face_relative=0.,min_face_relative=0.,max_ec_correction_relative=0.,
                       mean_alpha=0.,limited_faces=0,corrected_faces=0,integrated_pair_entropy=0.,
                       integrated_actual_entropy=0.)
    while t<seconds:
        dt=min(seconds-t,_q39._q37.bound(q,m,p,z)*.8)
        while True:
            x=_q39._q37.drag_only(q,m,p,dt/2)
            try:
                rhs1,F1,H1=op.calc(x,z,p,limited)
                J1=op.j_flux;d1=op.last.copy()
                f1=donor_fraction(x[:,0],F1,dt,m)
                if f1>1-32*np.finfo(float).eps:raise FloatingPointError('donor stage1')
                Q1=zero if heat is None else np.broadcast_to(heat(t),(m.n,))
                rhs1[:,4]+=Q1;y=x+dt*rhs1;vars(y,p,z)
                rhs2,F2,H2=op.calc(y,z,p,limited)
                J2=op.j_flux;d2=op.last.copy()
                f2=donor_fraction(y[:,0],F2,dt,m)
                if f2>1-32*np.finfo(float).eps:raise FloatingPointError('donor stage2')
                Q2=zero if heat is None else np.broadcast_to(heat(t+dt),(m.n,))
                rhs2[:,4]+=Q2;ye=y+dt*rhs2;vars(ye,p,z)
                pre=.5*(x+ye);nxt=_q39._q37.drag_only(pre,m,p,dt/2)
                ss,uu,TT,_=vars(nxt,p,z);break
            except FloatingPointError:
                dt*=.5;retries+=1
                if dt<1.e-6:raise RuntimeError('donor positivity failed')
            except ValueError as exc:
                # A geometry/Tadmor construction failure is not cured by
                # halving dt at the first state. Fail explicitly.
                if str(exc)!='invalid mass/energy/temperature':raise
                dt*=.5;retries+=1
                if dt<1.e-6:raise RuntimeError('thermal positivity failed')
        kw=dict(old_sigma=q[:,0].copy(),stage1_sigma=y[:,0].copy(),final_sigma=nxt[:,0].copy(),
                mass_flux1=F1,mass_flux2=F2,dt=dt,mesh=m)
        if on_step:on_step(**kw)
        if on_flux:on_flux(**kw,energy_flux1=H1,energy_flux2=H2,heat1=Q1,heat2=Q2,
                           old_energy=q[:,4].copy(),stage1_energy=y[:,4].copy(),final_energy=nxt[:,4].copy())
        if on_jflux:
            jold=axial_density(q,m,p);jx=axial_density(x,m,p);jy=axial_density(y,m,p)
            jpre=axial_density(pre,m,p);jfinal=axial_density(nxt,m,p)
            on_jflux(old_j=jold,stage1_j=jy,final_j=jfinal,j_flux1=J1,j_flux2=J2,
                     j_source1=zero,j_source2=zero,drag_j1=jx-jold,drag_j2=jfinal-jpre,dt=dt,mesh=m)
        if on_entropy:on_entropy(old=q.copy(),stage1=y.copy(),final=nxt.copy(),diagnostics1=d1,diagnostics2=d2,dt=dt,mesh=m)
        for d in (d1,d2):
            for key,src in [('max_identity_relative','entropy_identity_relative'),('max_zonal_relative','zonal_cell_residual_relative'),
                            ('max_source_relative','meridional_source_relative'),('max_ec_face_relative','ec_face_error_relative'),
                            ('max_ec_correction_relative','max_ec_correction_relative')]:
                entropy_stats[key]=max(entropy_stats[key],abs(d[src]))
            entropy_stats['min_face_relative']=min(entropy_stats['min_face_relative'],d['minimum_face_margin_relative'])
            entropy_stats['mean_alpha']+=d['mean_alpha'];entropy_stats['limited_faces']+=d['limited_faces']
            entropy_stats['corrected_faces']+=d['corrected_faces']
        entropy_stats['integrated_pair_entropy']+=.5*dt*(d1['pair_entropy_rate']+d2['pair_entropy_rate'])
        entropy_stats['integrated_actual_entropy']+=.5*dt*(d1['actual_entropy_rate']+d2['actual_entropy_rate'])
        dragJ+=float(a@(m.radius*np.sum(np.cross([0.,0.,1.],m.xyz)*(x[:,1:4]-q[:,1:4]+nxt[:,1:4]-pre[:,1:4]),axis=1)))
        q=nxt;t+=dt;steps+=1;Q+=float(a@(.5*(Q1+Q2))*dt)
        maxdonor=max(maxdonor,f1,f2);mins=min(mins,float(ss.min()),float(y[:,0].min()),float(ye[:,0].min()))
        minT=min(minT,float(TT.min()),float(vars(y,p,z)[2].min()),float(vars(ye,p,z)[2].min()))
        if steps>1_000_000:raise RuntimeError('runtime guard')
    entropy_stats['mean_alpha']/=max(1,2*steps)
    j=axial_density(q,m,p);J=float(a@j);res=J-J0-dragJ
    Jscale=max(1.,float(a@abs(j0)),float(a@abs(j)),abs(dragJ))
    return q,dict(mode='q41_entropy_limited' if high_order else 'q41_low_order_anchor',steps=steps,retries=retries,
                  min_sigma=mins,minT=minT,max_gross_donor_fraction=maxdonor,
                  mass_relative=(float(a@q[:,0])-M0)/M0,energy_relative_residual=(float(a@q[:,4])-E0-Q)/max(abs(E0),1.),
                  heat_J=Q,axial_drag_Nms=dragJ,axial_residual_Nms=res,
                  axial_characteristic_Nms=Jscale,axial_characteristic_relative_residual=res/Jscale,
                  **entropy_stats)
