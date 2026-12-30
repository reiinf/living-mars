"""Q43 research: constituent-reconstructed active moist sibling of Q39 flat balanced absolute-J.
Shares actual Q39 moist thermodynamics and balanced geometric reconstruction.
All five advected extensive fluxes are common to adjacent cells; no global rescale.
Only flat zero-altitude, no radiation/precipitation, no general entropy proof.
"""
from pathlib import Path
import importlib.util,sys
import numpy as np

root=Path(__file__).resolve().parents[2]
def load(name,path):
    sp=importlib.util.spec_from_file_location(name,path);mod=importlib.util.module_from_spec(sp);sys.modules[name]=mod;sp.loader.exec_module(mod);return mod
moist=load('q41_moist_original',root/'Q-39'/'moist'/'moist.py')
balanced=load('q41_balanced_original',root/'Q-39'/'core'/'balanced.py')
Mesh,Parameters,state,quantities,phase,psat,partial_pressure,bound=moist.Mesh,moist.Parameters,moist.state,moist.quantities,moist.phase,moist.psat,moist.partial_pressure,moist.bound
transport=balanced.transport

class Reconstruction(balanced.Reconstruction):
    """Local frozen composition reference, using Q39 endpoint geometry and
    north balance. Reconstruct the invariant dry-like coordinates for each
    cell's own Rmix/Cmix. All three composition fractions use a common bounded slope; face EOS and energy flux are recomputed. The dry/constant-composition limit retains Q41 exactly.
    """
    def __init__(self,m,high=True):
        super().__init__(m,axial=True,entropy_viscosity=0.);self.high=high
    def calc(self,q,p,limited=True,work=True):
        m=self.m;R=m.radius;O=p.rotation
        s,u,T,P,w,v,d,ice,C,Rmol=quantities(q,p)
        wc=w/s;vc=v/s;dc=d/s;ic=ice/s
        re=(p.R*dc+p.Rv*vc);ce=p.cp*dc+p.cpv*vc+p.ci*ic
        h=p.Lv0*vc+p.href*wc
        l,r=m.l,m.r;n=m.normal;L=m.length;c=self.coslat;c2=c*c
        U=np.sum(u*self.east,axis=1)/c
        A=(.5*U*U+O*R*U)/(re*T)
        B=np.log(s)-A*c2
        residual=u-U[:,None]*np.cross([0.,0.,1.],m.xyz)
        vp=np.einsum('ni,nji->nj',residual,self.basis)
        vnb=transport(residual[self.nb].reshape(-1,3),m.xyz[self.nb].reshape(-1,3),np.repeat(m.xyz,3,axis=0)).reshape(m.n,3,3)
        vn=np.einsum('nki,nji->nkj',vnb,self.basis)
        logt=np.log(T)
        base=np.column_stack((B,U,logt,vp))
        neigh=np.concatenate((B[self.nb][:,:,None],U[self.nb][:,:,None],logt[self.nb][:,:,None],vn),axis=2)
        slope=np.einsum('njk,nkd->njd',self.L,neigh-base[:,None,:])
        inc=np.einsum('nkj,njd->nkd',self.face,slope)
        if limited:
            mn=np.minimum(base,neigh.min(axis=1));mx=np.maximum(base,neigh.max(axis=1));eps=1e-14
            ratio=np.where(inc>eps,(mx-base)[:,None,:]/np.maximum(inc,eps),np.where(inc< -eps,(mn-base)[:,None,:]/np.minimum(inc,-eps),1.))
            inc*=np.clip(ratio.min(axis=1),0,1)[:,None,:]
        val=base[:,None,:]+inc
        vl=val[l,self.left_idx];vr=val[r,self.right_idx]
        def recon(side,idx):
            Tf=T[idx]*np.exp(side[:,2]-base[idx,2]);Uf=side[:,1]
            Af=(.5*Uf*Uf+O*R*Uf)/(re[idx]*Tf)
            sf=s[idx]*np.exp(side[:,0]-base[idx,0]+Af*self.cface2-A[idx]*c2[idx])
            uf=Uf[:,None]*self.kface+transport(np.einsum('ni,nij->nj',side[:,3:5],self.basis[idx]),m.xyz[idx],m.mid)
            return sf,Tf,uf
        a,TL,ul=recon(vl,l);b,TR,ur=recon(vr,r)
        # Reconstruct the complete partition with one component-independent
        # limiter. Cell fractions are nonnegative; residual dry and ice flux
        # closure is checked against the direct constituent fluxes below.
        comp=np.column_stack((dc,vc,ic))
        if self.high:
            cb=comp[self.nb]
            ci=np.einsum('nkj,njd->nkd',self.face,np.einsum('njk,nkd->njd',self.L,cb-comp[:,None,:]))
            mn=np.minimum(comp,cb.min(axis=1));mx=np.maximum(comp,cb.max(axis=1))
            # No epsilon that would permit a small negative at an exact zero.
            ratio=np.ones_like(ci)
            np.divide((mx-comp)[:,None,:],ci,out=ratio,where=ci>0)
            np.divide((mn-comp)[:,None,:],ci,out=ratio,where=ci<0)
            theta=np.maximum(0,np.minimum(1,ratio.min(axis=(1,2))))
            # Interior margin for roundoff only; no post-update clipping.
            vals=comp[:,None,:]+(theta*(1-16*np.finfo(float).eps))[:,None,None]*ci
            if vals.min()<0:raise ValueError('negative face species')
            cl=vals[l,self.left_idx];cr=vals[r,self.right_idx]
        else:
            cl=comp[l];cr=comp[r]
        dl,vl,il=cl.T;dr,vr,ir=cr.T
        rel=p.R*dl+p.Rv*vl;rer=p.R*dr+p.Rv*vr
        cel=p.cp*dl+p.cpv*vl+p.ci*il;cer=p.cp*dr+p.cpv*vr+p.ci*ir
        hlface=p.Lv0*vl+p.href*(vl+il);hrface=p.Lv0*vr+p.href*(vr+ir)
        un=np.sum(ul*n,axis=1);vn=np.sum(ur*n,axis=1)
        lam=np.maximum(abs(un)+np.sqrt((1+rel/cel)*rel*TL),abs(vn)+np.sqrt((1+rer/cer)*rer*TR))
        lamt=np.maximum(abs(un),abs(vn))
        def Fpair(x,y):return .5*(x*un+y*vn-lam*(y-x))
        F=Fpair(a,b)
        Fv=Fpair(a*vl,b*vr);Fi=Fpair(a*il,b*ir);Fd=Fpair(a*dl,b*dr)
        jump=b[:,None]*ur-a[:,None]*ul
        normal=np.sum(jump*n,axis=1)[:,None]*n
        M=.5*((a*un)[:,None]*ul+(b*vn)[:,None]*ur-lam[:,None]*normal-lamt[:,None]*(jump-normal))
        PL=rel*a*TL;PR=rer*b*TR;Pf=.5*(PL+PR)
        Ml=transport(M+(Pf-P[l])[:,None]*n,m.mid,m.xyz[l]);Mr=transport(M+(Pf-P[r])[:,None]*n,m.mid,m.xyz[r])
        EL=a*(cel*TL+hlface+.5*np.sum(ul*ul,axis=1));ER=b*(cer*TR+hrface+.5*np.sum(ur*ur,axis=1))
        KL=.5*a*np.sum((ul-un[:,None]*n)**2,axis=1);KR=.5*b*np.sum((ur-vn[:,None]*n)**2,axis=1)
        H=.5*((EL+(PL if work else 0))*un+(ER+(PR if work else 0))*vn-lam*(ER-EL-(KR-KL))-lamt*(KR-KL))
        J=np.sum(self.K*M,axis=1)+O*R*R*self.cface2*F+Pf*self.torque
        def eq_correction(idx):
            eqs=s[idx]*np.exp(A[idx]*(self.cface2-c2[idx]));eqv=U[idx,None]*self.kface
            equn=np.sum(eqv*n,axis=1);eqF=eqs*equn;eqP=re[idx]*T[idx]*eqs
            thermal=ce[idx]*T[idx]+h[idx]+(re[idx]*T[idx] if work else 0)
            eqH=eqF*(thermal+.5*U[idx]**2*self.cface2)
            eqJ=eqF*R*(U[idx]+O*R)*self.cface2+eqP*self.torque
            dens=s[idx,None]*np.exp(A[idx,None]*(self.gc2-c2[idx,None]))
            I0=self.gfactor*np.sum(self.gw*dens,axis=1);Ic=self.gfactor*np.sum(self.gw*dens*self.gc2,axis=1)
            IF=U[idx]*R*I0;IH=U[idx]*R*(thermal*I0+.5*U[idx]**2*Ic)
            IJ=U[idx]*R**2*(U[idx]+O*R)*Ic+re[idx]*T[idx]*R**2*I0
            eqM=transport(eqF[:,None]*eqv+(eqP-P[idx])[:,None]*n,m.mid,m.xyz[idx])
            return IF-eqF*L,IH-eqH*L,IJ-eqJ*L,np.sum(eqM*self.north[idx],axis=1)
        fl,hl,jl,nl=eq_correction(l);fr,hr,jr,nr=eq_correction(r)
        FF=F*L+.5*(fl+fr);HH=H*L+.5*(hl+hr);JJ=J*L+.5*(jl+jr)
        # Weight the equilibrium mass quadrature corrections by the SAME
        # reconstructed fractions as the numerical face flux. Cell weights
        # can request outgoing species from an exactly empty cell when the
        # neighbor's reconstructed trace is zero. Energy receives the
        # correspondingly changed sensible/latent/reference part; pressure
        # work and geometric momentum source remain the local reference.
        FV=Fv*L+.5*(vl*fl+vr*fr);FI=Fi*L+.5*(il*fl+ir*fr);FD=Fd*L+.5*(dl*fl+dr*fr)
        HH+=.5*(fl*((cel-ce[l])*T[l]+hlface-h[l])+fr*((cer-ce[r])*T[r]+hrface-h[r]))
        FW=FV+FI
        # All species Rusanov and correction terms algebraically sum to total F;
        # retaining Q39's native F expression makes dry limit exact algebra.
        closure=float(np.max(abs(FD+FW-FF)/np.maximum(1.,lam*(a+b)*L)))
        # Return the actual residual constituent fluxes used by s,w,v updates.
        # The independent direct fluxes above provide the consistency check.
        FD=FF-FW;FI=FW-FV
        rateS=m.accumulate(-FF,FF)/m.area;rateE=m.accumulate(-HH,HH)/m.area
        sourceL=P[l]*self.torque*L;sourceR=-P[r]*self.torque*L
        rateJ=m.accumulate(-JJ+sourceL,JJ+sourceR)/m.area
        self.j_source=m.accumulate(sourceL,sourceR)/m.area
        self.j_flux=JJ
        east=(rateJ-O*R*R*c2*rateS)/(R*c)
        north=m.accumulate((-np.sum(Ml*self.north[l],axis=1)+nl)*L,(np.sum(Mr*self.north[r],axis=1)-nr)*L)/m.area
        rateW=m.accumulate(-FW,FW)/m.area;rateV=m.accumulate(-FV,FV)/m.area
        rhs=np.column_stack((rateS,east[:,None]*self.east+north[:,None]*self.north,rateE,rateW,rateV))
        return rhs,np.column_stack((FF,HH,FW,FV,JJ,FD,FI)),closure


def j_density(q,m,p):return balanced.axial_density(q,m,p)

def gross_donor(q,f,dt,m):
    """Check total and actual dry/vapour/ice fluxes (including corrections).
    Species flux can oppose total flux due composition diffusion. No clipping;
    reject step and retry with half dt; exact zero species allows only inflow.
    """
    masses=np.column_stack((q[:,0],q[:,0]-q[:,5],q[:,6],q[:,5]-q[:,6]))
    fl=f[:,[0,5,3,6]]
    outgoing=dt*m.accumulate(np.maximum(fl,0),np.maximum(-fl,0))/m.area[:,None]
    frac=np.divide(outgoing,masses,out=np.where(outgoing>0.,np.inf,0.),where=masses>0.)
    return float(frac.max()),np.max(frac,axis=0)


class ZeroDonorError(RuntimeError):
    """An exactly empty constituent has a requested outgoing face flux.
    Reducing dt cannot fix its sign; fail closed rather than clipping or retrying.
    """


def require_donor(q,f,dt,m):
    frac,all_frac=gross_donor(q,f,dt,m)
    if np.isinf(frac):raise ZeroDonorError('outgoing flux requested from zero constituent inventory; timestep reduction cannot fix flux sign')
    return frac,all_frac


def run(q,m,p,seconds,*,active=True,limited=True,heat=None,work=True,on_flux=None,dtmax=np.inf,high=True):
    """Flat zero-altitude, SSPRK2 phase-active mixture. Common mass, water,
    vapour, total-energy, absolute-J face fluxes and species books. The callback
    receives only accepted full steps. Local J source is metric term; no split
    Coriolis (Q39 reference balance already includes it), only drag half steps.
    Optional general moist entropy viscosity is deliberately NOT implemented.
    """
    if not np.isfinite(seconds) or seconds<0 or not dtmax>0:raise ValueError('invalid time inputs')
    q=np.asarray(q,float).copy()
    if q.shape!=(m.n,7):raise ValueError('shape')
    quantities(q,p)
    if np.max(abs(np.sum(q[:,1:4]*m.xyz,axis=1)))>1e-10*max(1,np.max(abs(q[:,1:4]))):raise ValueError('non-tangent momentum')
    a=m.area;initial=a@q;j0=j_density(q,m,p);J0=float(a@j0);Jabs0=float(a@abs(j0))
    before=q.copy();q=phase(q,p) if active else q
    netphase=float(a@(q[:,6]-before[:,6]));initial_phase=netphase
    rec=Reconstruction(m,high=high);zero=np.zeros(m.n);t=0.;steps=0;retries=0;Q=0.;dragJ=0.;metricJ=0.;closure=0.;maxdonor=np.zeros(4);donor_retries=0
    Tmin=1e9;Tmax=0.;peak=0.;max_sup=0.;max_sat=0.;minice=1e9;tangent=0.
    def check_phase(x):
        nonlocal Tmin,Tmax,peak,max_sup,max_sat,minice,tangent
        s,u,T,PI,w,v,d,ice,C,R=quantities(x,p);pv=partial_pressure(x,p);es=psat(T)
        Tmin=min(Tmin,float(T.min()));Tmax=max(Tmax,float(T.max()));peak=max(peak,float(np.linalg.norm(u,axis=1).max()));minice=min(minice,float(ice.min()))
        tangent=max(tangent,float(np.max(abs(np.sum(x[:,1:4]*m.xyz,axis=1)))))
        max_sup=max(max_sup,float(np.max(np.maximum(0,(pv-es)/es))))
        cloudy=ice>1e-13
        if np.any(cloudy):max_sat=max(max_sat,float(np.max(abs(pv[cloudy]/es[cloudy]-1))))
    check_phase(q)
    while t<seconds:
        dt=min(seconds-t,bound(q,m,p)*.8,dtmax)
        while True:
            xr=balanced._q37.drag_only(q,m,p,dt/2)
            try:
                x=phase(xr,p) if active else xr
                R1,F1,c1=rec.calc(x,p,limited,work);S1=rec.j_source.copy();Q1=zero if heat is None else np.broadcast_to(heat(t),(m.n,));R1[:,4]+=Q1
                dv1,a1=require_donor(x,F1,dt,m)
                if not dv1<=1-32*np.finfo(float).eps:donor_retries+=1;raise ValueError('gross constituent donor1')
                yr=x+dt*R1;quantities(yr,p)
                y=phase(yr,p) if active else yr
                R2,F2,c2=rec.calc(y,p,limited,work);S2=rec.j_source.copy();Q2=zero if heat is None else np.broadcast_to(heat(t+dt),(m.n,));R2[:,4]+=Q2
                dv2,a2=require_donor(y,F2,dt,m)
                if not dv2<=1-32*np.finfo(float).eps:donor_retries+=1;raise ValueError('gross constituent donor2')
                ye=y+dt*R2;quantities(ye,p)
                z=.5*(x+ye);quantities(z,p)
                zr=balanced._q37.drag_only(z,m,p,dt/2);quantities(zr,p)
                nxt=phase(zr,p) if active else zr
                break
            except (ValueError,FloatingPointError):
                dt*=.5;retries+=1
                if dt<1.e-6:raise RuntimeError('positivity/domain/constituent guard failed')
        d0=x[:,6]-q[:,6];d1=y[:,6]-yr[:,6];d2=nxt[:,6]-z[:,6]
        jd1=j_density(x,m,p)-j_density(q,m,p);jd2=j_density(nxt,m,p)-j_density(z,m,p)
        if on_flux is not None:on_flux(previous=q,old=x,stage1_raw=yr,stage1=y,stage2_raw=ye,final_raw=z,final=nxt,flux1=F1,flux2=F2,heat1=Q1,heat2=Q2,dt=dt,mesh=m,
                                      phase0=d0,phase1=d1,phase2=d2,j_source1=S1,j_source2=S2,drag_j1=jd1,drag_j2=jd2)
        netphase+=float(a@(d0+.5*d1+d2));Q+=float(a@(.5*(Q1+Q2))*dt)
        dragJ+=float(a@(jd1+jd2));metricJ+=float(dt*.5*(a@(S1+S2)));closure=max(closure,c1,c2);maxdonor=np.maximum(maxdonor,np.maximum(a1,a2))
        q=nxt;t+=dt;steps+=1;check_phase(q)
        if steps>1_000_000:raise RuntimeError('runtime guard')
    last=a@q;j=j_density(q,m,p);J=float(a@j);Jscale=max(1.,Jabs0,float(a@abs(j)),abs(dragJ));jres=J-J0-dragJ
    scal=lambda a,b:float((a-b)/max(1.,abs(b)))
    return q,dict(steps=steps,retries=retries,minT=Tmin,maxT=Tmax,peak_speed=peak,minice=minice,max_supersaturation=max_sup,max_cloud_saturation_relative=max_sat,
                total_relative=scal(last[0],initial[0]),dry_relative=scal(last[0]-last[5],initial[0]-initial[5]),water_relative=scal(last[5],initial[5]),
                energy_relative_residual=float((last[4]-initial[4]-Q)/max(1.,abs(initial[4]))),heat_J=Q,
                vapour_budget_relative=float((last[6]-initial[6]-netphase)/max(1.,abs(initial[5]))),net_phase_vapour_kg=netphase,initial_phase_vapour_kg=initial_phase,
                axial_characteristic_Nms=Jscale,axial_residual_Nms=jres,axial_characteristic_relative_residual=jres/Jscale,metric_source_J_integral_Nms=metricJ,
                axial_with_metric_relative_residual=(jres-metricJ)/Jscale,drag_J_Nms=dragJ,closure_relative=closure,donor_retries=donor_retries,
                gross_donor_max_total_dry_vapour_ice=maxdonor.tolist(),tangent_absolute_defect=tangent,mode='q43_active_moist_reconstructed' if high else 'q43_low_baseline')
