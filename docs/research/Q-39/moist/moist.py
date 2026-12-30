"""Q39 research-only moist *sibling* of Q37 flat column dynamics.
SI per horizontal m²: q = [mixture sigma, tangent momentum (3), total E,
water mass (vapour+ice), vapour mass]. Dry mass = sigma-water; ice=water-vapour.
One common mass/constituent/total-energy flux; equilibrium projection at fixed E.
No terrain, radiation, settlement/outfall, real cloud nucleation or CO2 phase.
"""
from pathlib import Path
import sys, importlib.util
from dataclasses import dataclass
import numpy as np

_spec=importlib.util.spec_from_file_location('q37_moist_dry',Path(__file__).resolve().parents[2]/'Q-37'/'core'/'thermo.py')
dry=importlib.util.module_from_spec(_spec);sys.modules[_spec.name]=dry;_spec.loader.exec_module(dry)
Mesh,transport=dry.Mesh,dry.transport

@dataclass(frozen=True)
class Parameters(dry.Parameters):
    Rv: float=461.5
    cpv: float=1871.5 # Q12 representative cv=1410 plus Rv, not a fit
    ci: float=1500.
    Ls: float=2.834e6
    tref: float=180.
    href: float=0. # arbitrary common water enthalpy reference, for gauge check
    Tmin: float=155.
    Tmax: float=250.
    def __post_init__(self):
        x=(self.R,self.cp,self.g,self.rotation,self.drag,self.cfl,self.Rv,self.cpv,self.ci,self.Ls,self.tref,self.href,self.Tmin,self.Tmax)
        if not np.all(np.isfinite(x)):raise ValueError('nonfinite parameter')
        if min(self.R,self.g,self.Rv,self.ci,self.Ls)<=0 or self.cp<=self.R or self.cpv<=self.Rv:raise ValueError('nonphysical gas/thermal parameter')
        if not 110<=self.Tmin<self.Tmax<=273.16 or not self.Tmin<=self.tref<=self.Tmax:raise ValueError('ice thermodynamics domain parameter')
        if min(self.Ls+(self.cpv-self.ci)*(T-self.tref) for T in (self.Tmin,self.Tmax))<=0:raise ValueError('nonpositive sublimation enthalpy in domain')
        if self.drag<0 or not 0<self.cfl<=.45:raise ValueError('invalid drag/CFL')
    @property
    def Lv0(self): return self.Ls-(self.cpv-self.ci)*self.tref


def psat(T):
    """Murphy–Koop H2O ice pressure, Pa; same formula as Q12/clouds."""
    T=np.asarray(T,float)
    if np.any(~np.isfinite(T)) or np.any(T<110) or np.any(T>273.16):raise ValueError('ice saturation domain')
    return np.exp(9.550426-5723.265/T+3.53068*np.log(T)-.00728332*T)


def quantities(q,p,strict=True):
    s=q[:,0]; w=q[:,5]; v=q[:,6]; d=s-w; ice=w-v
    if not np.all(np.isfinite(q)) or np.min(d)<=0 or np.min(w)<0 or np.min(v)<0 or np.min(ice)<0:
        raise ValueError('invalid mass/phase')
    u=q[:,1:4]/s[:,None]
    C=p.cp*d+p.cpv*v+p.ci*ice
    R=p.R*d+p.Rv*v
    T=(q[:,4]-.5*s*np.sum(u*u,axis=1)-p.Lv0*v-p.href*w)/C
    if np.min(T)<=0 or strict and (np.min(T)<p.Tmin or np.max(T)>p.Tmax):raise ValueError('temperature outside cold research domain')
    return s,u,T,R*T,w,v,d,ice,C,R


def state(s,T,w,v,m,p,u=None):
    s,T,w,v=(np.broadcast_to(x,(m.n,)) for x in (s,T,w,v))
    u=np.zeros((m.n,3)) if u is None else np.asarray(u,float)
    E=(p.cp*(s-w)+p.cpv*v+p.ci*(w-v))*T+p.Lv0*v+p.href*w+.5*s*np.sum(u*u,axis=1)
    out=np.column_stack((s,s[:,None]*u,E,w,v))
    quantities(out,p)
    return out


def sat_v(T,s,w,p):
    """Conditional mixed hydrostatic base: p_b=g*s includes suspended ice load.
    Mole fraction from gas only x_v=Rv*v/(Rd*d+Rv*v); p_v=x_v*p_b.
    This is a closure for a uniform mixture, not actual vertical parcel saturation.
    """
    es=psat(T);den=p.g*s-es
    return np.minimum(w,np.divide((p.R/p.Rv)*(s-w)*es,den,out=np.full_like(es,np.inf),where=den>0))


def partial_pressure(q,p):
    s,u,T,PI,w,v,d,ice,C,R=quantities(q,p)
    return p.g*s*p.Rv*v/R


def phase(q,p):
    """Bounded equilibrium at unchanged sigma, momentum, total E, total water.
    Up to roundoff, vapour+ice exactly conserved; either no ice/undersaturated
    or ice & saturated. Source sign from the *actual* vapour change.
    Uses bisection on monotone energy of equilibrium mixtures, not an external heat flux.
    """
    s,u,T,PI,w,v,d,ice,C,R=quantities(q,p)
    # skip exact dry and already-all-vapour unsaturated branches
    mask=(w>0)&((v<w)|(partial_pressure(q,p)>psat(T)))
    if not mask.any():return q.copy()
    S=s[mask];W=w[mask];D=d[mask];H=q[mask,4]-.5*S*np.sum(u[mask]**2,axis=1)-p.href*W
    def candidate(t):
        vv=sat_v(t,S,W,p)
        return (p.cp*D+p.cpv*vv+p.ci*(W-vv))*t+p.Lv0*vv,vv
    lo=np.full(H.shape,p.Tmin);hi=np.full(H.shape,p.Tmax)
    if np.any(candidate(lo)[0]>H) or np.any(candidate(hi)[0]<H):raise ValueError('outside ice-only equilibrium energy bracket')
    # fixed absolute T tolerance << floating-point thermodynamic error
    for _ in range(46):
        mid=.5*(lo+hi);high=candidate(mid)[0]>H
        hi=np.where(high,mid,hi);lo=np.where(high,lo,mid)
    vnew=candidate(.5*(lo+hi))[1]
    out=q.copy();out[mask,6]=vnew
    quantities(out,p)
    return out


def bound(q,m,p):
    s,u,T,PI,w,v,d,ice,C,R=quantities(q,p)
    # frozen acoustic upper-closure speed; no latent sound-speed derivative fit
    a=np.linalg.norm(u,axis=1)+np.sqrt((1+R/C)*PI/s)
    f=np.maximum(a[m.l],a[m.r])*m.length
    return p.cfl*np.min(m.area/m.accumulate(f,f))


class Reconstruction(dry.Reconstruction):
    """Q37 log(sigma), velocity and log(T) MUSCL; piecewise-constant fractions.
    Constituent and energy flux use same Rusanov acoustic lambda, normal/shear
    split as Q37. Sum of dry+vapour+ice flux = common total mass flux.
    """
    def calc(self,q,p,limited=True,work=True):
        m=self.m; s,vel,T,P,w,v,d,ice,C,R=quantities(q,p)
        ln=np.log(s); vp=np.einsum('ni,nji->nj',vel,self.basis)
        vnb=transport(vel[self.nb].reshape(-1,3),m.xyz[self.nb].reshape(-1,3),np.repeat(m.xyz,3,axis=0)).reshape(m.n,3,3)
        vn=np.einsum('nki,nji->nkj',vnb,self.basis)
        base=np.column_stack((ln,vp,np.log(T)))
        neigh=np.concatenate((ln[self.nb][:,:,None],vn,np.log(T[self.nb])[:,:,None]),axis=2)
        slope=np.einsum('njk,nkd->njd',self.L,neigh-base[:,None,:])
        inc=np.einsum('nkj,njd->nkd',self.face,slope)
        if limited:
            mn=np.minimum(base,neigh.min(axis=1));mx=np.maximum(base,neigh.max(axis=1));eps=1e-14
            ratio=np.where(inc>eps,(mx-base)[:,None,:]/np.maximum(inc,eps),np.where(inc< -eps,(mn-base)[:,None,:]/np.minimum(inc,-eps),1.))
            inc*=np.clip(ratio.min(axis=1),0,1)[:,None,:]
        vals=base[:,None,:]+inc
        l,r=m.l,m.r;left=vals[l,self.left_idx];right=vals[r,self.right_idx]
        u=transport(np.einsum('ni,nij->nj',left[:,1:3],self.basis[l]),m.xyz[l],m.mid)
        vv=transport(np.einsum('ni,nij->nj',right[:,1:3],self.basis[r]),m.xyz[r],m.mid)
        TL=T[l]*np.exp(left[:,3]-base[l,3]);TR=T[r]*np.exp(right[:,3]-base[r,3])
        a=s[l]*np.exp(left[:,0]-base[l,0]);b=s[r]*np.exp(right[:,0]-base[r,0])
        # Fractions relative to total mixture are cellwise constant; dry exact identity.
        fw=w/s; fv=v/s
        aw=a*fw[l];bw=b*fw[r];av=a*fv[l];bv=b*fv[r]
        ad=a-aw;bd=b-bw
        ar=p.R*ad+p.Rv*av;br=p.R*bd+p.Rv*bv
        ac=p.cp*ad+p.cpv*av+p.ci*(aw-av);bc=p.cp*bd+p.cpv*bv+p.ci*(bw-bv)
        PL=ar*TL;PR=br*TR
        n=m.normal;un=np.sum(u*n,axis=1);vn=np.sum(vv*n,axis=1)
        lam=np.maximum(abs(un)+np.sqrt((1+ar/ac)*PL/a),abs(vn)+np.sqrt((1+br/bc)*PR/b))
        lamt=np.maximum(abs(un),abs(vn))
        def constituent(x,y):return .5*(x*un+y*vn-lam*(y-x))
        F=constituent(a,b);Fw=constituent(aw,bw);Fv=constituent(av,bv)
        jump=b[:,None]*vv-a[:,None]*u;normal=np.sum(jump*n,axis=1)[:,None]*n
        momentum=.5*((a*un)[:,None]*u+(b*vn)[:,None]*vv-lam[:,None]*normal-lamt[:,None]*(jump-normal))
        Pface=.5*(PL+PR)
        Ml=transport(momentum+(Pface-P[l])[:,None]*n,m.mid,m.xyz[l])
        Mr=transport(momentum+(Pface-P[r])[:,None]*n,m.mid,m.xyz[r])
        EL=ac*TL+p.Lv0*av+p.href*aw+.5*a*np.sum(u*u,axis=1)
        ER=bc*TR+p.Lv0*bv+p.href*bw+.5*b*np.sum(vv*vv,axis=1)
        KL=.5*a*np.sum((u-un[:,None]*n)**2,axis=1);KR=.5*b*np.sum((vv-vn[:,None]*n)**2,axis=1)
        H=.5*((EL+(PL if work else 0))*un+(ER+(PR if work else 0))*vn-lam*(ER-EL-(KR-KL))-lamt*(KR-KL))
        L=m.length
        rhs=m.accumulate(np.column_stack((-F,-Ml,-H,-Fw,-Fv))*L[:,None],np.column_stack((F,Mr,H,Fw,Fv))*L[:,None])/m.area[:,None]
        rhs[:,1:4]-=np.sum(rhs[:,1:4]*m.xyz,axis=1)[:,None]*m.xyz
        return rhs,np.column_stack((F,H,Fw,Fv))*L[:,None]


def rotate(q,m,p,dt):return dry.rotate(q,m,p,dt)


def run(q,m,p,seconds,*,active=True,limited=True,heat=None,work=True,on_flux=None,dtmax=np.inf):
    """SSPRK2 transport + equilibrium after rotation, stage1 and final rotation.
    All accepted arrays exposed for independent ledger; water phase conversion only
    modifies vapour mass, never total energy. Finite heat from caller is external.
    Exact initial input projected at t=0 when active=True; explicitly reported.
    """
    if not np.isfinite(seconds) or seconds<0 or not 0<p.cfl<=.45 or p.drag<0 or not (dtmax>0):raise ValueError('invalid inputs')
    q=np.asarray(q,float).copy()
    if q.shape!=(m.n,7):raise ValueError('shape')
    quantities(q,p)
    if np.max(abs(np.sum(q[:,1:4]*m.xyz,axis=1)))>1e-10*max(1,np.max(abs(q[:,1:4]))):raise ValueError('non-tangent momentum')
    a=m.area;initial=a@q;before=q.copy();q=phase(q,p) if active else q
    netphase=float(a@(q[:,6]-before[:,6]));initial_phase=netphase
    rec=Reconstruction(m);zero=np.zeros(m.n);t=0.;steps=0;retries=0;Q=0.
    Tmin=1e9;Tmax=0.;peak=0.;max_sup=0.;max_sat=0.;minice=1e9
    def check_phase(x):
        nonlocal Tmin,Tmax,peak,max_sup,max_sat,minice
        s,u,T,PI,w,v,d,ice,C,R=quantities(x,p)
        pv=partial_pressure(x,p);es=psat(T)
        Tmin=min(Tmin,float(T.min()));Tmax=max(Tmax,float(T.max()));peak=max(peak,float(np.linalg.norm(u,axis=1).max()));minice=min(minice,float(ice.min()))
        max_sup=max(max_sup,float(np.max(np.maximum(0,(pv-es)/es))))
        cloudy=ice>1e-13
        if np.any(cloudy):max_sat=max(max_sat,float(np.max(abs(pv[cloudy]/es[cloudy]-1))))
    check_phase(q)
    while t<seconds:
        dt=min(seconds-t,bound(q,m,p)*.8,dtmax)
        while True:
            xr=rotate(q,m,p,dt/2)
            try:
                x=phase(xr,p) if active else xr
                R1,F1=rec.calc(x,p,limited,work);Q1=zero if heat is None else np.broadcast_to(heat(t),(m.n,));R1[:,4]+=Q1
                yr=x+dt*R1;quantities(yr,p)
                y=phase(yr,p) if active else yr
                R2,F2=rec.calc(y,p,limited,work);Q2=zero if heat is None else np.broadcast_to(heat(t+dt),(m.n,));R2[:,4]+=Q2
                ye=y+dt*R2;quantities(ye,p)
                z=.5*(x+ye);quantities(z,p)
                zr=rotate(z,m,p,dt/2);quantities(zr,p)
                nxt=phase(zr,p) if active else zr
                break
            except (ValueError,FloatingPointError):
                dt*=.5;retries+=1
                if dt<1.e-6:raise RuntimeError('positivity/domain failed')
        delta0=x[:,6]-q[:,6];delta1=y[:,6]-yr[:,6];delta2=nxt[:,6]-z[:,6]
        if on_flux is not None:on_flux(previous=q,old=x,stage1_raw=yr,stage1=y,stage2_raw=ye,final_raw=z,final=nxt,flux1=F1,flux2=F2,heat1=Q1,heat2=Q2,dt=dt,mesh=m,phase0=delta0,phase1=delta1,phase2=delta2)
        netphase+=float(a@(delta0+.5*delta1+delta2));Q+=float(a@(.5*(Q1+Q2))*dt)
        q=nxt;t+=dt;steps+=1;check_phase(q)
        if steps>1_000_000:raise RuntimeError('runtime guard')
    last=a@q;scal=lambda a,b:float((a-b)/max(1.,abs(b)))
    return q,dict(steps=steps,retries=retries,minT=Tmin,maxT=Tmax,peak_speed=peak,minice=minice,max_supersaturation=max_sup,max_cloud_saturation_relative=max_sat,
                total_relative=scal(last[0],initial[0]),dry_relative=scal(last[0]-last[5],initial[0]-initial[5]),water_relative=scal(last[5],initial[5]),
                energy_relative_residual=float((last[4]-initial[4]-Q)/max(1.,abs(initial[4]))),heat_J=Q,
                vapour_budget_relative=float((last[6]-initial[6]-netphase)/max(1.,abs(initial[5]))),net_phase_vapour_kg=netphase,initial_phase_vapour_kg=initial_phase)
