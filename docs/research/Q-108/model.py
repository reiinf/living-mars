"""Q108 simultaneous common moist two-layer spherical operator.
Q84 geometry/kick/axial flux, Q101 equilibrium pressure geometry, actual Q66 donor guard.
"""
from pathlib import Path
import sys, importlib.util, math, hashlib, json, zipfile, io
from dataclasses import replace
from types import SimpleNamespace
import numpy as np
P=Path(__file__).resolve().parent; D=P.parent

def load(name,path):
    s=importlib.util.spec_from_file_location(name,path); m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q101=load('q108_q101',D/'Q-101/model.py')
q84=q101.q95.q84
q66=load('q108_q66',D/'Q-66/sphere/core.py')
col=q101.col; th=col.th;p=q101.p
G,R,CP,OMEGA=q84.G,q84.R,q84.CP,q84.OMEGA
assert (G,R,CP)==(p.g,p.R,p.cp)

q102=load('q108_q102',D/'Q-102/model.py')
constituent=q102.constituent

# Pressure-coordinate Q49 scaling adapter: if sigma' = f sigma and all
# q8 extensive columns scale equally, the representative pressure g sigma'
# equals actual layer base pressure. Ratios, velocity, T and equilibrium
# fractions are invariant; divide the actual Q49 projection by f. Upper f=1.
def project_layer(q,over,p0=p):
    q=np.asarray(q,float);over=np.asarray(over,float)
    f=over/q[:,0]
    if np.any(~np.isfinite(f)) or np.any(f<1-1e-14):raise ValueError('finite positive overburden')
    raw,T=th.equilibrium(q*f[:,None],p0)
    # Projection must not roundtrip or change conservative q8 fields.
    out=q.copy();out[:,6:8]=raw[:,6:8]/f[:,None]
    # Dependent I rounding at all-vapour all-liquid endpoints: retain exact
    # intended zero stock rather than tiny positive/negative ghost phase.
    vapor=(raw[:,6]==raw[:,5]);out[vapor,6]=q[vapor,5]
    liquid=(raw[:,5]-raw[:,6]==raw[:,7])&(~vapor);out[liquid,7]=q[liquid,5]-out[liquid,6]
    th.masses(out)
    return out,T

def geometry(q,z,p0=p):
    if p0!=replace(p,href=p0.href):raise ValueError('only enthalpy reference may vary')
    q=np.asarray(q,float);z=np.asarray(z,float)
    if q.ndim!=3 or q.shape[1:]!=(2,8) or z.shape!=(len(q),) or not np.all(np.isfinite(z)):raise ValueError('two layers per finite column')
    Q=q.copy();Q[:,0],Tl=project_layer(q[:,0],q[:,:,0].sum(axis=1),p0);Q[:,1],Tu=th.equilibrium(q[:,1],p0);T=np.column_stack((Tl,Tu))
    s=Q[:,:,0];w=Q[:,:,5];v=Q[:,:,6];d=s-w
    if np.any(w/d>.02):raise ValueError('trace water 2% (no optics)')
    u=Q[:,:,1:4]/s[:,:,None];K=.5*s*np.sum(u*u,axis=2);H=Q[:,:,4]-K
    Pb=G*s.sum(axis=1);Pi=G*s[:,1];A=(p0.R*d+p0.Rv*v)*T
    h=A[:,0]/(G*s[:,0])*np.log(Pb/Pi);zi=z+h
    E=H+K+G*s*z[:,None]+np.column_stack((-Pi*h,Pi*h))
    return Q,dict(T=T,Pb=Pb,Pi=Pi,PiInt=A,h=h,zi=zi,E=E,H=H,K=K,s=s,u=u)

def heat_capacity(q,T,p0):
    X=constituent(q);out=p0.cp*X[:,:,0]+p0.cpv*X[:,:,1]
    for k,i in [('ice',2),('liquid',3)]:
        mask=X[:,:,i]>16*np.finfo(float).eps*q[:,:,5]
        if np.any(mask):out[mask]+=X[:,:,i][mask]*th.phase_cp(T[mask],k,p0)
    return out

def validate_mesh(m):
    if m.n not in (320,1280) or len(m.l)!=m.n*3//2 or not np.array_equal(m.accumulate(np.ones(len(m.l)),np.ones(len(m.r))),np.full(m.n,3.)):
        raise ValueError('requires complete 320/1280 triangular sphere, no boundary walls')
    arc=q84.arc(m)
    if np.max(abs(q84.div(m,arc)))>1e-12*max(abs(arc)):raise ValueError('mesh Killing arc not closed')

def solve_lower(row,over,Hfixed,c,hfac,h0,p0):
    # Same exact equation as Q102. A vector safeguarded fixed point uses
    # Q49 phase projection at actual overburden. Fallback actual Q102 scalar
    # bisection only where convergence/domain not established.
    s=row[:,0];W=row[:,5];D0=s-W;K=.5*np.sum(row[:,1:4]**2,axis=1)/s
    if np.any(abs(c)*hfac>1.5):raise ValueError('moving work pressure contraction guard')
    dry=W==0;out=row.copy();T=np.empty(len(row));h=np.empty(len(row));ni=np.zeros(len(row),int)
    hc=hfac*p0.R/p0.cp
    H=Hfixed[dry]/(1-c[dry]*hc[dry]);T[dry]=H/(p0.cp*D0[dry]);h[dry]=hc[dry]*H
    if np.any((T[dry]<p0.Tmin)|(T[dry]>p0.Tmax)):raise ValueError('dry work outside temperature range')
    out[dry,4]=H+K[dry];ni[dry]=1
    ix=np.flatnonzero(~dry)
    if len(ix):
        def endpoint(Tt,kind):
            v=th.th.sat_v(np.full(len(ix),Tt),over[ix],W[ix]*over[ix]/s[ix],p0,kind)*s[ix]/over[ix]
            return p0.cp*D0[ix]*Tt+v*th.phase_enthalpy(Tt,'vapour',p0)+(W[ix]-v)*th.phase_enthalpy(Tt,kind,p0)
        lo=endpoint(p0.Tmin,'ice');hi=endpoint(p0.Tmax,'liquid');H=np.clip(Hfixed[ix]+c[ix]*h0[ix],lo,hi)
        done=np.zeros(len(ix),bool)
        for k in range(1,21):
            active=np.flatnonzero(~done)
            if not len(active):break
            j=ix[active];x=row[j].copy();x[:,4]=H[active]+K[j]
            y,t=project_layer(x,over[j],p0);hh=hfac[j]*(p0.R*D0[j]+p0.Rv*y[:,6])*t
            err=H[active]-c[j]*hh-Hfixed[j];target=np.maximum(2e-8,8*np.finfo(float).eps*np.abs(Hfixed[j]))
            ok=abs(err)<=target;good=j[ok];done[active[ok]]=True
            out[good]=y[ok];T[good]=t[ok];h[good]=hh[ok];ni[good]=k
            bad=active[~ok];H[bad]=np.clip(Hfixed[ix[bad]]+c[ix[bad]]*hh[~ok],lo[bad],hi[bad])
        for j in ix[~done]:
            pp=replace(p0,g=G*over[j]/s[j]);out[j],T[j],h[j],ni[j]=q102.root_lower(row[j],pp,Hfixed[j],c[j],hfac[j]);ni[j]+=20
    return out,T,h,ni

def checked_donors(q,F,FE,Fspecies,FJA,dt,m):
    """Aggregate actual outgoing masses across every incident face and species."""
    maxdon=np.zeros(5)
    for k in range(2):
        # Actual Q66 inherited Q49 finite species donor check, using its flux
        # interface [F,E,W,V,J,D,I,L] for our Q84 shared upwind constituent flux.
        Fs=Fspecies[:,k];packed=np.column_stack((F[:,k],FE[:,k],Fs[:,1:].sum(axis=1),Fs[:,1],FJA[:,k],Fs[:,0],Fs[:,2],Fs[:,3]))
        fraction, fd=q66.base.require_donor(q[:,k],packed,dt,m);maxdon=np.maximum(maxdon,fd)
        if fraction>.2:raise ValueError('finite independent constituent donor bound')
    return maxdon

def step(q,z,m,dt,omega=OMEGA,*,work=True,p0=p):
    if not np.isfinite(dt) or dt<=0 or not np.isfinite(omega) or abs(omega)>.001:raise ValueError('finite time and omega')
    validate_mesh(m);q,a=geometry(q,z,p0);s,u=a['s'],a['u'];z=np.asarray(z,float);A=m.area;L=m.length;l,r=m.l,m.r
    if np.max(abs(np.sum(u*m.xyz[:,None,:],axis=2)))>1e-9:raise ValueError('tangent velocity')
    c,e,n=q84.basis(m);I=q84.arc(m)
    # Same frozen pressure characteristic as Q84 in dry limit and gas pressure
    # integral/finite material heat capacity of Q49 in moist limit.
    Csum=heat_capacity(q,a['T'],p0);Rsum=p0.R*(q[:,:,0]-q[:,:,5])+p0.Rv*q[:,:,6]
    if np.any(Csum<=Rsum) or np.any(Rsum<=0):raise ValueError('positive acoustic capacity')
    speed=np.sqrt((1+Rsum/(Csum-Rsum))*a['PiInt']/s)+np.linalg.norm(u,axis=2)
    vmax=float(speed.max());acoustic=float(dt*np.max(m.accumulate(L,L)/A)*vmax)
    if acoustic>.5 or abs(2*omega*dt)>.25:raise ValueError('acoustic/Coriolis bound')
    parts=q84.forces(a,z,m);df=parts.sum(axis=0)
    imp=-.5*dt*L[:,None,None]*df[:,:,None]*m.normal[:,None,:];dvec=q84.scat(m,q84.trans(imp,m.mid,m.xyz[l]),q84.trans(imp,m.mid,m.xyz[r]))/A[:,None,None]
    J0=q84.Jdensity(m,s,u,omega);pf=.5*(a['PiInt'][l]+a['PiInt'][r]);FJP=pf*I[:,None];St=-parts[1]*I[:,None];Si=-parts[2]*I[:,None]
    # All actual edges, no Q102 missing-arc wall closure. Axial pressure
    # flux telescopes on the full sphere, terrain/interface real source only.
    pd=q84.div(m,FJP);td=q84.source(m,St);iid=q84.source(m,Si)
    Jk=np.asarray(np.asarray(J0,np.longdouble)+dt*(pd+td+iid)/A[:,None],float)
    ue=np.sum(u*e[:,None,:],axis=2);cor=-2*omega*m.xyz[:,2,None]*s*ue
    north=np.sum((s[:,:,None]*u+dvec)*n[:,None,:],axis=2)+dt*cor
    relk=Jk-omega*m.radius**2*c[:,None]**2*s;kicked=relk[:,:,None]/(m.radius*c[:,None,None])*e[:,None,:]+north[:,:,None]*n[:,None,:];uk=kicked/s[:,:,None]
    ul=q84.trans(uk[l],m.xyz[l],m.mid);ur=q84.trans(uk[r],m.xyz[r],m.mid);uf=.5*np.sum((ul+ur)*m.normal[:,None,:],axis=2);don=np.where(uf>=0,l[:,None],r[:,None]);j=np.arange(2)[None,:]
    F=L[:,None]*uf*s[don,j];vel=np.where((uf>=0)[:,:,None],ul,ur);FM=F[:,:,None]*vel;FE=L[:,None]*uf*(a['E'][don,j]+pf)
    FJA=F*(m.radius*np.cross(m.mid[:,None,:],vel)[:,:,2]+omega*m.radius**2*(1-m.mid[:,2,None]**2))
    stocks=constituent(q);Fspecies=F[:,:,None]*stocks[don,j]/s[don,j,None]
    maxdon=checked_donors(q,F,FE,Fspecies,FJA,dt,m)
    rawstock=stocks+dt*q84.scat(m,-Fspecies,Fspecies)/A[:,None,None]
    sn=s+dt*q84.scat(m,-F,F)/A[:,None];adv=dt*q84.scat(m,q84.trans(-FM,m.mid,m.xyz[l]),q84.trans(FM,m.mid,m.xyz[r]))/A[:,None,None]
    if np.any(rawstock < -1e-12) or np.any(sn<=0):raise ValueError('negative mass stock')
    ad=q84.div(m,FJA);Jn=np.asarray(np.asarray(Jk,np.longdouble)+dt*ad/A[:,None],float);reln=Jn-omega*m.radius**2*c[:,None]**2*sn;north=np.sum((kicked+adv)*n[:,None,:],axis=2);mom=reln[:,:,None]/(m.radius*c[:,None,None])*e[:,None,:]+north[:,:,None]*n[:,None,:];un=mom/sn[:,:,None];K=.5*sn*np.sum(un*un,axis=2)
    Eprov=a['E']+dt*q84.scat(m,-FE,FE)/A[:,None];Pn=G*sn[:,1];Pmid=.5*(a['Pi']+Pn) if work else np.zeros(len(s));beta=np.log(G*sn.sum(axis=1)/Pn)/(G*sn[:,0])
    raw=np.zeros_like(q);raw[:,:,0]=sn;raw[:,:,1:4]=mom;raw[:,:,5]=rawstock[:,:,1:].sum(axis=2);raw[:,:,6]=rawstock[:,:,1];raw[:,:,7]=rawstock[:,:,3]
    rawconst=constituent(raw);discrepancy=float(np.max(abs(rawconst-rawstock)))
    if discrepancy>1e-9:raise ArithmeticError('independent constituent representation')
    offset=G*z[:,None]*sn
    Hfixed=Eprov[:,0]-K[:,0]-offset[:,0]+Pmid*a['h']
    low,Tlow,hh,ni=solve_lower(raw[:,0],sn.sum(axis=1),Hfixed,Pn-Pmid,beta,a['h'],p0)
    W=Pmid*(hh-a['h']);nxt=raw.copy();nxt[:,0]=low
    nxt[:,1,4]=Eprov[:,1]+W-offset[:,1]-Pn*hh
    nxt[:,1],_=th.equilibrium(nxt[:,1],p0)
    nxt,b=geometry(nxt,z,p0)
    phi=.5*(hh+a['h'])*(Pn-a['Pi']);identity=Pn*hh-a['Pi']*a['h']-W-phi if work else np.zeros(m.n)
    expected=a['E']+dt*q84.scatter_ind(m,FE)/A[:,None]+np.column_stack((-W,W));actualJ=q84.Jdensity(m,sn,un,omega)
    je=np.asarray(J0,np.longdouble)+dt*(q84.scatter_ind(m,FJP+FJA)+td+iid)/A[:,None]
    relJ=float(np.max(abs(actualJ-je)/(sn*m.radius*vmax)))
    localE=float(np.max(abs(b['E']-expected)));localS=float(np.max(abs(constituent(nxt)[:,:,0]-rawstock[:,:,0])))
    if localE>4e-6 or np.max(abs(identity))>2e-6 or relJ>1e-11 or localS>1e-8:raise ArithmeticError('moving work/species/axial ledger')
    vv=nxt[:,:,6];pv=np.column_stack((b['Pb'],b['Pi']))*p0.Rv*vv/(p0.R*(nxt[:,:,0]-nxt[:,:,5])+p0.Rv*vv);es=np.empty_like(pv)
    for kind,mask in [('ice',b['T']<=th.TM),('liquid',b['T']>th.TM)]:
        if np.any(mask):es[mask]=th.psat(b['T'][mask],kind)
    supersat=float(np.max(np.maximum(0.,pv-es)));cloud=nxt[:,:,5]-vv>1e-9;cloudErr=float(np.max(abs(pv[cloud]/es[cloud]-1.))) if np.any(cloud) else 0.
    if supersat>1e-7 or cloudErr>1e-8:raise ArithmeticError('phase saturation guard')
    active=(dt*abs(F)/(A[l,None]*s[l])>1e-10).astype(float);activeR=(dt*abs(F)/(A[r,None]*s[r])>1e-10).astype(float)
    multi=int(np.sum(np.max(m.accumulate(active,activeR),axis=1)>=2))
    gross=m.accumulate(np.maximum(F,0),np.maximum(-F,0));outActive=((F>0)&(active>0)).astype(float);outActiveR=((F<0)&(activeR>0)).astype(float);multiDonor=int(np.sum(np.max(m.accumulate(outActive,outActiveR),axis=1)>=2))
    return nxt,dict(supersatPa=supersat,cloudSaturationRelative=cloudErr,multi=multi,multiDonor=multiDonor,F=F,FE=FE,Fspecies=Fspecies,FJP=FJP,FJA=FJA,St=St,Si=Si,work=W,phi=phi,rawstock=rawstock,rawconst=rawconst,phase_delta=constituent(nxt)-rawconst,Pi0=a['Pi'],Pi1=b['Pi'],h0=a['h'],h1=b['h'],local_E=localE,local_J=relJ,work_product=float(np.max(abs(identity))),species_representation=discrepancy,local_dry=localS,donor=maxdon,acoustic=acoustic,iterations=ni,forces=parts)

