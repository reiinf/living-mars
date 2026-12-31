"""Q102 paired moving hydrostatic moist-layer edge. Bounded isolated edge only.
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
q101=load('q102_q101',D/'Q-101/model.py')
q84=q101.q95.q84
q66=load('q102_q66',D/'Q-66/sphere/core.py')
col=q101.col; th=col.th;p=q101.p
G,R,CP,OMEGA=q84.G,q84.R,q84.CP,q84.OMEGA
assert (G,R,CP)==(p.g,p.R,p.cp)

class Pair:
    """One *actual* face and adjacent cells from Q84/Q59 320-cell mesh."""
    def __init__(self,m,k):
        self.ids=np.array([m.l[k],m.r[k]]);self.edge=int(k); self.n=2
        self.xyz=m.xyz[self.ids].copy();self.area=m.area[self.ids].copy();self.radius=m.radius
        self.mid=m.mid[k:k+1].copy(); self.normal=m.normal[k:k+1].copy(); self.length=m.length[k:k+1].copy()
        self.l=np.array([0]);self.r=np.array([1])
    def accumulate(self,l,r):
        return np.concatenate((np.asarray(l),np.asarray(r)),axis=0)

def geometry(q,z,p0=p):
    """Q101/Q62 hydrostatic H+KE geometry with moving horizontal momentum."""
    if p0!=replace(p,href=p0.href):raise ValueError('only the common water energy datum may vary')
    q=np.asarray(q,float);z=np.asarray(z,float)
    if q.shape!=(2,2,8) or z.shape!=(2,) or not np.all(np.isfinite(z)):raise ValueError('two finite columns required')
    Q=[];T=[]
    for i in range(2):
        x,t=col.q55.project(q[i],p0);Q.append(x);T.append(t)
    Q=np.array(Q);T=np.array(T)
    s=Q[:,:,0];w=Q[:,:,5];v=Q[:,:,6];d=s-w
    if np.any(w/d>.02):raise ValueError('research trace water limit 2% (no optics)')
    u=Q[:,:,1:4]/s[:,:,None];K=.5*s*np.sum(u*u,axis=2);H=Q[:,:,4]-K
    Pb=G*s.sum(axis=1);Pi=G*s[:,1];A=(p0.R*d+p0.Rv*v)*T
    h=A[:,0]/(G*s[:,0])*np.log(Pb/Pi);zi=z+h
    E=H+K+G*s*z[:,None]+np.column_stack((-Pi*h,Pi*h))
    return Q,dict(T=T,Pb=Pb,Pi=Pi,PiInt=A,h=h,zi=zi,E=E,H=H,K=K,s=s,u=u)

def constituent(q):
    s=q[:,:,0];W=q[:,:,5];V=q[:,:,6];L=q[:,:,7];I=(W-V)-L
    tol=16*np.finfo(float).eps*np.maximum(W,V+L)
    if np.any(I< -tol) or np.any(V<0) or np.any(L<0) or np.any(s-W<=0):raise ValueError('invalid phase masses')
    return np.stack((s-W,V,np.maximum(I,0.),L),axis=-1)

def root_lower(row,pp,Hfixed,c,hfac):
    """Solve H_l − c*h(H_l)=Hfixed at new overburden and moving KE.
    Bracket certified by actual Q49 equilibria at caloric endpoints; bisection
    fails closed outside domain or nonconvergent. Dry linear case exact.
    row contains already moved s, momentum and four constituent masses.
    """
    s, W=row[0],row[5];D0=s-W;K=.5*np.dot(row[1:4],row[1:4])/s
    if abs(c)*hfac>1.5:raise ValueError('moving work pressure contraction guard')
    if W==0:
        hcoef=hfac*pp.R*D0/(pp.cp*D0)
        H=Hfixed/(1-c*hcoef)
        if not pp.Tmin<=H/(pp.cp*D0)<=pp.Tmax:raise ValueError('dry work outside temperature range')
        row=row.copy();row[4]=H+K;x,T=th.equilibrium(row[None,:],pp);return x[0],float(T[0]),hcoef*H,1
    def endpoint(T,kind):
        a=np.array([T]);v=float(th.th.sat_v(a,np.array([s]),np.array([W]),pp,kind)[0]);cond=W-v
        H=pp.cp*D0*T+v*th.phase_enthalpy(T,'vapour',pp)+cond*th.phase_enthalpy(T,kind,pp)
        return float(H),hfac*(pp.R*D0+pp.Rv*v)*T
    lo,hl=endpoint(pp.Tmin,'ice');hi,hh=endpoint(pp.Tmax,'liquid')
    if not lo-c*hl <= Hfixed <= hi-c*hh:raise ValueError('coupled phase/work outside domain')
    # With positive heat capacity and stable vapour monotonicity, h grows with H.
    # |c| is limited by <=20% aggregate donor and trace-water bound. Explicitly
    # check numerical bracket contraction, no universal entropy claim.
    x=row.copy(); n=0
    for n in range(1,70):
        H=.5*(lo+hi);x[4]=H+K;y,T=th.equilibrium(x[None,:],pp);T=float(T[0]);y=y[0]
        h=hfac*(pp.R*D0+pp.Rv*y[6])*T
        residual=H-c*h-Hfixed
        if abs(residual)<=max(2e-8,8*np.finfo(float).eps*abs(Hfixed)):return y,T,h,n
        if residual<0:lo=H
        else:hi=H
    raise ValueError('coupled phase/work inversion did not converge')

def step(q,z,m,dt,omega=OMEGA,*,walls=True,work=True,p0=p):
    if not np.isfinite(dt) or dt<=0 or not np.isfinite(omega) or abs(omega)>.001:raise ValueError('finite time and omega')
    q,a=geometry(q,z,p0);s,u=a['s'],a['u'];z=np.asarray(z,float);A=m.area;L=m.length;l,r=m.l,m.r
    if np.max(abs(np.sum(u*m.xyz[:,None,:],axis=2)))>1e-9:raise ValueError('tangent velocity')
    c,e,n=q84.basis(m);I=q84.arc(m)
    # Same frozen pressure characteristic as Q84 in dry limit and gas pressure
    # integral/finite material heat capacity of Q49 in moist limit.
    speed=[]
    for j in range(2):
        pp=col.q55.layer_params(q[j],p0)
        for k in range(2):
            v=th.quantities(q[j,k:k+1],pp[k]);Rsum=v[-2][0];Csum=v[-3][0]
            if not Csum>Rsum>0:raise ValueError('positive acoustic capacity')
            speed.append(np.sqrt((1+Rsum/(Csum-Rsum))*a['PiInt'][j,k]/s[j,k])+np.linalg.norm(u[j,k]))
    acoustic=float(dt*np.max(m.accumulate(L,L)/A)*max(speed))
    if acoustic>.5 or abs(2*omega*dt)>.25:raise ValueError('acoustic/Coriolis bound')
    parts=q84.forces(a,z,m);df=parts.sum(axis=0)
    imp=-.5*dt*L[:,None,None]*df[:,:,None]*m.normal[:,None,:];dvec=q84.scat(m,q84.trans(imp,m.mid,m.xyz[l]),q84.trans(imp,m.mid,m.xyz[r]))/A[:,None,None]
    J0=q84.Jdensity(m,s,u,omega);pf=.5*(a['PiInt'][l]+a['PiInt'][r]);FJP=pf*I[:,None];St=-parts[1]*I[:,None];Si=-parts[2]*I[:,None]
    # Pair is NOT closed spherical geometry. Optional impermeable-wall pressure
    # counterflux closes omitted oriented arcs: outward arcs sum to zero per cell.
    # The wall's axial torque is explicitly recorded, no pressure work at fixed wall.
    wall=np.concatenate((a['PiInt'][l]*I[:,None],-a['PiInt'][r]*I[:,None]),axis=0) if walls else np.zeros((2,2))
    pd=q84.div(m,FJP);td=q84.source(m,St);iid=q84.source(m,Si)
    Jk=np.asarray(np.asarray(J0,np.longdouble)+dt*(pd+td+iid+wall)/A[:,None],float)
    ue=np.sum(u*e[:,None,:],axis=2);cor=-2*omega*m.xyz[:,2,None]*s*ue
    north=np.sum((s[:,:,None]*u+dvec)*n[:,None,:],axis=2)+dt*cor
    relk=Jk-omega*m.radius**2*c[:,None]**2*s;kicked=relk[:,:,None]/(m.radius*c[:,None,None])*e[:,None,:]+north[:,:,None]*n[:,None,:];uk=kicked/s[:,:,None]
    ul=q84.trans(uk[l],m.xyz[l],m.mid);ur=q84.trans(uk[r],m.xyz[r],m.mid);uf=.5*np.sum((ul+ur)*m.normal[:,None,:],axis=2);don=np.where(uf>=0,l[:,None],r[:,None]);j=np.arange(2)[None,:]
    F=L[:,None]*uf*s[don,j];vel=np.where((uf>=0)[:,:,None],ul,ur);FM=F[:,:,None]*vel;FE=L[:,None]*uf*(a['E'][don,j]+pf)
    FJA=F*(m.radius*np.cross(m.mid[:,None,:],vel)[:,:,2]+omega*m.radius**2*(1-m.mid[:,2,None]**2))
    stocks=constituent(q);Fspecies=F[:,:,None]*stocks[don,j]/s[don,j,None]
    maxdon=np.zeros(5)
    for k in range(2):
        # Actual Q66 inherited Q49 finite species donor check, using its flux
        # interface [F,E,W,V,J,D,I,L] for our Q84 shared upwind constituent flux.
        Fs=Fspecies[:,k];packed=np.column_stack((F[:,k],FE[:,k],Fs[:,1:].sum(axis=1),Fs[:,1],FJA[:,k],Fs[:,0],Fs[:,2],Fs[:,3]))
        fraction, fd=q66.base.require_donor(q[:,k],packed,dt,m);maxdon=np.maximum(maxdon,fd)
        if fraction>.2:raise ValueError('finite independent constituent donor bound')
    rawstock=stocks+dt*q84.scat(m,-Fspecies,Fspecies)/A[:,None,None]
    sn=s+dt*q84.scat(m,-F,F)/A[:,None];adv=dt*q84.scat(m,q84.trans(-FM,m.mid,m.xyz[l]),q84.trans(FM,m.mid,m.xyz[r]))/A[:,None,None]
    if np.any(rawstock < -1e-12) or np.any(sn<=0):raise ValueError('negative mass stock')
    ad=q84.div(m,FJA);Jn=np.asarray(np.asarray(Jk,np.longdouble)+dt*ad/A[:,None],float);reln=Jn-omega*m.radius**2*c[:,None]**2*sn;north=np.sum((kicked+adv)*n[:,None,:],axis=2);mom=reln[:,:,None]/(m.radius*c[:,None,None])*e[:,None,:]+north[:,:,None]*n[:,None,:];un=mom/sn[:,:,None];K=.5*sn*np.sum(un*un,axis=2)
    Eprov=a['E']+dt*q84.scat(m,-FE,FE)/A[:,None];Pn=G*sn[:,1];Pmid=.5*(a['Pi']+Pn) if work else np.zeros(len(s));beta=np.log(G*sn.sum(axis=1)/Pn)/(G*sn[:,0])
    raw=np.zeros_like(q);raw[:,:,0]=sn;raw[:,:,1:4]=mom;raw[:,:,5]=rawstock[:,:,1:].sum(axis=2);raw[:,:,6]=rawstock[:,:,1];raw[:,:,7]=rawstock[:,:,3]
    rawconst=constituent(raw);discrepancy=float(np.max(abs(rawconst-rawstock)))
    if discrepancy>1e-9:raise ArithmeticError('independent constituent representation')
    nxt=raw.copy();iters=[];hh=[];W=[]
    for i in range(2):
        pp=col.q55.layer_params(raw[i],p0);offset=G*z[i]*sn[i]
        Hfixed=Eprov[i,0]-K[i,0]-offset[0]+Pmid[i]*a['h'][i]
        nxt[i,0],_,h,ni=root_lower(raw[i,0],pp[0],Hfixed,Pn[i]-Pmid[i],beta[i]);w=Pmid[i]*(h-a['h'][i]);hh.append(h);W.append(w);iters.append(ni)
        # Upper-layer enthalpy uses identical moving interface work (opposite sign).
        nxt[i,1,4]=Eprov[i,1]+w-offset[1]-Pn[i]*h
        nxt[i,1:2],_=th.equilibrium(nxt[i,1:2],pp[1])
    W=np.array(W);hh=np.array(hh);nxt,b=geometry(nxt,z,p0)
    phi=.5*(hh+a['h'])*(Pn-a['Pi']);identity=Pn*hh-a['Pi']*a['h']-W-phi if work else np.zeros(2)
    expected=a['E']+dt*q84.scatter_ind(m,FE)/A[:,None]+np.column_stack((-W,W));actualJ=q84.Jdensity(m,sn,un,omega)
    je=np.asarray(J0,np.longdouble)+dt*(q84.scatter_ind(m,FJP+FJA)+td+iid+wall)/A[:,None]
    relJ=float(np.max(abs(actualJ-je)/(sn*m.radius*max(speed))))
    localE=float(np.max(abs(b['E']-expected)));localS=float(np.max(abs(constituent(nxt)[:,:,0]-rawstock[:,:,0])))
    if localE>2e-6 or np.max(abs(identity))>2e-6 or relJ>1e-11 or localS>1e-8:raise ArithmeticError('moving work/species/axial ledger')
    return nxt,dict(F=F,FE=FE,Fspecies=Fspecies,FJP=FJP,FJA=FJA,St=St,Si=Si,wall=wall,work=W,phi=phi,rawstock=rawstock,rawconst=rawconst,phase_delta=constituent(nxt)-rawconst,Pi0=a['Pi'],Pi1=b['Pi'],h0=a['h'],h1=b['h'],local_E=localE,local_J=relJ,work_product=float(np.max(abs(identity))),species_representation=discrepancy,local_dry=localS,donor=maxdon,acoustic=acoustic,iterations=iters,forces=parts)

if __name__=='__main__':
    m,z,dry,T,bank,support,ids=q101.inputs();k=int(np.argmax(abs(z[m.l]-z[m.r])));pair=Pair(m,k);z=z[pair.ids];dry=dry[pair.ids];T=T[pair.ids];q=np.array([q101.init(dry[i],T[i],0)[0] for i in range(2)]);x,d=step(q,z,pair,50);print('rest walls',np.max(abs(x-q)),d['forces'],d['local_E'])
    x,d=step(q,z,pair,50,walls=False);sn,Tn,un,r=q84.step(dry,T,np.zeros((2,2,3)),z,pair,50);a=geometry(x,z)[1];print('dry parity',np.max(abs(a['T']-Tn)),np.max(abs(a['u']-un)),np.max(abs(a['s']-sn)))
