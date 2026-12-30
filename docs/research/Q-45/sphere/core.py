"""Research-only frozen-mixture area entropy-compatible flat-sphere operator.
Uses Q39 constant caloric EOS and Q41 quadrature/metric geometry. No general
fully-discrete entropy, phase-entropy, terrain, or geographic Mars proof.
"""
from pathlib import Path
import importlib.util,sys
import numpy as np
from dataclasses import replace
root=Path(__file__).resolve().parents[2]
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
base=load('q45_sphere_q43',root/'Q-43'/'active'/'core.py')
dry=load('q45_sphere_q41',root/'Q-41'/'entropy'/'entropy_core.py')
Mesh,Parameters,state,quantities,phase,psat,partial_pressure,bound=base.Mesh,base.Parameters,base.state,base.quantities,base.phase,base.psat,base.partial_pressure,base.bound
j_density,require_donor,balanced=base.j_density,base.require_donor,base.balanced

def lm(a,b):
    # Positive logarithmic mean with continuous value 0 when either is zero.
    a,b=np.broadcast_arrays(a,b);z=np.zeros_like(a);m=(a>0)&(b>0)
    z[m]=dry.logmean(a[m],b[m]);return z

class Reconstruction(dry.Operator):
 def __init__(self,m,high=True):
    super().__init__(m,high_order=high)
    self.high=high;self.last=None
 def gradient(self,q,p):
    m=self.m;s,u,T,P,w,v,d,i,C,Rm=quantities(q,p)
    if np.any(v==0) and np.any(v>0):raise RuntimeError('mixed exact-zero vapour has no finite area entropy gradient')
    frac=np.column_stack((d,v,i))/s[:,None];U=np.sum(u*self.east,axis=1)/self.coslat;V=np.sum(u*self.north,axis=1);RR=Rm/s
    cp=np.array([p.cp,p.cpv,p.ci]);rg=np.array([p.R,p.Rv,0.]);h=np.array([0,p.Lv0+p.href,p.href])
    mass=np.column_stack((d,v,i));logm=np.log(np.where(mass>0,mass,1.))
    K=.5*np.sum(u*u,axis=1)+p.rotation*m.radius*self.coslat**2*U
    ws=(np.log(T/p.tref)-1)[:,None]*cp+(K[:,None]-h)/T[:,None]-rg*(logm+1)
    # absent global constituent is a constrained face dimension, not log(0)
    absent=np.all(mass==0,axis=0);ws[:,absent]=0
    w=np.column_stack((ws,-U/(m.radius*T),-V/T,1/T))
    return s,u,T,U,V,frac,RR,w,absent
 def _trace(self,s,T,U,V,f,RR,A,idx,high=False,limited=True):
    c2=self.coslat**2
    if not high:
      sf=s[idx,None]*np.exp(A[idx,None]*(self.qc2-c2[idx,None]));Tt=T[idx];Ut=U[idx];Vt=V[idx];ft=f[idx]
    else:
      B=np.log(s)-A*c2;bb=np.column_stack((B,U,np.log(T),V,f))
      nb=bb[self.nb];inc=np.einsum('nkj,njd->nkd',self.face,np.einsum('njk,nkd->njd',self.L,nb-bb[:,None,:]))
      # retain Q41 componentwise balance-variable limiter, use a single
      # shared limiter across all three species to preserve partition.
      mn=np.minimum(bb,nb.min(axis=1));mx=np.maximum(bb,nb.max(axis=1))
      rat=np.ones_like(inc);np.divide((mx-bb)[:,None,:],inc,out=rat,where=inc>0);np.divide((mn-bb)[:,None,:],inc,out=rat,where=inc<0)
      theta=np.minimum(1,np.maximum(0,rat.min(axis=1)));theta[:,4:]=theta[:,4:].min(axis=1)[:,None]
      if not limited:theta[:,:4]=1
      vals=bb[:,None,:]+theta[:,None,:]*(1-16*np.finfo(float).eps)*inc
      side=self.left_idx if np.array_equal(idx,self.m.l) else self.right_idx
      vt=vals[idx,side];Tt=T[idx]*np.exp(vt[:,2]-bb[idx,2]);Ut=vt[:,1];Vt=vt[:,3];ft=vt[:,4:]
      Rf=ft@np.array([self._p.R,self._p.Rv,0.]);Af=(.5*Ut*Ut+self._p.rotation*self.m.radius*Ut)/(Rf*Tt)
      sf=s[idx,None]*np.exp(vt[:,0,None]-B[idx,None]+Af[:,None]*self.qc2-A[idx,None]*c2[idx,None])
    if np.any(ft<0):raise ValueError('negative trace fraction')
    masses=sf[:,:,None]*ft[:,None,:]
    return masses,Tt[:,None],Ut[:,None]*self.qc,np.broadcast_to(Vt[:,None],sf.shape)
 def _face(self,L,R,p):
    a,Ta,ue,un=L;b,Tb,ve,vn=R
    sa=a.sum(axis=2);sb=b.sum(axis=2);cp=np.array([p.cp,p.cpv,p.ci]);rg=np.array([p.R,p.Rv,0.]);h=np.array([0.,p.Lv0+p.href,p.href])
    Ra=a@rg;Rb=b@rg;Ca=a@cp;Cb=b@cp
    ze=.5*(ue+ve);zn=.5*(un+vn);vel=ze*self.qne+zn*self.qnn
    Fsp=np.stack((lm(a[:,:,0],b[:,:,0]),lm(a[:,:,1],b[:,:,1]),.5*(a[:,:,2]+b[:,:,2])),axis=2)*vel[:,:,None]
    F=Fsp.sum(axis=2);betam=.5*(1/Ta+1/Tb);betal=dry.logmean(1/Ta,1/Tb)
    P=.5*(Ra+Rb)/betam
    Me=F*ze+P*self.qne;Mk=F*zn+P*self.qnn
    E=np.sum(Fsp*(cp/betal[:,:,None]+h),axis=2)+F*.5*(ue*ve+un*vn)+P*vel
    R0=self.m.radius;om=p.rotation
    J=R0*self.qc*Me+om*R0**2*self.qc2*F
    def cons(a,s,T,u,v):return np.concatenate((a,(s*R0*self.qc*(u+om*R0*self.qc))[:,:,None],(s*v)[:,:,None],(a@cp*T+a@h+.5*s*(u*u+v*v))[:,:,None]),axis=2)
    ql=cons(a,sa,Ta,ue,un);qr=cons(b,sb,Tb,ve,vn)
    lam=np.maximum(abs(ue*self.qne+un*self.qnn)+np.sqrt((1+Ra/Ca)*Ra*Ta/sa),abs(ve*self.qne+vn*self.qnn)+np.sqrt((1+Rb/Cb)*Rb*Tb/sb))
    D=-.5*lam[:,:,None]*(qr-ql)
    return self._integrate(np.concatenate((Fsp,J[:,:,None],Mk[:,:,None],E[:,:,None]),axis=2)),self._integrate(D),lam
 def _pot(self,s,T,U,V,A,RR,idx,ref):
    zc=self.m.xyz[idx,2];c2=self.coslat**2
    def integral(end):
      h=.5*(end-zc);tn=.5*(end+zc)[:,None]+h[:,None]*self.pnodes
      den=s[idx,None]*np.exp(A[idx,None]*(1-tn*tn-c2[idx,None]))
      return h*np.sum(den*self.pweights[None,:],axis=1)
    ze=-RR[idx]*U[idx]*self.m.radius*(integral(self.zp)-integral(self.zm))
    I=self._integrate(ref[0].sum(axis=2)*self.qnn)
    zn=-RR[idx]*V[idx]*I;P=RR[idx]*T[idx]*I
    return ze+zn,P,ze,zn
 def calc(self,q,p,limited=True,work=True):
    if not work:raise ValueError('entropy identity requires pressure work')
    self._p=p
    m=self.m;l,r=m.l,m.r;R=m.radius;O=p.rotation;c=self.coslat;c2=c*c
    s,u,T,U,V,f,RR,w,absent=self.gradient(q,p);A=(.5*U*U+O*R*U)/(RR*T)
    LL=self._trace(s,T,U,V,f,RR,A,l);RRt=self._trace(s,T,U,V,f,RR,A,r)
    C,D,lam=self._face(LL,RRt,p)
    pl,sl,zel,znl=self._pot(s,T,U,V,A,RR,l,LL);pr,sr,zer,znr=self._pot(s,T,U,V,A,RR,r,RRt)
    target=pr-pl;dw=w[r]-w[l];raw=target-np.sum(dw*C,axis=1)
    sbar=.5*(s[l]+s[r]);tbar=.5*(T[l]+T[r]);rbar=.5*(RR[l]+RR[r]);cs=np.sqrt((1+rbar/p.cp)*rbar*tbar)
    phys=rbar*sbar*m.length*np.maximum(cs,np.maximum(abs(U[l])+abs(V[l]),abs(U[r])+abs(V[r])))
    tol=256*np.finfo(float).eps*(abs(pl)+abs(pr)+np.sum(abs(dw*C),axis=1)+phys+1.)
    # Species correction scales from local densities; absent/zero species
    # (including ice) receive no geometric correction on this face.
    fc=.5*(f[l]+f[r]);sc=np.column_stack((sbar[:,None]*fc,sbar*R*np.maximum(np.sqrt(np.maximum(0,self.cface2)),.05)*np.maximum(cs,abs(O)*R),sbar*cs,sbar*(p.cp*tbar+cs*cs)))
    sc[:,:3]*=(f[l]>0)&(f[r]>0);sc[:,np.flatnonzero(absent)]=0
    # Choose correction direction in a fixed-energy-gauge coordinate:
    # E'=E-href*(V+I), so w'_V,I=w_V,I+href*w_E. Dot-product invariant.
    # Otherwise arbitrary reference enthalpy changes the correction metric.
    dw0=dw.copy();dw0[:,1:3]+=p.href*dw[:,5,None]
    vv=dw0*sc;den=np.sum(vv*vv,axis=1);active=abs(raw)>tol
    if np.any(active&(den<1e-30)):raise RuntimeError('unresolved EC geometry correction')
    coef=np.divide(raw,den,out=np.zeros_like(raw),where=active)
    correction=coef[:,None]*sc*vv;characteristic=m.length*np.max(lam,axis=1)
    relcor=float(np.max(abs(correction)/np.maximum(sc*characteristic[:,None],1e-30)))
    if not np.isfinite(relcor) or relcor>.1:raise RuntimeError('EC geometric correction too large')
    # Convert canonical correction back to the caller's energy coordinate.
    correction[:,5]+=p.href*(correction[:,1]+correction[:,2])
    C+=correction;ecerr=np.sum(dw*C,axis=1)-target
    low=C+D;lowm=np.sum(dw*low,axis=1)-target
    # Reference-state LLF need not be entropy-dissipative in CELL variables.
    # Retain EC anchor, suppress non-dissipative D locally (not global rescale).
    bad=lowm<-(tol+256*np.finfo(float).eps*np.sum(abs(dw*D),axis=1))
    low[bad]=C[bad];lowm=np.sum(dw*low,axis=1)-target
    if self.high:
      LH=self._trace(s,T,U,V,f,RR,A,l,True,limited);RH=self._trace(s,T,U,V,f,RR,A,r,True,limited)
      CH,DH,_=self._face(LH,RH,p);high=CH+DH;hm=np.sum(dw*high,axis=1)-target
      alpha=np.ones(len(l));badH=hm<0;P=np.maximum(lowm,0.)
      alpha[badH]=P[badH]/np.maximum(P[badH]-hm[badH],1e-300);alpha=np.clip(alpha,0,1)
      flux=low+alpha[:,None]*(high-low)
    else:alpha=np.zeros(len(l));flux=low
    margin=np.sum(dw*flux,axis=1)-target;scale=abs(pl)+abs(pr)+np.sum(abs(dw*flux),axis=1)+phys+1
    if np.any(margin < -1024*np.finfo(float).eps*scale):raise RuntimeError('entropy face rejected')
    src=m.accumulate(sl,-sr)/m.area;rate=m.accumulate(-flux,flux)/m.area[:,None];rate[:,4]+=src
    rateS=rate[:,:3].sum(axis=1);east=(rate[:,3]-O*R*R*c2*rateS)/(R*c)
    rhs=np.column_stack((rateS,east[:,None]*self.east+rate[:,4,None]*self.north,rate[:,5],rate[:,1]+rate[:,2],rate[:,1]))
    # Independently express derivative in original q coordinates.
    s0,u0,T0,P0,W0,V0,D0,I0,C0,R0=quantities(q,p)
    k=.5*np.sum(u0*u0,axis=1);b=np.log(T0/p.tref)-1
    gd=p.cp*b+k/T0-p.R*(np.log(D0)+1);gi=p.ci*b+(k-p.href)/T0
    gv=p.cpv*b+(k-p.href-p.Lv0)/T0-p.Rv*(np.log(np.where(V0>0,V0,1))+1)
    vgrad=np.column_stack((gd,-u0/T0[:,None],1/T0,gi-gd,gv-gi))
    actual=float(m.area@np.sum(vgrad*rhs,axis=1));pair=float(margin.sum())
    zdiv=m.accumulate(zel,-zer);ndiv=m.accumulate(znl,-znr)
    cancel=float(np.sum(m.area*w[:,4]*src-ndiv));budget=float(np.sum(scale)+np.sum(m.area*np.sum(abs(vgrad*rhs),axis=1)))
    self.last=dict(actual_entropy_rate=actual,pair_entropy_rate=pair,entropy_identity_relative=(actual-pair)/max(budget,1.),zonal_relative=float(np.max(abs(zdiv))/max(np.max(abs(zel))+np.max(abs(zer)),1.)),source_relative=cancel/max(budget,1.),min_margin=float(np.min(margin/scale)),ec_error=float(np.max(abs(ecerr)/scale)),max_ec_correction_relative=relcor,low_fallback_count=int(bad.sum()),mean_alpha=float(alpha.mean()),entropy_scale=budget)
    self.j_source=np.zeros(m.n);self.j_flux=flux[:,3]
    F=flux[:,:3].sum(axis=1);FW=flux[:,1]+flux[:,2]
    return rhs,np.column_stack((F,flux[:,5],FW,flux[:,1],flux[:,3],F-FW,FW-flux[:,1])),float(np.max(abs((F-FW)+FW-F)/np.maximum(1,abs(F))))

def run(q,m,p,seconds,*,active=True,limited=True,heat=None,work=True,on_flux=None,dtmax=np.inf,high=True,on_entropy=None):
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
                R1,F1,c1=rec.calc(x,p,limited,work);S1=rec.j_source.copy();ent1=rec.last.copy();Q1=zero if heat is None else np.broadcast_to(heat(t),(m.n,));R1[:,4]+=Q1
                dv1,a1=require_donor(x,F1,dt,m)
                if not dv1<=1-32*np.finfo(float).eps:donor_retries+=1;raise ValueError('gross constituent donor1')
                yr=x+dt*R1;quantities(yr,p)
                y=phase(yr,p) if active else yr
                R2,F2,c2=rec.calc(y,p,limited,work);S2=rec.j_source.copy();ent2=rec.last.copy();Q2=zero if heat is None else np.broadcast_to(heat(t+dt),(m.n,));R2[:,4]+=Q2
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
        if on_entropy is not None:on_entropy(ent1,ent2,dt)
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
                gross_donor_max_total_dry_vapour_ice=maxdonor.tolist(),tangent_absolute_defect=tangent,mode='q45_spherical_entropy_high' if high else 'q45_spherical_entropy_low')
