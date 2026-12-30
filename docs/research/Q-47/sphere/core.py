"""Q47 research: nonlinear stable-family moist entropy-compatible flat sphere.
Uses actual Q45 caloric EOS and previous spherical quadrature/metric geometry. No general
fully-discrete entropy, phase-entropy, terrain, or geographic Mars proof.
"""
from pathlib import Path
import importlib.util,sys
import numpy as np
from dataclasses import replace
from numpy.polynomial.legendre import leggauss
root=Path(__file__).resolve().parents[2]
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
adapter=load('q47_sphere_adapter',Path(__file__).with_name('thermo_adapter.py'))
Parameters,state,quantities,phase,psat,partial_pressure,bound,entropy_area,entropy_pressure,branch,phase_enthalpy,phase_cp,phase_entropy,TM=(getattr(adapter,n) for n in ('Parameters','state','quantities','phase','psat','partial_pressure','bound','entropy_area','entropy_pressure','branch','phase_enthalpy','phase_cp','phase_entropy','TM'))
base=load('q45_sphere_q43',root/'Q-43'/'active'/'core.py')
dry=load('q45_sphere_q41',root/'Q-41'/'entropy'/'entropy_core.py')
Mesh=base.Mesh
j_density,balanced=base.j_density,base.balanced
lift_branch=adapter.lift_branch

def lm(a,b):
    # Positive logarithmic mean with continuous value 0 when either is zero.
    a,b=np.broadcast_arrays(a,b);z=np.zeros_like(a);m=(a>0)&(b>0)
    z[m]=dry.logmean(a[m],b[m]);return z

class Reconstruction(dry.Operator):
 def __init__(self,m,high=True,kind="auto"):
    super().__init__(m,high_order=high)
    self.high=high;self.last=None;self.kind=kind;self.gx,self.gw=leggauss(8)
 def gradient(self,q,p):
    m=self.m;s,u,T,P,w,v,d,i,C,Rm,l=quantities(q,p,kind=self.kind);i=i if self._kind=="ice" else l
    if np.any(v==0) and np.any(v>0):raise RuntimeError('mixed exact-zero vapour has no finite area entropy gradient')
    frac=np.column_stack((d,v,i))/s[:,None];U=np.sum(u*self.east,axis=1)/self.coslat;V=np.sum(u*self.north,axis=1);RR=Rm/s
    rg=np.array([p.R,p.Rv,0.]);kinds=("dry","vapour",self._kind);h=np.column_stack([phase_enthalpy(T,k,p) for k in kinds]);ent=np.column_stack([phase_entropy(T,k,p) for k in kinds])
    mass=np.column_stack((d,v,i));logm=np.log(np.where(mass>0,mass,1.))
    K=.5*np.sum(u*u,axis=1)+p.rotation*m.radius*self.coslat**2*U
    ws=ent+(K[:,None]-h)/T[:,None]-rg*(logm+1)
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
    sa=a.sum(axis=2);sb=b.sum(axis=2);rg=np.array([p.R,p.Rv,0.]);kinds=("dry","vapour",self._kind)
    Ra=a@rg;Rb=b@rg
    h=lambda t:np.stack([phase_enthalpy(t,k,p) for k in kinds],axis=2)
    cp=lambda t:np.stack([phase_cp(t,k,p) for k in kinds],axis=2)
    Ta=np.broadcast_to(Ta,sa.shape);Tb=np.broadcast_to(Tb,sb.shape)
    Ca=np.sum(a*cp(Ta),axis=2);Cb=np.sum(b*cp(Tb),axis=2)
    ze=.5*(ue+ve);zn=.5*(un+vn);vel=ze*self.qne+zn*self.qnn
    Fsp=np.stack((lm(a[:,:,0],b[:,:,0]),lm(a[:,:,1],b[:,:,1]),.5*(a[:,:,2]+b[:,:,2])),axis=2)*vel[:,:,None]
    F=Fsp.sum(axis=2);betam=.5*(1/Ta+1/Tb);betal=dry.logmean(1/Ta,1/Tb)
    P=.5*(Ra+Rb)/betam
    Me=F*ze+P*self.qne;Mk=F*zn+P*self.qnn
    # EC caloric secants: mean h over reciprocal-temperature interval.
    # Dry/vapour affine and ice quadratic have closed form Q45 planar.
    # Liquid integral uses stable 8-node Gauss on beta interval.
    inv=1/betal;hd=p.cp*inv;hv=p.cpv*inv+p.vapour_offset+p.href
    if self._kind=='ice':hc=(p.cpv-3.53068*p.Rv)*inv+.00728332*p.Rv*Ta*Tb+p.vapour_offset+p.href-5723.265*p.Rv
    else:
      ba,bb=1/Ta,1/Tb
      nodes=.5*(ba+bb)[:,:,None]+.5*(bb-ba)[:,:,None]*self.gx
      hc=.5*np.sum(phase_enthalpy(1/nodes,'liquid',p)*self.gw,axis=2)
    E=np.sum(Fsp*np.stack((hd,hv,hc),axis=2),axis=2)+F*.5*(ue*ve+un*vn)+P*vel
    R0=self.m.radius;om=p.rotation
    J=R0*self.qc*Me+om*R0**2*self.qc2*F
    def cons(a,s,T,u,v):return np.concatenate((a,(s*R0*self.qc*(u+om*R0*self.qc))[:,:,None],(s*v)[:,:,None],(np.sum(a*h(T),axis=2)+.5*s*(u*u+v*v))[:,:,None]),axis=2)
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
    self._p=p;self._kind=branch(q,p,self.kind)[0]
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
    # The pure EC anchor can send arithmetic-mean condensate out of an
    # exactly empty cell. On these particular bad LLF faces keep the
    # donor-admissible LLF condensate flux, and enforce the entropy margin
    # by a second local canonical-coordinate projection. Its condensate
    # correction is identically zero because sc excludes empty species.
    zero_out=((f[l,2]==0)&(C[:,2]>0))|((f[r,2]==0)&(C[:,2]<0))
    repair=bad&zero_out
    if np.any(repair):
      if np.any(den[repair]<1e-30):raise RuntimeError('unresolved empty-condensate entropy correction')
      coef2=np.divide(-lowm,den,out=np.zeros_like(lowm),where=repair)
      fix=coef2[:,None]*sc*vv
      rr=float(np.max(abs(fix)/np.maximum(sc*characteristic[:,None],1e-30)))
      if not np.isfinite(rr) or rr>.1:raise RuntimeError('empty-condensate correction too large')
      if np.any(fix[repair,2]!=0):raise RuntimeError('empty-condensate correction changed its flux')
      fix[:,5]+=p.href*(fix[:,1]+fix[:,2]);low+=fix
      relcor=max(relcor,rr)
    low[bad&~repair]=C[bad&~repair];lowm=np.sum(dw*low,axis=1)-target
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
    liquid=rate[:,2] if self._kind=='liquid' else np.zeros(m.n)
    rhs=np.column_stack((rateS,east[:,None]*self.east+rate[:,4,None]*self.north,rate[:,5],rate[:,1]+rate[:,2],rate[:,1],liquid))
    # Independent derivative in actual stored q coordinates, constrained to
    # selected condensate family (L=W-V in warm, L=0 in cold).
    s0,u0,T0,P0,W0,V0,D0,I0,C0,R0,L0=quantities(q,p,kind=self.kind)
    k=.5*np.sum(u0*u0,axis=1)
    gd=phase_entropy(T0,'dry',p)+(k-phase_enthalpy(T0,'dry',p))/T0-p.R*(np.log(D0)+1)
    gc=phase_entropy(T0,self._kind,p)+(k-phase_enthalpy(T0,self._kind,p))/T0
    gv=phase_entropy(T0,'vapour',p)+(k-phase_enthalpy(T0,'vapour',p))/T0-p.Rv*(np.log(np.where(V0>0,V0,1))+1)
    vgrad=np.column_stack((gd,-u0/T0[:,None],1/T0,gc-gd,gv-gc,np.zeros(m.n)))
    actual=float(m.area@np.sum(vgrad*rhs,axis=1));pair=float(margin.sum())
    zdiv=m.accumulate(zel,-zer);ndiv=m.accumulate(znl,-znr)
    cancel=float(np.sum(m.area*w[:,4]*src-ndiv));budget=float(np.sum(scale)+np.sum(m.area*np.sum(abs(vgrad*rhs),axis=1)))
    self.last=dict(actual_entropy_rate=actual,pair_entropy_rate=pair,entropy_identity_relative=(actual-pair)/max(budget,1.),zonal_relative=float(np.max(abs(zdiv))/max(np.max(abs(zel))+np.max(abs(zer)),1.)),source_relative=cancel/max(budget,1.),min_margin=float(np.min(margin/scale)),ec_error=float(np.max(abs(ecerr)/scale)),max_ec_correction_relative=relcor,low_fallback_count=int((bad&~repair).sum()),boundary_repair_count=int(repair.sum()),mean_alpha=float(alpha.mean()),entropy_scale=budget)
    self.j_source=np.zeros(m.n);self.j_flux=flux[:,3]
    F=flux[:,:3].sum(axis=1);FW=flux[:,1]+flux[:,2]
    return rhs,np.column_stack((F,flux[:,5],FW,flux[:,1],flux[:,3],F-FW,FW-flux[:,1] if self._kind=="ice" else np.zeros_like(F),FW-flux[:,1] if self._kind=="liquid" else np.zeros_like(F))),float(np.max(abs((F-FW)+FW-F)/np.maximum(1,np.sum(abs(flux[:,:3]),axis=1))))


def require_donor(q,f,dt,m):
 s=q[:,0];w=q[:,5];v=q[:,6];l=q[:,7];i=np.maximum(0,w-v-l)
 masses=np.column_stack((s,s-w,v,i,l))
 fl=f[:,[0,5,3,6,7]]
 out=dt*m.accumulate(np.maximum(fl,0),np.maximum(-fl,0))/m.area[:,None]
 frac=np.divide(out,masses,out=np.where(out>0,np.inf,0.),where=masses>0)
 if np.any(np.isinf(frac)):raise RuntimeError('outgoing exact-zero constituent')
 return float(frac.max()),frac.max(axis=0)

def run(q,m,p,seconds,*,kind='auto',active=True,high=True,limited=True,heat=None,work=True,on_flux=None,dtmax=np.inf,on_entropy=None):
 if not np.isfinite(seconds) or seconds<0 or dtmax<=0 or p.drag!=0:raise ValueError('unsupported time or drag')
 q=np.asarray(q,float).copy();kind=branch(q,p,kind)[0];q=lift_branch(q,p,kind);quantities(q,p,kind=kind)
 if np.max(abs(np.sum(q[:,1:4]*m.xyz,axis=1)))>1e-10*max(1,np.max(abs(q[:,1:4]))):raise ValueError('non-tangent momentum')
 a=m.area;initial=a@q;j0=j_density(q,m,p);J0=float(a@j0);Jabs0=float(a@abs(j0));before=q.copy()
 eq=lambda x:phase(x,p,kind) if active else x
 q=eq(q);netphase=a@(q[:,6:]-before[:,6:]);initial_phase=netphase.copy()
 rec=Reconstruction(m,high,kind);t=0.;steps=0;retries=0;Q=0.;maxdonor=np.zeros(5);Smin=1e9;Smax=0.;peak=0.;minice=1e9;minliquid=1e9;maxsup=0.;maxsat=0.;closure=0.
 def observe(x):
  nonlocal Smin,Smax,peak,minice,minliquid,maxsup,maxsat
  ss,u,T,P,w,v,d,i,C,R,l=quantities(x,p,kind=kind);pv=p.g*ss*p.Rv*v/R;es=psat(T,kind)
  Smin=min(Smin,float(T.min()));Smax=max(Smax,float(T.max()));peak=max(peak,float(np.linalg.norm(u,axis=1).max()));minice=min(minice,float(i.min()));minliquid=min(minliquid,float(l.min()))
  maxsup=max(maxsup,float(np.max(np.maximum(0,(pv-es)/es))));cloud=i+l>1e-12
  if np.any(cloud):maxsat=max(maxsat,float(np.max(abs(pv[cloud]/es[cloud]-1))))
 observe(q)
 while t<seconds:
  dt=min(seconds-t,bound(q,m,p,kind)*.8,dtmax)
  while True:
   try:
    x=q;R1,F1,c1=rec.calc(x,p,limited,work);e1=rec.last.copy();Q1=np.zeros(m.n) if heat is None else np.broadcast_to(heat(t),(m.n,));R1[:,4]+=Q1
    dv1,d1=require_donor(x,F1,dt,m)
    if dv1>1-32*np.finfo(float).eps:raise ValueError('gross donor stage1')
    yr=lift_branch(x+dt*R1,p,kind);quantities(yr,p,kind=kind);y=eq(yr)
    R2,F2,c2=rec.calc(y,p,limited,work);e2=rec.last.copy();Q2=np.zeros(m.n) if heat is None else np.broadcast_to(heat(t+dt),(m.n,));R2[:,4]+=Q2
    dv2,d2=require_donor(y,F2,dt,m)
    if dv2>1-32*np.finfo(float).eps:raise ValueError('gross donor stage2')
    ye=lift_branch(y+dt*R2,p,kind);quantities(ye,p,kind=kind);z=lift_branch(.5*(x+ye),p,kind);quantities(z,p,kind=kind);nxt=eq(z);break
   except (ValueError,FloatingPointError):
    dt*=.5;retries+=1
    if dt<1e-6:raise RuntimeError('positivity/branch/constituent guard failed')
  dp1=y[:,6:]-yr[:,6:];dp2=nxt[:,6:]-z[:,6:]
  if on_entropy is not None:on_entropy(e1,e2,dt)
  if on_flux is not None:on_flux(previous=q,old=x,stage1_raw=yr,stage1=y,stage2_raw=ye,final_raw=z,final=nxt,flux1=F1,flux2=F2,heat1=Q1,heat2=Q2,dt=dt,mesh=m,phase0=np.zeros_like(dp1),phase1=dp1,phase2=dp2,j_source1=np.zeros(m.n),j_source2=np.zeros(m.n))
  netphase+=a@(.5*dp1+dp2);Q+=float(a@(.5*(Q1+Q2))*dt);maxdonor=np.maximum(maxdonor,np.maximum(d1,d2));closure=max(closure,c1,c2)
  q=nxt;t+=dt;steps+=1;observe(q)
  if steps>1_000_000:raise RuntimeError('time guard')
 last=a@q;j=j_density(q,m,p);J=float(a@j);Jscale=max(1.,Jabs0,float(a@abs(j)));scale=lambda x,y:float((x-y)/max(1.,abs(y)))
 return q,dict(steps=steps,retries=retries,kind=kind,minT=Smin,maxT=Smax,peak_speed=peak,minice=minice,minliquid=minliquid,max_supersaturation=maxsup,max_cloud_saturation_relative=maxsat,total_relative=scale(last[0],initial[0]),dry_relative=scale(last[0]-last[5],initial[0]-initial[5]),water_relative=scale(last[5],initial[5]),energy_relative_residual=float((last[4]-initial[4]-Q)/max(1.,abs(initial[4]))),heat_J=Q,vapour_budget_relative=float((last[6]-initial[6]-netphase[0])/max(1.,abs(initial[5]))),liquid_budget_relative=float((last[7]-initial[7]-netphase[1])/max(1.,abs(initial[5]))),net_phase_vapour_kg=float(netphase[0]),net_phase_liquid_kg=float(netphase[1]),initial_phase_vapour_kg=float(initial_phase[0]),axial_characteristic_relative_residual=(J-J0)/Jscale,axial_characteristic_Nms=Jscale,closure_relative=closure,gross_donor_max_total_dry_vapour_ice_liquid=maxdonor.tolist(),mode='q47_nonlinear_sphere')
