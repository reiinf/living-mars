"""Q79 actual Q66 terrain low anchor + phase-safe per-stencil high correction.
q=(sigma,mxyz,E_total,W,V,L), E_total=H+KE+g*z*sigma. Shared finite high correction, bounded entropy guard.
"""
from pathlib import Path
import importlib.util,sys
from dataclasses import replace
import numpy as np
root=Path(__file__).resolve().parents[2]
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q66=load('q79_q66',root/'Q-66'/'sphere'/'core.py');q60=q66.q60;base=q66.base;thermo=q66.thermo
Mesh,Parameters,j_density=q60.Mesh,q60.Parameters,q60.j_density

def terrain(z,n):
 a=np.broadcast_to(z,(n,)).astype(float)
 if not np.all(np.isfinite(a)):raise ValueError('nonfinite terrain')
 return a

def thermal(q,z,p):
 a=np.asarray(q,float).copy();a[:,4]-=p.g*np.asarray(z)*a[:,0];return a

def state(s,T,w,v,l,m,p,z,u=None):
 a=q60.state(s,T,w,v,l,m,p,u);a[:,4]+=p.g*terrain(z,m.n)*a[:,0];return a

def quantities(q,p,z):return q60.quantities(thermal(q,z,p),p)
def phase(q,p,z):
 a=np.asarray(q,float).copy();a[:,6:]=q60.phase(thermal(q,z,p),p)[:,6:];return a

def entropy_area(q,p,z):return q60.entropy_area(thermal(q,z,p),p)
def entropy_pressure(q,p,z):return q60.entropy_pressure(thermal(q,z,p),p)

def _canonical(q,p,z,z0):
 a=np.asarray(q,float).copy();a[:,4]-=p.href*a[:,5]+p.g*z0*a[:,0];return a

def _restore(q,p,z0):
 a=q.copy();a[:,4]+=p.href*a[:,5]+p.g*z0*a[:,0];return a

def _restore_flux(F,p,z0):
 a=F.copy();a[:,1]+=p.href*a[:,2]+p.g*z0*a[:,0];return a

def project_rows(q,p,z,active):
 """Use actual Q54/Q49 caloric/phase row guard; preserve total E exactly."""
 qt=thermal(q,z,p);v,ok=q60.project_rows(qt,p,active);out=q.copy();out[:,6:]=v[:,6:];return out,ok

def gas_weights(s,T,w,v,l,R,p):
 """Per-state all-gas physical domain and smooth undersaturation fade.
 No mass/phase modification; limiter weight only. Condensate or uncertain
 saturation boundary is exact low. Same 1e-6 to 1e-5 band as Q72.
 """
 gas=(l==0.)&(abs(w-v)<=16*np.finfo(float).eps*np.maximum(w,v));es=np.empty_like(T)
 for kind,mask in [('ice',T<=thermo.TM),('liquid',T>thermo.TM)]:
  if mask.any():es[mask]=thermo.psat(T[mask],kind)
 pv=p.g*s*p.Rv*v/R;margin=1.-pv/es;t=np.clip((margin-1e-6)/9e-6,0.,1.);weight=t*t*(3.-2.*t)
 return np.where(gas,weight,0.),gas,margin

def cell_weights(q,p,z):
 s,u,T,P,w,v,d,i,C,R,l=quantities(q,p,z);return gas_weights(s,T,w,v,l,R,p)

def stencil_weights(q,p,z,m,nb):
 cw,gas,margin=cell_weights(q,p,z);sw=np.minimum(cw,np.min(cw[nb],axis=1));return np.minimum(sw[m.l],sw[m.r]),cw,sw

class Reconstruction(q66.Reconstruction):
 def __init__(self,m,quad=4):
  super().__init__(m,quad);k=np.cross([0.,0.,1.],m.mid);self.cf=np.linalg.norm(k,axis=1);self.ef=k/self.cf[:,None];self.nf=np.cross(m.mid,self.ef);self.ne=np.sum(self.ef*m.normal,axis=1);self.nn=np.sum(self.nf*m.normal,axis=1)
 def correction(self,q,p,z,active=True):
  """Q54/Q60 deferred midpoint high correction on actual Q66 lifted low.
  Frozen face composition is calorically decoded; failed reconstructed
  traces use zero correction for that entire edge. No phase/stock invention.
  """
  m=self.m;stencil,cw,sw=stencil_weights(q,p,z,m,self.nb);eligible=stencil>0.;nedge=len(m.l)
  if not np.any(eligible):return np.zeros((nedge,8)),np.zeros(nedge),dict(invalid_faces=0,domain_eligible=False,domain_reason='no_safe_stencils',domain_weight=0.,edge_weight=stencil,stencil_weight=stencil,trace_weight_left=np.zeros(nedge),trace_weight_right=np.zeros(nedge),stencil_zero_edges=nedge,trace_zero_edges=0)
  l,r=m.l,m.r;R0=m.radius;O=p.rotation;c=self.coslat;c2=c*c
  qt=thermal(q,z,p);s,u,T,P,w,v,d,i,C,R,L=q60.quantities(qt,p);f=np.column_stack((d,v,i,L))/s[:,None]
  U=np.sum(u*self.east,axis=1)/c;V=np.sum(u*self.north,axis=1);re=R/s;ce=C/s;A=(.5*U*U+O*R0*U)/(re*T)
  H=(qt[:,4]-.5*s*np.sum(u*u,axis=1))/s
  if np.any(H<=0):raise ValueError('canonical thermal enthalpy not positive')
  # Hydrostatic variable, not flat pressure or raw density slope.
  B=np.log(s)-A*c2+p.g*z/(re*T);lh=np.log(H);lt=np.log(T)
  residual=u-U[:,None]*np.cross([0.,0.,1.],m.xyz);vp=np.einsum('ni,nji->nj',residual,self.basis)
  transport=q60.transport
  vnb=transport(residual[self.nb].reshape(-1,3),m.xyz[self.nb].reshape(-1,3),np.repeat(m.xyz,3,axis=0)).reshape(m.n,3,3);vn=np.einsum('nki,nji->nkj',vnb,self.basis)
  vals=np.column_stack((B,U,lh,lt,vp,f));neigh=np.concatenate((B[self.nb][:,:,None],U[self.nb][:,:,None],lh[self.nb][:,:,None],lt[self.nb][:,:,None],vn,f[self.nb]),axis=2)
  inc=np.einsum('nkj,njd->nkd',self.face,np.einsum('njk,nkd->njd',self.L,neigh-vals[:,None,:]));mn=np.minimum(vals,neigh.min(axis=1));mx=np.maximum(vals,neigh.max(axis=1))
  # Only arithmetic-scale reconstruction slopes suppressed, not physical flux.
  tol=128*np.finfo(float).eps*np.maximum(1,np.maximum(abs(mn),abs(mx)));inc=np.where(abs(inc)<=tol[:,None,:],0.,inc)
  ratios=np.ones_like(inc);np.divide((mx-vals)[:,None,:],inc,out=ratios,where=inc>0);np.divide((mn-vals)[:,None,:],inc,out=ratios,where=inc<0)
  theta=np.maximum(0,np.minimum(1,ratios.min(axis=1)));theta[:,6:]=theta[:,6:].min(axis=1)[:,None];vv=vals[:,None,:]+theta[:,None,:]*(1-32*np.finfo(float).eps)*inc
  hf=np.maximum(z[l],z[r]);cf2=self.cf*self.cf
  def low(idx):
   sig=s[idx]*np.exp(A[idx]*(cf2-c2[idx])-p.g*(hf-z[idx])/(re[idx]*T[idx]));ue=U[idx]*self.cf;un=V[idx];Pface=re[idx]*sig*T[idx];E=sig*(H[idx]+.5*(ue*ue+un*un)+p.g*hf)
   return sig,ue,un,Pface,ce[idx]*sig,re[idx]*sig,sig[:,None]*f[idx],E
  def high(idx,side):
   # Only eligible donor/stencil edges are evaluated. Others retain the
   # exact low candidate; no unstable mixed caloric trace is constructed.
   ans=list(low(idx));ok=np.zeros(nedge,bool);tw=np.zeros(nedge);e=np.flatnonzero(eligible);j=idx[e];val=vv[j,side[e]];U1=val[:,1];T1=T[j]*np.exp(val[:,3]-lt[j]);H1=H[j]*np.exp(val[:,2]-lh[j]);ff=val[:,6:]
   Rmix=re[j]+(ff-f[j])@np.array([p.R,p.Rv,0.,0.]);AA=(.5*U1*U1+O*R0*U1)/(Rmix*T1)
   sig=ans[0][e]*np.exp(val[:,0]-B[j]+(AA-A[j])*cf2[e]-p.g*hf[e]*(1/(Rmix*T1)-1/(re[j]*T[j])))
   res=np.einsum('ni,nij->nj',val[:,4:6],self.basis[j]);uf=U1[:,None]*np.cross([0.,0.,1.],m.mid[e])+transport(res,m.xyz[j],m.mid[e])
   E=sig*(H1+.5*np.sum(uf*uf,axis=1));W=sig*ff[:,1:4].sum(axis=1);Vv=sig*ff[:,1];Lq=sig*ff[:,3];raw=np.column_stack((sig,sig[:,None]*uf,E,W,Vv,Lq))
   qf,valid=q60.project_rows(raw,p,False);valid&=np.all(ff>=0,axis=1)&np.isfinite(ff).all(axis=1);k=np.flatnonzero(valid)
   if len(k):
    g=e[k];ss,uu,TT,PP,ww,vap,dd,ii,CC,RR,ll=q60.quantities(qf[k],p);qans=(ss,np.sum(uu*self.ef[g],axis=1),np.sum(uu*self.nf[g],axis=1),PP,CC,RR,np.column_stack((dd,vap,ii,ll)),qf[k,4]+p.g*hf[g]*ss)
    for a,b in zip(ans,qans):a[g]=b
    # Actual decoded frozen high trace is itself gas and undersaturated.
    # Low lifted gas trace at same T has no greater pv than donor cell.
    tw[g],_,_=gas_weights(ss,TT,ww,vap,ll,RR,p);ok[g]=True
   return ans,ok,tw
  def flux(Ls,Rs,split):
   sa,ua,va,pa,Ca,Ra,ma,ea=Ls;sb,ub,vb,pb,Cb,Rb,mb,eb=Rs
   na=ua*self.ne+va*self.nn;nb=ub*self.ne+vb*self.nn;lam=np.maximum(abs(na)+np.sqrt((1+Ra/Ca)*pa/sa),abs(nb)+np.sqrt((1+Rb/Cb)*pb/sb));lamt=np.maximum(abs(na),abs(nb)) if split else lam
   a=.5*(na+lam);b=.5*(nb-lam);Fsp=a[:,None]*ma+b[:,None]*mb;F=Fsp.sum(axis=1);Pf=.5*(pa+pb)
   jump=np.column_stack((sb*ub-sa*ua,sb*vb-sa*va));n=np.column_stack((self.ne,self.nn));jn=np.sum(jump*n,axis=1)[:,None]*n
   M=.5*(sa[:,None]*na[:,None]*np.column_stack((ua,va))+sb[:,None]*nb[:,None]*np.column_stack((ub,vb))-lam[:,None]*jn-lamt[:,None]*(jump-jn))
   kt_a=.5*sa*(ua*ua+va*va-na*na);kt_b=.5*sb*(ub*ub+vb*vb-nb*nb)
   FE=a*ea+b*eb+.5*(pa*na+pb*nb)+.5*(lam-lamt)*(kt_b-kt_a)
   # Exact Killing pressure torque for constant midpoint perturbation;
   # Q66 low primitive and local terrain source remain unchanged.
   J=(R0*self.cf*M[:,0]+O*R0*R0*cf2*F)*m.length+Pf*R0*R0*(self.zp-self.zm)
   return np.column_stack((Fsp*m.length[:,None],FE*m.length,J,(M[:,1]+Pf*self.nn)*m.length))
  lowL,lowR=low(l),low(r);highL,a,twl=high(l,self.left_idx);highR,b,twr=high(r,self.right_idx);delta=flux(highL,highR,True)-flux(lowL,lowR,False);ok=a&b;delta[~ok]=0.
  # The same continuous edge domain factor applies to all shared columns.
  weight=np.minimum(stencil,np.minimum(twl,twr));delta*=weight[:,None]
  F=delta[:,:4].sum(axis=1);FW=delta[:,1:4].sum(axis=1);public=np.column_stack((F,delta[:,4],FW,delta[:,1],delta[:,5],delta[:,0],delta[:,2],delta[:,3]))
  why='local_gas' if np.any(weight>0.) else 'no_safe_traces'
  return public,delta[:,6],dict(invalid_faces=int(np.count_nonzero(eligible&~ok)),domain_eligible=bool(np.any(weight>0.)),domain_reason=why,domain_weight=float(weight.mean()),edge_weight=weight,stencil_weight=stencil,trace_weight_left=twl,trace_weight_right=twr,stencil_zero_edges=int(np.count_nonzero(~eligible)),trace_zero_edges=int(np.count_nonzero(eligible&(weight==0.))))
 def corrected_rhs(self,q,p,lowR,lowF,F,deltaK,alpha):
  m=self.m;d=F-lowF;rate=m.accumulate(-d,d)/m.area[:,None];dk=alpha*deltaK;nk=m.accumulate(-dk,dk)/m.area
  east=(rate[:,4]-p.rotation*m.radius*m.radius*self.coslat**2*rate[:,0])/(m.radius*self.coslat)
  return lowR+np.column_stack((rate[:,0],east[:,None]*self.east+nk[:,None]*self.north,rate[:,1],rate[:,2],rate[:,3],rate[:,7]))

def donor_limiter(q,low,high,dt,m,rec):
 """Finite gross-outflow budget allocated by exact local water filling.
 For each cell/species, low outgoing O0 plus convex extra demand e_j.
 Choose cap tau so sum_j min(e_j,tau)<=available B, with smallest
 demands funded first and equal cap on larger demands. Each edge uses
 min ratios across all affected donor species/sides; common all columns.
 Thus an arithmetic-tiny demand need not inherit another edge's strong
 restriction. No ignored outflow, stock floor, or state adjustment.
 """
 s,u,w,v,d,i,l=thermo.masses(q);stocks=np.column_stack((s,d,v,i,l));f0=low[:,[0,5,3,6,7]];fh=high[:,[0,5,3,6,7]]
 out0=m.accumulate(np.maximum(f0,0),np.maximum(-f0,0));el=np.maximum(0,np.maximum(fh,0)-np.maximum(f0,0));er=np.maximum(0,np.maximum(-fh,0)-np.maximum(-f0,0))
 allow=(1-64*np.finfo(float).eps)*m.area[:,None]*stocks/dt-out0
 if np.any(allow < -128*np.finfo(float).eps*np.maximum(1,out0)):raise ValueError('low anchor gross donor fails')
 B=np.maximum(0.,allow);ed=rec.ed;left=m.l[ed]==np.arange(m.n)[:,None];demand=np.where(left[:,:,None],el[ed],er[ed]);ss=np.sort(demand,axis=1);a,b,c=ss[:,0],ss[:,1],ss[:,2]
 # Exactly three neighbors on actual geodesic triangular sphere.
 tau=np.where(B/3<=a,B/3,np.where((B-a)/2<=b,(B-a)/2,B-a-b));tau=np.maximum(0.,tau)
 rl=np.ones_like(el);rr=np.ones_like(er);np.divide(tau[m.l],el,out=rl,where=el>0);np.divide(tau[m.r],er,out=rr,where=er>0)
 return np.minimum(1.,np.minimum(rl.min(axis=1),rr.min(axis=1)))

def entropy_edge_score(q,m,p,z,rec,delta,deltaK,alpha,dt):
 """Actual frozen-area directional score with total E including g z sigma.
 Zero-species derivative omitted; nonlinear finite-step test authoritative.
 """
 s,u,T,P,w,v,d,i,C,R,l=quantities(q,p,z);beta=1/T;ue=np.sum(u*rec.east,axis=1);un=np.sum(u*rec.north,axis=1)
 common=beta*(.5*np.sum(u*u,axis=1)+ue*p.rotation*m.radius*rec.coslat-p.g*z)
 g=np.tile(common[:,None],(1,4));mass=(d,v,i,l)
 for j,kind in enumerate(('dry','vapour','ice','liquid')):
  a=mass[j]>0
  if a.any():
   g[a,j]+=thermo.phase_entropy(T[a],kind,p)-beta[a]*thermo.phase_enthalpy(T[a],kind,p)
   if j<2:g[a,j]-=(p.R if j==0 else p.Rv)*(np.log(mass[j][a])+1.)
  g[~a,j]=0.
 grad=np.column_stack((g,beta,-beta*ue/(m.radius*rec.coslat),-beta*un));dflux=np.column_stack((delta[:,[5,3,6,7]],delta[:,1],delta[:,4],deltaK))
 return dt*alpha*np.sum((grad[m.r]-grad[m.l])*dflux,axis=1)

def entropy_reduce(q,m,p,z,rec,delta,deltaK,alpha,dt,gain,tol):
 scores=entropy_edge_score(q,m,p,z,rec,delta,deltaK,alpha,dt);eligible=np.flatnonzero((scores<0)&(alpha>0));need=max(0.,-gain+tol)*float(m.area@q[:,0]);chosen=np.zeros(len(alpha),bool)
 if len(eligible):
  order=eligible[np.argsort(scores[eligible],kind='stable')];cum=np.cumsum(-scores[order]);n=min(len(order),max(1,int(np.searchsorted(cum,2*need))+1));chosen[order[:min(n,max(1,(len(eligible)+1)//2))]]=True
 else:
  j=np.flatnonzero(alpha>0)
  if len(j):chosen[j[np.argmax(alpha[j]*np.linalg.norm(delta[j]/np.maximum(1,np.max(abs(delta),axis=0)),axis=1))]]=True
 return chosen

def run(q,z,m,p,seconds,*,high=True,active=True,dtmax=np.inf,heat=None,on_flux=None,quad=4,entropy_guard=True,audit_phase=False):
 """Actual shared finite donor low + corrected Euler phase and entropy guard.
 Static terrain datum and water energy reference removed before transport.
 """
 if not np.isfinite(seconds) or seconds<0 or np.isnan(dtmax) or dtmax<=0 or p.drag!=0:raise ValueError('unsupported time/dt/drag')
 z=terrain(z,m.n);z0=float(z.min());zc=z-z0;pp=replace(p,href=0.);q=_canonical(q,p,z,z0);thermo.masses(q)
 if q.shape!=(m.n,8) or np.max(abs(np.sum(q[:,1:4]*m.xyz,axis=1)))>1e-10*max(1,np.max(abs(q[:,1:4]))):raise ValueError('shape or non-tangent momentum')
 a=m.area;initial=a@q;j0=j_density(q,m,pp);J0=float(a@j0);Ja0=float(a@abs(j0));before=q.copy()
 q=phase(q,pp,zc) if active else q;quantities(q,pp,zc);netphase=a@(q[:,6:]-before[:,6:]);initial_phase=netphase.copy()
 rec=Reconstruction(m,quad);t=0.;steps=retries=0;Q=torque=0.;maxdonor=np.zeros(5);Tmin=1e9;Tmax=0.;minice=minliquid=1e9;crosses=triple_samples=stage_residual=0.
 checked=skipped=entropy_retries=0;high_eligible_steps=high_local_steps=high_all_low_steps=high_fade_steps=high_full_steps=0;high_zero_edges=high_positive_edges=high_full_edges=high_fade_edges=high_stencil_zero_edges=high_trace_zero_edges=0;domain_weight_sum=0.;max_domain_weight=0.;min_positive_domain_weight=1.;alpha_sum=0.;limited_faces=invalid_faces=bracket_shrinks=bracket_zero=entropy_repaired=entropy_face_events=entropy_fallback=0;entropy_min=1e99;entropy_total=0.;phase_min=1e99;phase_undefined=phase_negative=phase_audited=0;tolS=2e-12
 def observe(q):
  nonlocal Tmin,Tmax,minice,minliquid,triple_samples
  s,u,T,P,w,v,d,i,C,R,L=quantities(q,pp,zc);Tmin=min(Tmin,float(T.min()));Tmax=max(Tmax,float(T.max()));minice=min(minice,float(i.min()));minliquid=min(minliquid,float(L.min()));triple_samples+=int(np.count_nonzero((i>1e-10)&(L>1e-10)));return T
 prev=observe(q)
 while t<seconds:
  qt=thermal(q,zc,pp);enforce=entropy_guard and heat is None and (not active or q60.vapour_only(q));dt=min(seconds-t,base.bound(qt,m,pp)*.8,dtmax)
  lowR,lowF,meta=rec.calc(q,pp,zc);H=np.zeros(m.n) if heat is None else np.broadcast_to(heat(t),(m.n,));lowR[:,4]+=H
  if high:delta,deltaK,co=rec.correction(q,pp,zc,active)
  else:delta=np.zeros_like(lowF);deltaK=np.zeros(len(lowF));co=dict(invalid_faces=0,domain_eligible=False,domain_reason='disabled',domain_weight=0.,edge_weight=np.zeros(len(lowF)),stencil_weight=np.zeros(len(lowF)),trace_weight_left=np.zeros(len(lowF)),trace_weight_right=np.zeros(len(lowF)),stencil_zero_edges=0,trace_zero_edges=0)
  candidate=lowF+delta
  while True:
   try:
    dv0,_=base.require_donor(q,lowF,dt,m)
    if dv0>1-32*np.finfo(float).eps:raise ValueError('low anchor finite donor')
    low_raw=q+dt*lowR;low_final,anchor_ok=project_rows(low_raw,pp,zc,active)
    if not np.all(anchor_ok):raise ValueError('low anchor actual finite phase')
    anchor_gain=None
    if enforce:
     anchor_gain=q60.entropy_delta(qt,thermal(low_raw,zc,pp),a,pp)
     if anchor_gain < -tolS:entropy_retries+=1;raise ValueError('low anchor frozen terrain entropy')
    alpha=donor_limiter(q,lowF,candidate,dt,m,rec) if co['domain_eligible'] else np.zeros(len(lowF));alpha=np.where(co['edge_weight']>0.,alpha,0.);shrink=zero=eshrink=efallback=0;gain=None
    for attempt in range(34):
     F=lowF+alpha[:,None]*delta;rhs=rec.corrected_rhs(q,pp,lowR,lowF,F,deltaK,alpha);raw=q+dt*rhs
     nxt,ok=(low_final,anchor_ok.copy()) if not np.any(alpha) else project_rows(raw,pp,zc,active)
     if np.all(ok) and enforce and active:
      _,caloric_ok=project_rows(raw,pp,zc,False);ok&=caloric_ok
     if np.all(ok):
      if not enforce:break
      gain=q60.entropy_delta(qt,thermal(raw,zc,pp),a,pp)
      if gain>=-tolS:break
      if not np.any(alpha):raise ValueError('entropy anchor discrepancy')
      if eshrink>=16 or attempt>=31:efallback+=1;alpha[:]=0.
      else:
       chosen=entropy_reduce(raw,m,pp,zc,rec,delta,deltaK,alpha,dt,gain,tolS)
       if not np.any(chosen):raise ValueError('entropy selection exhaustion')
       alpha[chosen]*=.5;eshrink+=1;entropy_face_events+=int(chosen.sum())
      continue
     bad=(~ok[m.l])|(~ok[m.r])
     if not np.any(alpha[bad]>0):raise ValueError('low anchor phase discrepancy')
     if attempt>=12:alpha[bad]=0;zero+=int(bad.sum())
     else:alpha[bad]*=.5;shrink+=int(bad.sum())
    else:raise ValueError('terrain high guard exhaustion')
    dv,dfrac=base.require_donor(q,F,dt,m)
    if dv>1-32*np.finfo(float).eps:raise ValueError('final finite donor')
    ss,uu,ww,vv,dd,ii,ll=thermo.masses(q);old=np.column_stack((dd,vv,ii,ll));g=F[:,[5,3,6,7]]
    expected=old+dt*m.accumulate(-g,g)/m.area[:,None];scale=np.maximum(1,old+abs(expected));tol=64*np.finfo(float).eps*scale
    if np.any(expected < -tol):raise ValueError('negative independently transported species')
    _,_,_,rv,rd,ri,rl=thermo.masses(raw);actual=np.column_stack((rd,rv,ri,rl));err=float(np.max(abs(actual-expected)/scale))
    if err>1e-11:raise ValueError('raw constituent representation mismatch')
    T=quantities(nxt,pp,zc)[2];break
   except (ValueError,FloatingPointError):
    dt*=.5;retries+=1
    if dt<1e-6:raise RuntimeError('finite donor/phase/entropy terrain guard failed')
  dp=nxt[:,6:]-raw[:,6:];Jrate=float(np.sum(meta['j_face_left']-meta['j_face_right'],dtype=np.longdouble));torque+=dt*Jrate
  if enforce:checked+=1;entropy_min=min(entropy_min,gain);entropy_total+=gain;entropy_repaired+=int(eshrink>0 or efallback>0);entropy_fallback+=efallback
  elif active and entropy_guard and heat is None:skipped+=1
  if active and audit_phase:
   pg=q60.phase_entropy_audit(thermal(raw,zc,pp),thermal(nxt,zc,pp),pp);ok=np.isfinite(pg);phase_undefined+=int((~ok).sum());phase_audited+=int(ok.sum());phase_negative+=int((pg < -tolS).sum())
   if np.any(ok):phase_min=min(phase_min,float(pg[ok].min()))
  if on_flux is not None:on_flux(previous=_restore(q,p,z0),old=_restore(q,p,z0),raw=_restore(raw,p,z0),final=_restore(nxt,p,z0),flux=_restore_flux(F,p,z0),heat=H,dt=dt,mesh=m,phase_delta=dp,j_source=meta['j_source'].copy(),j_face_left=meta['j_face_left'].copy(),j_face_right=meta['j_face_right'].copy(),face_height=meta['face_height']+z0,entropy_gain=gain,entropy_anchor_gain=anchor_gain,low_raw=_restore(low_raw,p,z0),low_final=_restore(low_final,p,z0),low_flux=_restore_flux(lowF,p,z0),high_flux=_restore_flux(candidate,p,z0),alpha=alpha.copy(),edge_weight=co['edge_weight'].copy(),stencil_weight=co['stencil_weight'].copy(),trace_weight_left=co['trace_weight_left'].copy(),trace_weight_right=co['trace_weight_right'].copy(),correction_stats=dict(**{k:v for k,v in co.items() if not isinstance(v,np.ndarray)},bracket_shrinks=shrink,bracket_zero=zero,entropy_shrink_rounds=eshrink,entropy_fallback=efallback))
  netphase+=a@dp;Q+=float(a@H)*dt;maxdonor=np.maximum(maxdonor,dfrac);stage_residual=max(stage_residual,err)
  if high:
   ew=co['edge_weight'];positive=ew>0.;full=ew==1.;fade=positive&~full
   high_eligible_steps+=int(np.any(positive));high_local_steps+=int(np.any(positive)&np.any(~positive));high_all_low_steps+=int(not np.any(positive));high_fade_steps+=int(np.any(fade));high_full_steps+=int(np.all(full));high_zero_edges+=int((~positive).sum());high_positive_edges+=int(positive.sum());high_full_edges+=int(full.sum());high_fade_edges+=int(fade.sum());high_stencil_zero_edges+=co['stencil_zero_edges'];high_trace_zero_edges+=co['trace_zero_edges'];domain_weight_sum+=co['domain_weight'];max_domain_weight=max(max_domain_weight,float(ew.max()))
   if np.any(positive):min_positive_domain_weight=min(min_positive_domain_weight,float(ew[positive].min()))
  alpha_sum+=float(alpha.mean());limited_faces+=int(np.count_nonzero(alpha<1-1e-12));invalid_faces+=co['invalid_faces'];bracket_shrinks+=shrink;bracket_zero+=zero
  crosses+=int(np.count_nonzero((prev<thermo.TM)&(T>=thermo.TM)|(prev>thermo.TM)&(T<=thermo.TM)|(prev==thermo.TM)&(T!=thermo.TM)));q=nxt;t+=dt;steps+=1;prev=observe(q)
  if steps>1_000_000:raise RuntimeError('time guard')
 last=a@q;j=j_density(q,m,pp);J=float(a@j);Js=max(1.,Ja0,float(a@abs(j)));scale=lambda x,y:float((x-y)/max(1.,abs(y)))
 return _restore(q,p,z0),dict(steps=steps,retries=retries,minT=Tmin,maxT=Tmax,minice=minice,minliquid=minliquid,phase_boundary_events=crosses,triple_cell_samples=triple_samples,total_relative=scale(last[0],initial[0]),dry_relative=scale(last[0]-last[5],initial[0]-initial[5]),water_relative=scale(last[5],initial[5]),energy_relative_residual=float((last[4]-initial[4]-Q)/max(1.,abs(initial[4]))),heat_J=Q,vapour_budget_relative=float((last[6]-initial[6]-netphase[0])/max(1.,abs(initial[5]))),liquid_budget_relative=float((last[7]-initial[7]-netphase[1])/max(1.,abs(initial[5]))),net_phase_vapour_kg=float(netphase[0]),net_phase_liquid_kg=float(netphase[1]),initial_phase_vapour_kg=float(initial_phase[0]),terrain_torque_Nms=torque,axial_characteristic_relative_residual=(J-J0-torque)/Js,axial_characteristic_Nms=Js,max_raw_species_representation_relative=stage_residual,gross_donor_max_total_dry_vapour_ice_liquid=maxdonor.tolist(),entropy_checked_steps=checked,entropy_skipped_active=skipped,entropy_anchor_retries=entropy_retries,entropy_step_min=None if entropy_min==1e99 else entropy_min,entropy_sum_steps=entropy_total,phase_entropy_min=None if phase_min==1e99 else phase_min,phase_entropy_audited=phase_audited,phase_entropy_undefined=phase_undefined,phase_entropy_negative=phase_negative,high_eligible_steps=high_eligible_steps,high_local_steps=high_local_steps,high_all_low_steps=high_all_low_steps,high_positive_edges=high_positive_edges,high_zero_edges=high_zero_edges,high_full_edges=high_full_edges,high_fade_edges=high_fade_edges,high_stencil_zero_edges=high_stencil_zero_edges,high_trace_zero_edges=high_trace_zero_edges,high_fade_steps=high_fade_steps,high_full_weight_steps=high_full_steps,mean_domain_weight=domain_weight_sum/max(1,steps),max_domain_weight=max_domain_weight,min_positive_domain_weight=min_positive_domain_weight if high_eligible_steps else None,mean_alpha=alpha_sum/max(1,steps),limited_faces=limited_faces,invalid_high_faces=invalid_faces,bracket_shrinks=bracket_shrinks,bracket_zero=bracket_zero,entropy_repaired_steps=entropy_repaired,entropy_face_events=entropy_face_events,entropy_fallback_steps=entropy_fallback,mode='q79_terrain_local_gas_high' if high else 'q79_q66_anchor')
