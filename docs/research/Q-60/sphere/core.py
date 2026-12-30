"""Q60 actual Q54 shared MUSCL flux + finite-step frozen entropy guard.
Canonical water-energy coordinate throughout transport; active phase projection
at face traces and accepted stages. No global state correction or universal entropy claim.
"""
from pathlib import Path
import importlib.util,sys
from dataclasses import replace
import numpy as np
root=Path(__file__).resolve().parents[2]
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
base=load('q60_q49',root/'Q-49'/'sphere'/'core.py')
thermo=base.thermo;Mesh,Parameters,state,quantities,phase,partial_pressure,entropy_area,entropy_pressure,j_density,bound=(getattr(base,n) for n in ('Mesh','Parameters','state','quantities','phase','partial_pressure','entropy_area','entropy_pressure','j_density','bound'))
transport=base.geo.transport

def _canonical(q,p):
 a=np.asarray(q,float).copy();a[:,4]-=p.href*a[:,5];return a
def _restore(q,href):
 a=q.copy();a[:,4]+=href*a[:,5];return a
def _restore_flux(F,href):
 a=F.copy();a[:,1]+=href*a[:,2];return a

def enthalpy_bracket(q,p):
 """Finite stable equilibrium admissibility screen. Actual inversion still required."""
 s,w,v,l=q[:,0],q[:,5],q[:,6],q[:,7];d=s-w;i=(w-v)-l
 tol=16*np.finfo(float).eps*np.maximum(w,v+l)
 valid=np.isfinite(q).all(axis=1)&(d>0)&(v>=0)&(l>=0)&(i>=-tol)
 a=np.flatnonzero(valid)
 if len(a):
  S,W,D=s[a],w[a],d[a];u=q[a,1:4]/S[:,None];H=q[a,4]-.5*S*np.sum(u*u,axis=1)
  def end(T,k):
   t=np.full_like(H,T);V=thermo.th.sat_v(t,S,W,p,k)
   return p.cp*D*t+V*thermo.phase_enthalpy(t,'vapour',p)+(W-V)*thermo.phase_enthalpy(t,k,p)
  lo=end(p.Tmin,'ice');hi=end(p.Tmax,'liquid');err=64*np.finfo(float).eps*np.maximum(1,abs(H))
  valid[a]=(H>=lo-err)&(H<=hi+err)
 return valid

def project_rows(q,p,active=True):
 """Return projected rows and success mask. Never clip a failed row."""
 ok=enthalpy_bracket(q,p) if active else np.isfinite(q).all(axis=1)
 out=q.copy();ix=np.flatnonzero(ok)
 if len(ix):
  try:
   y=phase(q[ix],p) if active else q[ix].copy();quantities(y,p);out[ix]=y
  except (ValueError,FloatingPointError):
   for j in ix:
    try:
     y=phase(q[j:j+1],p) if active else q[j:j+1].copy();quantities(y,p);out[j]=y[0]
    except (ValueError,FloatingPointError):ok[j]=False
 return out,ok

class Reconstruction(base.Reconstruction):
 def __init__(self,m,quad=4):
  super().__init__(m,quad);k=np.cross([0.,0.,1.],m.mid);self.cf=np.linalg.norm(k,axis=1)
  self.ef=k/self.cf[:,None];self.nf=np.cross(m.mid,self.ef);self.ne=np.sum(self.ef*m.normal,axis=1);self.nn=np.sum(self.nf*m.normal,axis=1)
 def correction(self,q,p,active=True):
  m=self.m;l,r=m.l,m.r;R0=m.radius;O=p.rotation;c=self.coslat;c2=c*c
  s,u,T,P,w,v,d,i,C,R,L=quantities(q,p);f=np.column_stack((d,v,i,L))/s[:,None]
  U=np.sum(u*self.east,axis=1)/c;V=np.sum(u*self.north,axis=1);re=R/s;ce=C/s;A=(.5*U*U+O*R0*U)/(re*T)
  h=(q[:,4]-.5*s*np.sum(u*u,axis=1))/s
  if np.any(h<=0):raise ValueError('canonical enthalpy must be positive')
  # Actual Q43 residual tangent-vector reconstruction, Q49 reference density.
  residual=u-U[:,None]*np.cross([0.,0.,1.],m.xyz)
  vp=np.einsum('ni,nji->nj',residual,self.basis)
  vnb=transport(residual[self.nb].reshape(-1,3),m.xyz[self.nb].reshape(-1,3),np.repeat(m.xyz,3,axis=0)).reshape(m.n,3,3)
  vn=np.einsum('nki,nji->nkj',vnb,self.basis)
  B=np.log(s)-A*c2;logh=np.log(h);logt=np.log(T)
  vals=np.column_stack((B,U,logh,logt,vp,f))
  neigh=np.concatenate((B[self.nb][:,:,None],U[self.nb][:,:,None],logh[self.nb][:,:,None],logt[self.nb][:,:,None],vn,f[self.nb]),axis=2)
  inc=np.einsum('nkj,njd->nkd',self.face,np.einsum('njk,nkd->njd',self.L,neigh-vals[:,None,:]))
  mn=np.minimum(vals,neigh.min(axis=1));mx=np.maximum(vals,neigh.max(axis=1))
  # Suppress arithmetic-scale slopes before ratios; independently bounded
  # scalar fields and one common limiter across all four constituent fractions.
  tol=128*np.finfo(float).eps*np.maximum(1,np.maximum(abs(mn),abs(mx)))
  inc=np.where(abs(inc)<=tol[:,None,:],0.,inc)
  ratios=np.ones_like(inc);np.divide((mx-vals)[:,None,:],inc,out=ratios,where=inc>0);np.divide((mn-vals)[:,None,:],inc,out=ratios,where=inc<0)
  theta=np.maximum(0,np.minimum(1,ratios.min(axis=1)));theta[:,6:]=theta[:,6:].min(axis=1)[:,None]
  vv=vals[:,None,:]+theta[:,None,:]*(1-32*np.finfo(float).eps)*inc
  def low(idx):
   sig=s[idx]*np.exp(A[idx]*(self.cf*self.cf-c2[idx]));ue=U[idx]*self.cf;un=V[idx]
   pface=re[idx]*sig*T[idx];E=sig*(h[idx]+.5*(ue*ue+un*un));return sig,ue,un,pface,ce[idx]*sig,re[idx]*sig,sig[:,None]*f[idx],E
  def high(idx,side):
   val=vv[idx,side];U1=val[:,1];T1=T[idx]*np.exp(val[:,3]-logt[idx]);h1=h[idx]*np.exp(val[:,2]-logh[idx])
   ff=val[:,6:];Rmix=ff@np.array([p.R,p.Rv,0.,0.]);AA=(.5*U1*U1+O*R0*U1)/(Rmix*T1)
   sig=s[idx]*np.exp(val[:,0]-B[idx]+AA*self.cf*self.cf-A[idx]*c2[idx])
   res=np.einsum('ni,nij->nj',val[:,4:6],self.basis[idx]);uf=U1[:,None]*np.cross([0.,0.,1.],m.mid)+transport(res,m.xyz[idx],m.mid)
   E=sig*(h1+.5*np.sum(uf*uf,axis=1));W=sig*ff[:,1:4].sum(axis=1);Vv=sig*ff[:,1];Lq=sig*ff[:,3]
   raw=np.column_stack((sig,sig[:,None]*uf,E,W,Vv,Lq))
   qf,ok=project_rows(raw,p,active);ok&=np.all(ff>=0,axis=1)&np.isfinite(ff).all(axis=1)
   # Failed trace never supplies an alternative physical flux; use low
   # trace solely as safe placeholder, then zero correction on that face.
   ans=list(low(idx));k=np.flatnonzero(ok)
   if len(k):
    ss,uu,TT,PP,ww,vap,dd,ii,CC,RR,ll=quantities(qf[k],p)
    qans=(ss,np.sum(uu*self.ef[k],axis=1),np.sum(uu*self.nf[k],axis=1),PP,CC,RR,np.column_stack((dd,vap,ii,ll)),qf[k,4])
    for a,b in zip(ans,qans):a[k]=b
   return ans,ok
  def flux(Ls,Rs,split):
   sa,ua,va,pa,Ca,Ra,ma,ea=Ls;sb,ub,vb,pb,Cb,Rb,mb,eb=Rs
   na=ua*self.ne+va*self.nn;nb=ub*self.ne+vb*self.nn
   lam=np.maximum(abs(na)+np.sqrt((1+Ra/Ca)*pa/sa),abs(nb)+np.sqrt((1+Rb/Cb)*pb/sb))
   lamt=np.maximum(abs(na),abs(nb)) if split else lam
   a=.5*(na+lam);b=.5*(nb-lam);Fsp=a[:,None]*ma+b[:,None]*mb;F=Fsp.sum(axis=1)
   Pf=.5*(pa+pb)
   # Q43 normal acoustic vs tangential velocity diffusion split.
   jump=np.column_stack((sb*ub-sa*ua,sb*vb-sa*va));n=np.column_stack((self.ne,self.nn));jn=np.sum(jump*n,axis=1)[:,None]*n
   M=.5*(sa[:,None]*na[:,None]*np.column_stack((ua,va))+sb[:,None]*nb[:,None]*np.column_stack((ub,vb))-lam[:,None]*jn-lamt[:,None]*(jump-jn))+Pf[:,None]*n
   kt_a=.5*sa*(ua*ua+va*va-na*na);kt_b=.5*sb*(ub*ub+vb*vb-nb*nb)
   FE=a*ea+b*eb+.5*(pa*na+pb*nb)+.5*(lam-lamt)*(kt_b-kt_a)
   J=R0*self.cf*M[:,0]+O*R0*R0*self.cf*self.cf*F
   return np.column_stack((Fsp,FE,J,M[:,1]))*m.length[:,None]
  lowL,lowR=low(l),low(r);highL,a=high(l,self.left_idx);highR,b=high(r,self.right_idx)
  delta=flux(highL,highR,True)-flux(lowL,lowR,False)
  ok=a&b;delta[~ok]=0
  # Internal [D,V,I,L,E,J,K], explicit common columns.
  F=delta[:,:4].sum(axis=1);FW=delta[:,1:4].sum(axis=1)
  public=np.column_stack((F,delta[:,4],FW,delta[:,1],delta[:,5],delta[:,0],delta[:,2],delta[:,3]))
  return public,delta[:,6],dict(invalid_faces=int(np.count_nonzero(~ok)))
 def corrected_rhs(self,q,p,lowR,lowF,F,deltaK,alpha):
  m=self.m;d=F-lowF;rate=m.accumulate(-d,d)/m.area[:,None]
  dk=alpha*deltaK;nk=m.accumulate(-dk,dk)/m.area
  east=(rate[:,4]-p.rotation*m.radius*m.radius*self.coslat**2*rate[:,0])/(m.radius*self.coslat)
  return lowR+np.column_stack((rate[:,0],east[:,None]*self.east+nk[:,None]*self.north,rate[:,1],rate[:,2],rate[:,3],rate[:,7]))

def donor_limiter(q,low,high,dt,m):
 s,u,w,v,d,i,l=thermo.masses(q);stocks=np.column_stack((s,d,v,i,l))
 f0=low[:,[0,5,3,6,7]];fh=high[:,[0,5,3,6,7]]
 out0=m.accumulate(np.maximum(f0,0),np.maximum(-f0,0))
 # Convex outgoing bound: extra=max(out(high)-out(low),0), not
 # abs(delta), allowing an inflow to remain an inflow at exact-zero donor.
 el=np.maximum(0,np.maximum(fh,0)-np.maximum(f0,0));er=np.maximum(0,np.maximum(-fh,0)-np.maximum(-f0,0))
 extra=m.accumulate(el,er)
 allow=(1-64*np.finfo(float).eps)*m.area[:,None]*stocks/dt-out0
 if np.any(allow < -128*np.finfo(float).eps*np.maximum(1,out0)):raise ValueError('low anchor gross donor fails')
 ratio=np.ones_like(extra);np.divide(np.maximum(0,allow),extra,out=ratio,where=extra>0);ratio=np.minimum(1,ratio)
 left=np.where(el>0,ratio[m.l],1.);right=np.where(er>0,ratio[m.r],1.)
 return np.minimum(left.min(axis=1),right.min(axis=1))

def vapour_only(q):
 """All cells genuinely gas-only, apart from dependent residual roundoff."""
 w,v,l=q[:,5],q[:,6],q[:,7];return bool(np.all(l==0.) and np.all(abs(w-v)<=16*np.finfo(float).eps*np.maximum(w,v)))

def entropy_delta(a,b,weights,p):
 """Area-weighted S_A change per initial mass; subtract before summation."""
 sa=entropy_area(a,p).astype(np.longdouble);sb=entropy_area(b,p).astype(np.longdouble)
 return float(np.sum(np.asarray(weights,np.longdouble)*(sb-sa))/np.sum(np.asarray(weights,np.longdouble)*a[:,0]))

def entropy_edge_score(q,m,p,rec,delta,deltaK,alpha,dt):
 """Directional derivative of total area entropy along each shared edge.
 Used only to select faces; exact nonlinear finite-step test accepts/rejects.
 Undefined chemical derivatives at absent species are not fabricated; their
 score omitted (the exact entropy test remains authoritative).
 """
 s,u,T,P,w,v,d,i,C,R,l=quantities(q,p);beta=1/T;ue=np.sum(u*rec.east,axis=1);un=np.sum(u*rec.north,axis=1)
 k=.5*np.sum(u*u,axis=1);common=beta*(k+ue*p.rotation*m.radius*rec.coslat)
 g=np.tile(common[:,None],(1,4));mass=(d,v,i,l)
 for j,kind in enumerate(('dry','vapour','ice','liquid')):
  a=mass[j]>0
  if a.any():
   # Q49 physical phase entropy and enthalpy, both at actual decoded T.
   g[a,j]+=thermo.phase_entropy(T[a],kind,p)-beta[a]*thermo.phase_enthalpy(T[a],kind,p)
   if j<2:g[a,j]-=(p.R if j==0 else p.Rv)*(np.log(mass[j][a])+1.)
  g[~a,j]=0.
 J=-beta*ue/(m.radius*rec.coslat);K=-beta*un
 grad=np.column_stack((g,beta,J,K));dflux=np.column_stack((delta[:,[5,3,6,7]],delta[:,1],delta[:,4],deltaK))
 return dt*alpha*np.sum((grad[m.r]-grad[m.l])*dflux,axis=1)

def entropy_reduce(q,m,p,rec,delta,deltaK,alpha,dt,gain,tol):
 """Select entropy-adverse faces, not a uniform global alpha/state rescale."""
 scores=entropy_edge_score(q,m,p,rec,delta,deltaK,alpha,dt)
 eligible=np.flatnonzero((scores<0)&(alpha>0));need=max(0.,-gain+tol)*float(m.area@q[:,0]);chosen=np.zeros(len(alpha),bool)
 if len(eligible):
  order=eligible[np.argsort(scores[eligible],kind='stable')];cum=np.cumsum(-scores[order]);n=min(len(order),max(1,int(np.searchsorted(cum,2*need))+1))
  # At most half the adverse faces each iteration; bounded fallback below.
  chosen[order[:min(n,max(1,(len(eligible)+1)//2))]]=True
 else:
  # Exact nonlinear failure may not have a negative first derivative at a
  # zero species. Try the largest remaining correction in normalized coords.
  j=np.flatnonzero(alpha>0)
  if len(j):chosen[j[np.argmax(alpha[j]*np.linalg.norm(delta[j]/np.maximum(1,np.max(abs(delta),axis=0)),axis=1))]]=True
 return chosen

def phase_entropy_audit(raw,final,p):
 """Cell-local S_p phase-only audit, never evaluate undefined raw phase."""
 n=len(raw);g=np.full(n,np.nan);changed=np.any(raw[:,6:]!=final[:,6:],axis=1);g[~changed]=0.
 def recurse(ix):
  if len(ix)==0:return
  try:g[ix]=(entropy_pressure(final[ix],p)-entropy_pressure(raw[ix],p))/raw[ix,0]
  except (ValueError,FloatingPointError):
   if len(ix)>1:
    k=len(ix)//2;recurse(ix[:k]);recurse(ix[k:])
 recurse(np.flatnonzero(changed));return g

def run(q,m,p,seconds,*,high=True,active=True,dtmax=np.inf,heat=None,on_flux=None,quad=4,entropy_guard=True,audit_phase=False):
 if not np.isfinite(seconds) or seconds<0 or dtmax<=0 or p.drag!=0:raise ValueError('unsupported time or drag')
 # Entire numerical path in fixed enthalpy reference, not merely projection
 # metric. Public callbacks and result energy/flux transformed back exactly.
 href=p.href;pp=replace(p,href=0.);q=_canonical(q,p);thermo.masses(q)
 if np.max(abs(np.sum(q[:,1:4]*m.xyz,axis=1)))>1e-10*max(1,np.max(abs(q[:,1:4]))):raise ValueError('non-tangent momentum')
 a=m.area;initial=a@q;j0=j_density(q,m,pp);J0=float(a@j0);Jabs0=float(a@abs(j0));before=q.copy()
 eq=lambda x:phase(x,pp) if active else x
 q=eq(q);netphase=a@(q[:,6:]-before[:,6:]);initial_phase=netphase.copy()
 rec=Reconstruction(m,quad);t=0.;steps=0;retries=0;Q=0.;maxdonor=np.zeros(5);Tmin=1e9;Tmax=0.;minice=1e9;minliquid=1e9;maxsup=0.;maxsat=0.;crosses=0;triple_samples=0;stage_residual=0.
 alpha_sum=0.;limited_faces=0;invalid_faces=0;bracket_shrinks=0;bracket_zero=0
 entropy_enabled=entropy_guard and heat is None;entropy_checked_steps=0;entropy_skipped_active=0;entropy_tol=2e-12;entropy_min=1e99;entropy_total=0.;entropy_repairs=0;entropy_face_events=0;entropy_fallback=0;entropy_anchor_retries=0;phase_min=1e99;phase_undefined=0;phase_negative=0;phase_audited=0
 def observe(x):
  nonlocal Tmin,Tmax,minice,minliquid,maxsup,maxsat,triple_samples
  ss,u,T,P,w,v,d,i,C,R,l=quantities(x,pp);pv=pp.g*ss*pp.Rv*v/R;es=np.empty_like(T)
  for kind,mask in [('ice',T<=thermo.TM),('liquid',T>thermo.TM)]:
   if mask.any():es[mask]=thermo.psat(T[mask],kind)
  Tmin=min(Tmin,float(T.min()));Tmax=max(Tmax,float(T.max()));minice=min(minice,float(i.min()));minliquid=min(minliquid,float(l.min()))
  maxsup=max(maxsup,float(np.max(np.maximum(0,(pv-es)/es))));cloud=i+l>1e-10
  if np.any(cloud):maxsat=max(maxsat,float(np.max(abs(pv[cloud]/es[cloud]-1))))
  triple_samples+=int(np.count_nonzero((i>1e-10)&(l>1e-10)))
  return T
 prevT=observe(q)
 while t<seconds:
  enforce_step=entropy_enabled and (not active or vapour_only(q))
  dt=min(seconds-t,bound(q,m,pp)*.8,dtmax)
  lowR,lowF,_=rec.calc(q,pp);Q1=np.zeros(m.n) if heat is None else np.broadcast_to(heat(t),(m.n,));lowR[:,4]+=Q1
  if high:delta,deltaK,co=rec.correction(q,pp,active)
  else:delta=np.zeros_like(lowF);deltaK=np.zeros(len(lowF));co=dict(invalid_faces=0)
  candidate=lowF+delta
  while True:
   try:
    dv0,_=base.require_donor(q,lowF,dt,m)
    if dv0>1-32*np.finfo(float).eps:raise ValueError('low anchor finite donor')
    # The genuinely accepted Q49 anchor must pass the actual finite stable
    # phase inversion as well as donor check, before any correction.
    low_raw=q+dt*lowR;low_final,anchor_ok=project_rows(low_raw,pp,active)
    if not np.all(anchor_ok):raise ValueError('low anchor actual phase bracket')
    if enforce_step:
     # Frozen transport is tested before, never across, phase projection.
     anchor_gain=entropy_delta(q,low_raw,m.area,pp)
     if anchor_gain < -entropy_tol:
      entropy_anchor_retries+=1;raise ValueError('low anchor frozen entropy failure')
    alpha=donor_limiter(q,lowF,candidate,dt,m) if high else np.zeros(len(lowF))
    shrink=zero=eshrink=efallback=0;gain=0.
    for attempt in range(34):
     F=lowF+alpha[:,None]*delta
     rhs=rec.corrected_rhs(q,pp,lowR,lowF,F,deltaK,alpha);raw=q+dt*rhs
     nxt,ok=(low_final,anchor_ok) if not np.any(alpha) else project_rows(raw,pp,active)
     if np.all(ok) and enforce_step and active:
      # Old all-vapour stages can be checked as frozen transport only if
      # the preprojection candidate is calorically defined. If not, repair
      # incident corrections, rather than invent a metastable raw T.
      _,caloric_ok=project_rows(raw,pp,False);ok &= caloric_ok
     if np.all(ok):
      if not enforce_step:break
      gain=entropy_delta(q,raw,m.area,pp)
      if gain>=-entropy_tol:break
      # An entropy-admissible low anchor is already validated. Search only
      # local adverse edges; bounded zero-correction fallback is explicit.
      if not np.any(alpha):raise ValueError('entropy anchor discrepancy')
      if eshrink>=16 or attempt>=31:
       efallback+=1;alpha[:]=0.
      else:
       chosen=entropy_reduce(raw,m,pp,rec,delta,deltaK,alpha,dt,gain,entropy_tol)
       if not np.any(chosen):raise ValueError('entropy selection exhaustion')
       alpha[chosen]*=.5;eshrink+=1;entropy_face_events+=int(chosen.sum())
      continue
     # Local energy/phase admissibility repair, same alpha for every column.
     bad=(~ok[m.l])|(~ok[m.r])
     if not np.any(alpha[bad]>0):raise ValueError('low anchor phase bracket')
     if attempt>=12:alpha[bad]=0;zero+=int(bad.sum())
     else:alpha[bad]*=.5;shrink+=int(bad.sum())
    else:raise ValueError('local bracket correction exhaustion')
    dv,dfrac=base.require_donor(q,F,dt,m)
    if dv>1-32*np.finfo(float).eps:raise ValueError('final gross donor')
    ss,uu,ww,vv,dd,ii,ll=thermo.masses(q);old=np.column_stack((dd,vv,ii,ll));g=F[:,[5,3,6,7]]
    expected=old+dt*m.accumulate(-g,g)/m.area[:,None];scale=np.maximum(1,old+abs(expected));tol=64*np.finfo(float).eps*scale
    if np.any(expected < -tol):raise ValueError('negative independently transported species')
    _,_,_,rv,rd,ri,rl=thermo.masses(raw);actual=np.column_stack((rd,rv,ri,rl));err=float(np.max(abs(actual-expected)/scale))
    if err>1e-11:raise ValueError('raw constituent representation mismatch')
    newT=quantities(nxt,pp)[2];break
   except (ValueError,FloatingPointError):
    dt*=.5;retries+=1
    if dt<1e-6:raise RuntimeError('finite donor/local phase correction guard failed')
  dp=nxt[:,6:]-raw[:,6:]
  if enforce_step:
   entropy_checked_steps+=1;entropy_min=min(entropy_min,gain);entropy_total+=gain;entropy_repairs+=int(eshrink>0 or efallback>0);entropy_fallback+=efallback
  elif active and entropy_enabled:entropy_skipped_active+=1
  if active and audit_phase:
   pg=phase_entropy_audit(raw,nxt,pp);valid=np.isfinite(pg);phase_undefined+=int((~valid).sum());phase_audited+=int(valid.sum());phase_negative+=int((pg < -entropy_tol).sum())
   if np.any(valid):phase_min=min(phase_min,float(pg[valid].min()))
  if on_flux is not None:on_flux(previous=_restore(q,href),old=_restore(q,href),raw=_restore(raw,href),final=_restore(nxt,href),flux=_restore_flux(F,href),low_raw=_restore(low_raw,href),low_final=_restore(low_final,href),low_flux=_restore_flux(lowF,href),high_flux=_restore_flux(candidate,href),alpha=alpha.copy(),heat=Q1,dt=dt,mesh=m,phase_delta=dp,j_source=np.zeros(m.n),correction_stats=dict(**co,bracket_shrinks=shrink,bracket_zero=zero,entropy_gain=gain if enforce_step else None,entropy_anchor_gain=anchor_gain if enforce_step else None,entropy_shrink_rounds=eshrink,entropy_fallback=efallback))
  netphase+=a@dp;Q+=float(a@Q1)*dt;maxdonor=np.maximum(maxdonor,dfrac);stage_residual=max(stage_residual,err)
  alpha_sum+=float(alpha.mean());limited_faces+=int(np.count_nonzero(alpha<1-1e-12));invalid_faces+=co['invalid_faces'];bracket_shrinks+=shrink;bracket_zero+=zero
  crosses+=int(np.count_nonzero((prevT<thermo.TM)&(newT>=thermo.TM)|(prevT>thermo.TM)&(newT<=thermo.TM)|(prevT==thermo.TM)&(newT!=thermo.TM)))
  q=nxt;t+=dt;steps+=1;prevT=observe(q)
  if steps>1_000_000:raise RuntimeError('time guard')
 last=a@q;j=j_density(q,m,pp);J=float(a@j);Jscale=max(1.,Jabs0,float(a@abs(j)));scale=lambda x,y:float((x-y)/max(1,abs(y)))
 return _restore(q,href),dict(steps=steps,retries=retries,minT=Tmin,maxT=Tmax,minice=minice,minliquid=minliquid,max_supersaturation=maxsup,max_cloud_saturation_relative=maxsat,phase_boundary_events=crosses,triple_cell_samples=triple_samples,total_relative=scale(last[0],initial[0]),dry_relative=scale(last[0]-last[5],initial[0]-initial[5]),water_relative=scale(last[5],initial[5]),energy_relative_residual=float((last[4]-initial[4]-Q)/max(1,abs(initial[4]))),heat_J=Q,vapour_budget_relative=float((last[6]-initial[6]-netphase[0])/max(1,abs(initial[5]))),liquid_budget_relative=float((last[7]-initial[7]-netphase[1])/max(1,abs(initial[5]))),net_phase_vapour_kg=float(netphase[0]),net_phase_liquid_kg=float(netphase[1]),initial_phase_vapour_kg=float(initial_phase[0]),axial_characteristic_relative_residual=(J-J0)/Jscale,axial_characteristic_Nms=Jscale,max_raw_species_representation_relative=stage_residual,gross_donor_max_total_dry_vapour_ice_liquid=maxdonor.tolist(),mean_alpha=alpha_sum/max(1,steps),limited_faces=limited_faces,invalid_high_faces=invalid_faces,bracket_shrinks=bracket_shrinks,bracket_zero=bracket_zero,entropy_guard_enabled=entropy_enabled,entropy_checked_steps=entropy_checked_steps,entropy_skipped_active=entropy_skipped_active,entropy_step_min=None if entropy_min==1e99 else entropy_min,entropy_sum_steps=entropy_total,entropy_repaired_steps=entropy_repairs,entropy_face_events=entropy_face_events,entropy_fallback_steps=entropy_fallback,entropy_anchor_retries=entropy_anchor_retries,phase_entropy_min=None if phase_min==1e99 else phase_min,phase_entropy_undefined=phase_undefined,phase_entropy_negative=phase_negative,phase_entropy_audited=phase_audited,mode='q60_shared_guarded' if high else 'q60_q49_anchor')
