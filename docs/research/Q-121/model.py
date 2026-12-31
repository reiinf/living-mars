"""Bounded common variable-composition dry + Q49 water two-layer bridge.
Actual Q108 shared flux geometry, Q115 proxy dry species capacities, Q114
finite packet mixing/fall. No radiation/ground exchange or IX change.
"""
from pathlib import Path
import sys,importlib.util,math,json,hashlib,io,zipfile
from dataclasses import replace
import numpy as np
P=Path(__file__).resolve().parent; D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q114=load('q121_q114',D/'Q-114/model.py');q108=q114.q108;q84=q108.q84;q101=q108.q101;th=q108.th;p=q108.p;q102=q108.q102
q115=load('q121_q115',D/'Q-115/model.py'); q109=q115.q109;q113=q115.q113
Ri=q115.Ri;cpi=q115.cpi;G=q108.G;OMEGA=q108.OMEGA
sha=lambda x:hashlib.sha256(x).hexdigest()

def coeff(C,Rs,Cps):
 C=np.asarray(C,float);Rs=np.asarray(Rs,float);Cps=np.asarray(Cps,float)
 if C.ndim!=3 or C.shape[1:]!=(2,6) or Rs.shape!=(6,) or Cps.shape!=(6,) or not np.isfinite(C).all() or not np.isfinite(Rs).all() or not np.isfinite(Cps).all() or np.any(C<0) or np.any(C[...,5]!=0) or np.any(Rs<=0) or np.any(Cps<=Rs):raise ValueError('identified dry species, positive proxy cp>R, zero unknown other')
 dry=C.sum(-1);r=C@Rs;cp=C@Cps
 if np.any(dry<=0):raise ValueError('positive dry inventory')
 return dry,r,cp

def local_params(row,d,r,cp,over):
 # Exact Q49 ideal dry mixture enthalpy and gas partial pressure at fixed
 # species stocks: cp_eff=ΣCi cp_i/d, R_eff=ΣCi Ri/d. Effective g only
 # translates own-layer mass to actual pressure overburden, no new gravity.
 return replace(p,R=float(r/d),cp=float(cp/d),g=float(G*over/row[0]))

def check(q,C,Rs=Ri,Cps=cpi):
 q=np.asarray(q,float);d,r,cp=coeff(C,Rs,Cps)
 if q.shape!=C.shape[:2]+(8,) or not np.isfinite(q).all():raise ValueError('q8 state shape/finite')
 th.masses(q.reshape(-1,8));d0=q[:,:,0]-q[:,:,5]
 if np.max(abs(d-d0)/d)>1e-12 or np.any(q[:,:,5]/d>.02):raise ValueError('independent dry mass mismatch or trace water >2%')
 return d,r,cp

def project(q,C,Rs=Ri,Cps=cpi):
 d,r,cp=check(q,C,Rs,Cps);out=q.copy();s=q[:,:,0];w=q[:,:,5];K=.5*np.sum(q[:,:,1:4]**2,axis=2)/s;H=q[:,:,4]-K
 T=np.empty_like(s);dry=w==0
 # Dry exact calorically-perfect proxy; water-free Q49 analytically shares this inverse.
 T[dry]=H[dry]/cp[dry]
 over=np.column_stack((s.sum(axis=1),s[:,1]))
 for i,k in zip(*np.where(~dry)):
  pp=local_params(q[i,k],d[i,k],r[i,k],cp[i,k],over[i,k]); b,t=th.equilibrium(q[i,k:k+1],pp);out[i,k]=b[0];T[i,k]=t[0]
 if np.any((T<p.Tmin-1e-10)|(T>p.Tmax+1e-10)):raise ValueError('no extrapolated phase/caloric temperature')
 return out,T

def geometry(q,C,z,Rs=Ri,Cps=cpi):
 q,T=project(q,C,Rs,Cps);d,r,cp=check(q,C,Rs,Cps);s=q[:,:,0];v=q[:,:,6];u=q[:,:,1:4]/s[:,:,None];K=.5*s*np.sum(u*u,axis=2);H=q[:,:,4]-K
 Pb=G*s.sum(axis=1);Pi=G*s[:,1];PI=(r+p.Rv*v)*T;h=PI[:,0]/(G*s[:,0])*np.log(Pb/Pi);zi=z+h
 E=H+K+G*s*z[:,None]+np.column_stack((-Pi*h,Pi*h));return q,dict(T=T,s=s,u=u,Pb=Pb,Pi=Pi,PiInt=PI,h=h,zi=zi,H=H,K=K,E=E,d=d,r=r,cp=cp)

def constituent(q,C):
 W,V,L=q[:,:,5],q[:,:,6],q[:,:,7];I=(W-V)-L
 if np.any(I< -16*np.finfo(float).eps*np.maximum(W,V+L)):raise ValueError('negative dependent ice')
 return np.concatenate((C,V[:,:,None],np.maximum(I,0.)[:,:,None],L[:,:,None]),axis=2)

def root_lower(row,d,r,cap,over,Hfixed,c,beta):
 s=row[0];K=.5*np.sum(row[1:4]**2)/s;pp=local_params(row,d,r,cap,over)
 if row[5]==0:
  # Actual Q115 linear inversion of H-c h(H)=known.
  den=1-c*beta*r/cap
  if den<=0:raise ValueError('singular work adjustment')
  H=Hfixed/den;T=H/cap;h=beta*r*T
  if not p.Tmin<=T<=p.Tmax:raise ValueError('dry work outside temperature range')
  x=row.copy();x[4]=H+K
  return x,T,h,1
 # Actual Q102 finite Q49 pressure-work root, parameterised solely by
 # transported independent dry mixture. No new EOS branch or saturation law.
 return q102.root_lower(row,pp,Hfixed,c,beta)

def horizontal(q,C,z,m,dt,omega=OMEGA,Rs=Ri,Cps=cpi):
 if not np.isfinite(dt) or dt<=0 or not np.isfinite(omega) or abs(omega)>.001:raise ValueError('finite positive step')
 q108.validate_mesh(m);q,a=geometry(q,C,z,Rs,Cps);s,u=a['s'],a['u'];z=np.asarray(z,float);A=m.area;L=m.length;l,r=m.l,m.r
 if np.max(abs(np.sum(u*m.xyz[:,None,:],axis=2)))>1e-9:raise ValueError('tangent velocity')
 c,e,n=q84.basis(m);I=q84.arc(m)
 X=constituent(q,C);Csum=a['cp']+p.cpv*X[:,:,6];Rsum=a['r']+p.Rv*X[:,:,6]
 for k,j in [('ice',7),('liquid',8)]:
  mask=X[:,:,j]>16*np.finfo(float).eps*q[:,:,5]
  if np.any(mask):Csum[mask]+=X[:,:,j][mask]*th.phase_cp(a['T'][mask],k,p)
 speed=np.sqrt((1+Rsum/(Csum-Rsum))*a['PiInt']/s)+np.linalg.norm(u,axis=2);vmax=float(speed.max())
 ac=float(dt*np.max(m.accumulate(L,L)/A)*vmax)
 if np.any(Csum<=Rsum) or ac>.5 or abs(2*omega*dt)>.25:raise ValueError('finite acoustic/Coriolis guard')
 parts=q84.forces(a,z,m);df=parts.sum(axis=0);imp=-.5*dt*L[:,None,None]*df[:,:,None]*m.normal[:,None,:];dvec=q84.scat(m,q84.trans(imp,m.mid,m.xyz[l]),q84.trans(imp,m.mid,m.xyz[r]))/A[:,None,None]
 J0=q84.Jdensity(m,s,u,omega);pf=.5*(a['PiInt'][l]+a['PiInt'][r]);FJP=pf*I[:,None];St=-parts[1]*I[:,None];Si=-parts[2]*I[:,None]
 pd=q84.div(m,FJP);td=q84.source(m,St);iid=q84.source(m,Si);Jk=np.asarray(np.asarray(J0,np.longdouble)+dt*(pd+td+iid)/A[:,None],float)
 ue=np.sum(u*e[:,None,:],axis=2);cor=-2*omega*m.xyz[:,2,None]*s*ue;north=np.sum((s[:,:,None]*u+dvec)*n[:,None,:],axis=2)+dt*cor
 relk=Jk-omega*m.radius**2*c[:,None]**2*s;kicked=relk[:,:,None]/(m.radius*c[:,None,None])*e[:,None,:]+north[:,:,None]*n[:,None,:];uk=kicked/s[:,:,None]
 ul=q84.trans(uk[l],m.xyz[l],m.mid);ur=q84.trans(uk[r],m.xyz[r],m.mid);uf=.5*np.sum((ul+ur)*m.normal[:,None,:],axis=2);don=np.where(uf>=0,l[:,None],r[:,None]);j=np.arange(2)[None,:]
 F=L[:,None]*uf*s[don,j];vel=np.where((uf>=0)[:,:,None],ul,ur);FM=F[:,:,None]*vel;FE=L[:,None]*uf*(a['E'][don,j]+pf);FJA=F*(m.radius*np.cross(m.mid[:,None,:],vel)[:,:,2]+omega*m.radius**2*(1-m.mid[:,2,None]**2))
 # Single common face for NINE constituents; independent aggregate donor
 # accounting; no post transport renormalization; no alternate flux field.
 Xld=X.astype(np.longdouble);fr=Xld/Xld.sum(-1)[...,None];FX=F.astype(np.longdouble)[...,None]*fr[don,j]
 donor=np.zeros_like(Xld);np.add.at(donor,l,np.maximum(FX,0));np.add.at(donor,r,np.maximum(-FX,0));f=dt*donor/A[:,None,None];ratio=np.divide(f,Xld,out=np.zeros_like(f),where=Xld>0)
 if np.any((Xld==0)&(f>0)) or np.max(ratio)>.2:raise ValueError('aggregate constituent donor bound')
 rr=np.zeros_like(Xld);np.add.at(rr,l,-FX);np.add.at(rr,r,FX);Xn=Xld+dt*rr/A[:,None,None]
 if np.any(Xn<0):raise ValueError('negative independently transported species')
 sn=s+dt*q84.scat(m,-F,F)/A[:,None]
 if np.max(abs(Xn.sum(-1)-sn)/sn)>1e-12:raise ArithmeticError('common mass ledger')
 # Independent inherited collapsed Q108 donor guard as an additional check.
 fc=np.concatenate((FX[:,:,:6].sum(-1)[...,None],FX[:,:,6:]),axis=-1)
 q108.checked_donors(q,F,FE,np.asarray(fc,float),FJA,dt,m)
 Cn=np.asarray(Xn[:,:,:6],float);dry,rn,cpn=coeff(Cn,Rs,Cps)
 adv=dt*q84.scat(m,q84.trans(-FM,m.mid,m.xyz[l]),q84.trans(FM,m.mid,m.xyz[r]))/A[:,None,None];ad=q84.div(m,FJA);Jn=np.asarray(np.asarray(Jk,np.longdouble)+dt*ad/A[:,None],float);reln=Jn-omega*m.radius**2*c[:,None]**2*sn;north=np.sum((kicked+adv)*n[:,None,:],axis=2);mom=reln[:,:,None]/(m.radius*c[:,None,None])*e[:,None,:]+north[:,:,None]*n[:,None,:];un=mom/sn[:,:,None];K=.5*sn*np.sum(un*un,axis=2)
 Eprov=a['E']+dt*q84.scat(m,-FE,FE)/A[:,None];Pn=G*sn[:,1];Pmid=.5*(a['Pi']+Pn);beta=np.log(G*sn.sum(axis=1)/Pn)/(G*sn[:,0])
 raw=np.zeros_like(q);raw[:,:,0]=sn;raw[:,:,1:4]=mom;raw[:,:,5]=np.asarray(Xn[:,:,6:].sum(-1),float);raw[:,:,6]=Xn[:,:,6];raw[:,:,7]=Xn[:,:,8]
 if np.max(abs(constituent(raw,Cn)-Xn))>1e-8:raise ArithmeticError('raw species representation')
 offset=G*z[:,None]*sn;Hfixed=Eprov[:,0]-K[:,0]-offset[:,0]+Pmid*a['h'];out=raw.copy();hh=np.zeros(m.n);ni=np.zeros(m.n,int)
 for i in range(m.n):out[i,0],_,hh[i],ni[i]=root_lower(raw[i,0],dry[i,0],rn[i,0],cpn[i,0],sn[i].sum(),Hfixed[i],Pn[i]-Pmid[i],beta[i])
 W=Pmid*(hh-a['h']);out[:,1,4]=Eprov[:,1]+W-offset[:,1]-Pn*hh;out,b=geometry(out,Cn,z,Rs,Cps)
 phi=.5*(hh+a['h'])*(Pn-a['Pi']);identity=Pn*hh-a['Pi']*a['h']-W-phi;expected=a['E']+dt*q84.scatter_ind(m,FE)/A[:,None]+np.column_stack((-W,W));actualJ=q84.Jdensity(m,sn,un,omega)
 je=np.asarray(J0,np.longdouble)+dt*(q84.scatter_ind(m,FJP+FJA)+td+iid)/A[:,None];relJ=float(np.max(abs(actualJ-je)/(sn*m.radius*vmax)));localE=float(np.max(abs(b['E']-expected)))
 if localE>1e-4 or np.max(abs(identity))>1e-5 or relJ>1e-11:raise ArithmeticError('moving work/energy/axial ledger')
 return out,Cn,dict(F=F,FX=np.asarray(FX,float),FE=FE,FJP=FJP,FJA=FJA,St=St,Si=Si,W=W,phi=phi,phase=constituent(out,Cn)-constituent(raw,Cn),raw=raw,localE=localE,localJ=relJ,workProduct=float(np.max(abs(identity))),donor=float(np.max(ratio)),ac=ac,iterations=int(ni.max()))

def vertical(q,C,z,m,dt,K=1000.,r=3e-6,fall=True,omega=OMEGA,Rs=Ri,Cps=cpi):
 if not np.isfinite(dt+K+r) or dt<=0 or K<0 or not .1e-6<=r<=35e-6:raise ValueError('finite conditional transfer controls')
 q,a=geometry(q,C,z,Rs,Cps);s=a['s'];cf,_,_,_=q114.geometry_factors(a);cond=K*cf;relax=cond*(1/s[:,0]+1/s[:,1]);f=(s[:,0]*s[:,1]/s.sum(axis=1))*(-np.expm1(-relax*dt))
 if np.any(f<0) or np.any(f>=np.min(s,axis=1)):raise ValueError('finite equal parcel mixing')
 diff=q[:,0]*(f/s[:,0])[:,None]-q[:,1]*(f/s[:,1])[:,None];diff[:,0]=0.;cdiff=C[:,0]*(f/s[:,0])[:,None]-C[:,1]*(f/s[:,1])[:,None]
 out=q.copy();Cn=C.copy();out[:,0]-=diff;out[:,1]+=diff;Cn[:,0]-=cdiff;Cn[:,1]+=cdiff;out,b=geometry(out,Cn,z,Rs,Cps)
 Ice=constituent(out,Cn)[:,:,7];liq=out[:,:,7]
 if fall and np.any(liq[:,1]>1e-12):raise ValueError('Q107 upper liquid settling unsupported')
 # Q107 drag model is calibrated only CO2-like gas; its composition dependence
 # is NOT established. Guard explicit proxy dry R near reference (5% bound is
 # scenario guard, not empirical calibration), archive conditional fall.
 active=(Ice[:,1]>0)&fall
 if np.any(abs(b['r'][active,1]/b['d'][active,1]/p.R-1)>.05):raise ValueError('Q107 drag composition proxy outside 5% reference R')
 rate,v,kn,re=q114.drag_rate(b,1,r,active);moved=Ice[:,1]*(-np.expm1(-rate*dt));packet=np.zeros((m.n,8));packet[:,0]=moved;packet[:,5]=moved;packet[:,1:4]=moved[:,None]*b['u'][:,1];pos=moved>0;packet[pos,4]=moved[pos]*(th.phase_enthalpy(b['T'][pos,1],'ice',p)+.5*np.sum(b['u'][pos,1]**2,axis=1))
 mixed=out.copy();out[:,0]+=packet;out[:,1]-=packet;out,c=geometry(out,Cn,z,Rs,Cps)
 led=[]
 for old,new,x,y in [(q,mixed,a,b),(mixed,out,b,c)]:
  W=.5*(x['Pi']+y['Pi'])*(y['h']-x['h']);phi=.5*(x['h']+y['h'])*(y['Pi']-x['Pi']);dE=y['E']-x['E'];expected=(new[:,:,4]-old[:,:,4])+G*z[:,None]*(new[:,:,0]-old[:,:,0])+np.column_stack((-W-phi,W+phi));err=float(np.max(abs(dE-expected)))
  if err>1e-4:raise ArithmeticError('local moving interface ledger')
  led.append((W,phi,err))
 return out,Cn,dict(mixMass=f,mixPacket=diff,mixDryPacket=cdiff,fallMass=moved,fallPacket=packet,mixW=led[0][0],mixPhi=led[0][1],fallW=led[1][0],fallPhi=led[1][1],localE=max(led[0][2],led[1][2]))
