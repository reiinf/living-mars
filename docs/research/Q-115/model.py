"""Variable dry composition EOS with actual Q84 shared pressure/torque/transport
geometry and actual Q113 finite constituent donor split. Calorically perfect
proxy ONLY. Research, not IX.
"""
from pathlib import Path
import numpy as np,sys,json,importlib.util,hashlib,math,io,zipfile
P=Path(__file__).resolve().parent;D=P.parent
def load(n,f):
 s=importlib.util.spec_from_file_location(n,f);m=importlib.util.module_from_spec(s);sys.modules[n]=m;s.loader.exec_module(m);return m
q113=load('q115_q113',D/'Q-113/model.py');q109=load('q115_q109',D/'Q-109/model.py');q84=q109.q84
G,OM=q84.G,q84.OMEGA;M=q113.M;Ri=q113.Rg/M
# Explicit calorically-perfect proxy: 4.0 R for CO2 (not validated, approximate
# vibrational contribution), 3.5 R diatomic, 2.5 R monatomic. No fictitious
# other heat coefficient: zero-other only; placeholder never occupies mass.
cpi=Ri*np.array([4.,3.5,2.5,3.5,3.5,2.5])
sha=lambda b:hashlib.sha256(b).hexdigest()
def geom(C,T,u,z,Rs=Ri,Cps=cpi):
 C,T,u,z=map(lambda a:np.asarray(a,float),(C,T,u,z))
 if C.ndim!=3 or C.shape[1:]!=(2,6) or T.shape!=C.shape[:2] or u.shape!=T.shape+(3,) or z.shape!=(len(C),) or not all(np.all(np.isfinite(v)) for v in (C,T,u,z)) or np.any(C<0) or np.any(C[...,5]!=0) or np.any((T<155)|(T>310)):raise ValueError('bounded dry identified species only; other must be zero')
 s=C.sum(axis=2);Rk=C@Rs;cap=C@Cps
 if np.any(s<=0) or np.any(Rk<=0) or np.any(cap<=Rk):raise ValueError('finite positive mixture and cv')
 Pb=G*s.sum(axis=1);Pi=G*s[:,1];beta=Rk[:,0]/s[:,0]/G*np.log(Pb/Pi);h=beta*T[:,0];zi=z+h;PiInt=Rk*T;H=cap*T;K=.5*s*np.sum(u*u,axis=2);E=H+K+G*s*z[:,None]+np.column_stack((-Pi*h,Pi*h))
 return dict(s=s,Rk=Rk,cap=cap,Rmix=Rk/s,cpmix=cap/s,Pb=Pb,Pi=Pi,beta=beta,h=h,zi=zi,PiInt=PiInt,H=H,K=K,E=E)
def step(C,T,u,z,m,dt,omega=OM,Rs=Ri,Cps=cpi):
 if not np.isfinite(dt) or dt<=0 or not np.isfinite(omega) or abs(omega)>.001 or np.max(abs(np.sum(u*m.xyz[:,None,:],axis=2)))>1e-9:raise ValueError('finite dt/omega/tangent velocity')
 q=geom(C,T,u,z,Rs,Cps);s=q['s'];A=m.area;L=m.length;l,r=m.l,m.r;c,e,n=q84.basis(m);I=q84.arc(m)
 ac=float(dt*np.max(m.accumulate(L,L)/A)*np.max(np.sqrt(q['Rmix']*T*q['cpmix']/(q['cpmix']-q['Rmix']))+np.linalg.norm(u,axis=2)))
 if ac>.5 or abs(2*omega*dt)>.25:raise ValueError('acoustic/Coriolis step bound')
 # ACTUAL Q84/Q78/Q73 common geometric pressure force, scatter, arc torque.
 parts=q84.forces(q,z,m);df=parts.sum(axis=0);imp=-.5*dt*L[:,None,None]*df[:,:,None]*m.normal[:,None,:];dvec=q84.scat(m,q84.trans(imp,m.mid,m.xyz[l]),q84.trans(imp,m.mid,m.xyz[r]))/A[:,None,None]
 J0=q84.Jdensity(m,s,u,omega);pf=.5*(q['PiInt'][l]+q['PiInt'][r]);FJP=pf*I[:,None];St=-parts[1]*I[:,None];Si=-parts[2]*I[:,None]
 pd=q84.div(m,FJP);td=q84.source(m,St);iid=q84.source(m,Si);Jk=np.asarray(np.asarray(J0,np.longdouble)+dt*(pd+td+iid)/A[:,None],float)
 ue=np.sum(u*e[:,None,:],axis=2);cor=-2*omega*m.xyz[:,2,None]*s*ue
 north=np.sum((s[:,:,None]*u+dvec)*n[:,None,:],axis=2)+dt*cor
 relk=Jk-omega*m.radius**2*c[:,None]**2*s;kicked=relk[:,:,None]/(m.radius*c[:,None,None])*e[:,None,:]+north[:,:,None]*n[:,None,:];uk=kicked/s[:,:,None]
 ul=q84.trans(uk[l],m.xyz[l],m.mid);ur=q84.trans(uk[r],m.xyz[r],m.mid);uf=.5*np.sum((ul+ur)*m.normal[:,None,:],axis=2);don=np.where(uf>=0,l[:,None],r[:,None]);j=np.arange(2)[None,:]
 F=L[:,None]*uf*s[don,j];vel=np.where((uf>=0)[:,:,None],ul,ur);FM=F[:,:,None]*vel;FE=L[:,None]*uf*(q['E'][don,j]+pf)
 FJA=F*(m.radius*np.cross(m.mid[:,None,:],vel)[:,:,2]+omega*m.radius**2*(1-m.mid[:,2,None]**2))
 gross=m.accumulate(np.maximum(F,0),np.maximum(-F,0));fraction=float(np.max(dt*gross/(A[:,None]*s)))
 if fraction>.2:raise ValueError('aggregate donor bound')
 expected=s+dt*q84.scat(m,-F,F)/A[:,None]
 # Actual Q113 donor fractions shared across the SAME single mass face.
 Cn,Q,dsp=q113.split_once(C,s,F,dt,m,expected);Cn=np.asarray(Cn,float);sn=Cn.sum(axis=-1)
 if np.any(sn<=0) or np.max(abs(sn-expected)/expected)>1e-12:raise ValueError('constituent mismatch')
 adv=dt*q84.scat(m,q84.trans(-FM,m.mid,m.xyz[l]),q84.trans(FM,m.mid,m.xyz[r]))/A[:,None,None]
 ad=q84.div(m,FJA);Jn=np.asarray(np.asarray(Jk,np.longdouble)+dt*ad/A[:,None],float);reln=Jn-omega*m.radius**2*c[:,None]**2*sn;north=np.sum((kicked+adv)*n[:,None,:],axis=2);mom=reln[:,:,None]/(m.radius*c[:,None,None])*e[:,None,:]+north[:,:,None]*n[:,None,:];un=mom/sn[:,:,None];K=.5*sn*np.sum(un*un,axis=2)
 Eprov=q['E']+dt*q84.scat(m,-FE,FE)/A[:,None];Pn=G*sn[:,1];Pmid=.5*(q['Pi']+Pn);Rkn=Cn@Rs;capn=Cn@Cps;beta=Rkn[:,0]/sn[:,0]/G*np.log(G*sn.sum(axis=1)/Pn)
 den=capn[:,0]+(Pmid-Pn)*beta
 if np.any(den<=0):raise ValueError('singular work adjustment')
 low=(Eprov[:,0]-K[:,0]-G*z*sn[:,0]+Pmid*q['h'])/den;h=beta*low;W=Pmid*(h-q['h']);up=(Eprov[:,1]+W-K[:,1]-G*z*sn[:,1]-Pn*h)/capn[:,1];Tn=np.column_stack((low,up));new=geom(Cn,Tn,un,z,Rs,Cps)
 em=q['E']+dt*q84.scatter_ind(m,FE)/A[:,None]+np.column_stack((-W,W));ms=s+dt*q84.scatter_ind(m,F)/A[:,None]
 jj=np.asarray(J0,np.longdouble)+dt*(np.asarray(q84.scatter_ind(m,FJP+FJA),np.longdouble)+td+iid)/A[:,None];actual=q84.Jdensity(m,sn,un,omega);relJ=float(np.max(abs(actual-jj)/(sn*m.radius*np.sqrt(new['Rmix']*Tn*new['cpmix']/(new['cpmix']-new['Rmix'])))))
 torque=np.stack((dt*np.sum(St,axis=0,dtype=np.longdouble),dt*np.sum(Si,axis=0,dtype=np.longdouble)))
 return Cn,Tn,un,dict(work=W,F=F,Fi=np.asarray(Q,float),FE=FE,FJP=FJP,FJA=FJA,St=St,Si=Si,local_mass=float(np.max(abs(sn-ms))),local_E=float(np.max(abs(new['E']-em))),local_J=relJ,donor=fraction,acoustic=ac,torque=torque,speciesDiag=dsp)
def archive(name,fields):
 f=P/name
 with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
  for k,v in sorted(fields.items()):
   v=np.asarray(v);assert np.all(np.isfinite(v));b=io.BytesIO();np.save(b,v,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
 assert f.stat().st_size<800000
 return dict(name=name,bytes=f.stat().st_size,sha256=sha(f.read_bytes()))
def run(index,mode,seconds=600.,dt=100.,co2Factor=4.):
 r,X,z,s,T,u,Ts,Td,zi=q109.setup(index,5000.);m=q109.m;A=m.area
 C=s[:,:,None]*X['massFraction'];Rconst=r['Rd'];cpconst=735.
 if mode in ('hetero-fixedT','hetero-balancedRT','equal-gas-moving'):C=np.asarray(q113.perturb(C,m),float)
 if mode=='hetero-balancedRT':
  # Alternative matched mathematical rest if Rmix*T exactly unchanged. This
  # alters opening thermal energy, so not an equal-energy physical prediction.
  T*=Rconst/(C@Ri/C.sum(-1))
 if mode=='equal-gas-moving':
  u=np.stack((q113.velocity(m,8.5),q113.velocity(m,-5.1)),axis=1)
  Rs=np.full(6,Rconst);Cps=np.full(6,cpconst)
 else:
  if not 3.5<=co2Factor<=4.5:raise ValueError("conditional caloric proxy range")
  Rs,Cps=Ri,cpi.copy();Cps[0]=Ri[0]*co2Factor
 if mode not in ('uniform','hetero-fixedT','hetero-balancedRT','equal-gas-moving'):raise ValueError('mode')
 q0=geom(C,T,u,z,Rs,Cps);C0=C.copy();T0=T.copy();u0=u.copy();q=q0;tr=[];torque=np.zeros((2,2),np.longdouble);work=np.zeros(m.n);F=[];Fi=[];FE=[];dtlist=[];slist=[];eall=[];jall=[];mres=0.
 species0=q113.stock(C,m);E0=A@q0['E'];J0=np.sum(A[:,None]*q84.Jdensity(m,q0['s'],u,OM),axis=0,dtype=np.longdouble);escale=max(1.,abs(float(sum(E0))));jscale=float(np.sum(A@q0['s']))*m.radius*300.
 t=0.;peak=0.;maxerrs=np.zeros(6)
 while t<seconds:
  h=min(dt,seconds-t);C,T,u,d=step(C,T,u,z,m,h,Rs=Rs,Cps=Cps);t+=h;q=geom(C,T,u,z,Rs,Cps);torque+=d['torque'];work+=d['work'];F.append(d['F']);Fi.append(d['Fi']);FE.append(d['FE']);dtlist.append(h);slist.append(q['s']);eall.append(q['E']);jall.append(q84.Jdensity(m,q['s'],u,OM))
  E=A@q['E'];J=np.sum(A[:,None]*q84.Jdensity(m,q['s'],u,OM),axis=0,dtype=np.longdouble);W=A@work;species=q113.stock(C,m);rel=float(np.max(abs(species-species0)/np.maximum(1,species0)))
  eps=[rel,abs(sum(E-E0))/escale,np.max(abs(E-E0-np.array([-W,W])))/escale,float(np.max(abs(J-J0-torque.sum(axis=0)))/jscale),d['local_J'],d['speciesDiag']['faceErr']];maxerrs=np.maximum(maxerrs,eps)
  peak=max(peak,float(np.max(np.linalg.norm(u,axis=2))))
  tr.append(dict(t=t,windRMS=[float(np.sqrt(A@np.sum(u[:,j]**2,axis=1)/A.sum())) for j in range(2)],Tmin=float(T.min()),Tmax=float(T.max()),Rmix=[float(q['Rmix'].min()),float(q['Rmix'].max())],donor=d['donor']))
 assert max(maxerrs)<1e-10
 parity=None
 if mode=='equal-gas-moving':
  # Exact limiting equations with identical R/cp for all species. Compare actual
  # Q84 native entry and our variable-mixture extension, no correction to either.
  for mod in (q84,q84.b,q84.b.b):mod.R=Rconst;mod.CP=cpconst
  ref,_,end=q84.run(m,z,q0['s'],T0,u0,seconds,dt)
  sn=q['s'];ours=q84.state(sn,T,u)
  parity=dict(sigma=float(np.max(abs(ours[:,:2]-end[:,:2]))),T=float(np.max(abs(ours[:,2:4]-end[:,2:4]))),u=float(np.max(abs(ours[:,4:]-end[:,4:]))))
  assert max(parity.values())<1e-8
 # Canonical stock separately check exact species; no new other.
 kg=np.array([q113.snap[index]['drySpecies'][k]['kgM2'] for k in q113.species]);canon=float(np.max(abs(species0.sum(0)-kg*A.sum())/np.maximum(1,kg*A.sum())))
 assert canon<1e-12 and np.all(C[...,5]==0)
 re=dict(index=index,age=r['age'],mode=mode,seconds=seconds,dt=dt,co2Factor=co2Factor,Ri=Rs.tolist(),cpi=Cps.tolist(),canonicalStockResidual=canon,
   initialRmixRange=[float(q0['Rmix'].min()),float(q0['Rmix'].max())],initialCpMixRange=[float(q0['cpmix'].min()),float(q0['cpmix'].max())],initialEnergyJ=float(sum(E0)),initialWindRMS=[float(np.sqrt(A@np.sum(u0[:,j]**2,axis=1)/A.sum())) for j in range(2)],initialForceMax=float(np.max(abs(q84.forces(q0,z,m).sum(0)))),finalWindRMS=tr[-1]['windRMS'],peakWind=peak,initialTemperatureKRange=[float(T0.min()),float(T0.max())],finalTemperatureKRange=[float(T.min()),float(T.max())],speciesFinalResidual=rel,torque=np.asarray(torque,float).tolist(),maxResidual=maxerrs.tolist(),parity=parity,history=tr)
 ar=dict(C0=C0,C=C,T0=T0,T=T,u0=u0,u=u,z=z,area=A,xyz=m.xyz,edges=np.column_stack((m.l,m.r)),F=np.array(F),Fi=np.array(Fi),FE=np.array(FE),dt=np.array(dtlist),sigmaSteps=np.array(slist),energySteps=np.array(eall),JSteps=np.array(jall),work=work)
 return re,ar
def main():
 configs=[(0,'uniform',600.,100.),(8,'uniform',600.,100.),(8,'hetero-fixedT',600.,100.),(8,'hetero-balancedRT',600.,100.),(8,'equal-gas-moving',600.,100.),(8,'hetero-fixedT',600.,50.),(6,'hetero-fixedT',217.,71.),(8,'hetero-fixedT',600.,100.,3.5),(8,'hetero-fixedT',600.,100.,4.5)]
 rows=[]
 for j,c in enumerate(configs):
  r,X=run(*c);flows={k:X.pop(k) for k in ('F','Fi','FE','dt')};steps={k:X.pop(k) for k in ('sigmaSteps','energySteps','JSteps')};r['archive']=archive(f'case-{j}.npz',X);r['fluxArchive']=archive(f'case-{j}-flux.npz',flows);r['stageArchive']=archive(f'case-{j}-stage.npz',steps);rows.append(r);print(j,r['mode'],r['initialRmixRange'],r['finalWindRMS'],r['parity'],flush=True)
 f=(D/'Q-103/results.json',D/'Q-103/input-0.npz',D/'Q-103/input-8.npz',D/'Q-103/input-6.npz',D/'Q-109/model.py',D/'Q-113/model.py',D/'Q-84/experiment.py',D/'Q-78/experiment.py',D/'Q-73/experiment.py')
 (P/'results.json').write_text(json.dumps(dict(scope='Q84 common geometry extended variable dry composition, constant cp_i proxy, no IX',inputs={str(x.relative_to(D)):sha(x.read_bytes()) for x in f},modelSha=sha(Path(__file__).read_bytes()),cases=rows),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
