from pathlib import Path
import importlib.util,sys,numpy as np,json,hashlib
P=Path(__file__).resolve().parent;ROOT=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
b=load('q90_q84',ROOT/'Q-84/experiment.py');G,R,CP,RADIUS,OMEGA=b.G,b.R,b.CP,b.RADIUS,b.OMEGA
geom,state,basis,Jdensity=b.geom,b.state,b.basis,b.Jdensity

def make_reference(m,z,s,T,u,omega):
 if np.any(~np.isfinite(z)) or np.any(z!=z[0]):raise ValueError('flat constant datum only')
 q=geom(s,T,u,z);c,e,n=basis(m);U=np.sum(u*e[:,None,:],axis=2)/c[:,None];U0=float(U.mean());Pi=float(q['Pi'].mean());Tl,Tu=T[0];wr=U0/m.radius;psi=-.5*(wr*wr+2*omega*wr)*m.radius**2*c*c;Z=float(np.mean(q['zi']+psi/G))
 if np.max(abs(U-U0))>1e-10 or np.max(abs(np.sum(u*n[:,None,:],axis=2)))>1e-10 or np.max(abs(T-T[0]))>1e-10 or np.max(abs(q['Pi']-Pi))>1e-8 or np.max(abs(q['zi']+psi/G-Z))>1e-8:raise ValueError('not analytic flat solid-body reference')
 nodes,weights=np.polynomial.legendre.leggauss(32)
 def integrand(mu):
  c2=1-mu*mu;psi=-.5*(wr*wr+2*omega*wr)*m.radius**2*c2;h=Z-psi/G-z[0];Pb=Pi*np.exp(G*h/(R*Tl));s=np.stack(((Pb-Pi)/G,np.full_like(Pb,Pi/G)),axis=-1);TT=np.array([Tl,Tu]);PP=R*s*TT;E=CP*s*TT+.5*s*U0*U0*c2[...,None]+G*z[0]*s+np.stack((-Pi*h,Pi*h),axis=-1)
  F=U0*m.radius*s;FE=U0*m.radius*(E+PP);FJA=U0*m.radius*s*(m.radius*(U0+omega*m.radius)*c2[...,None]);FJP=m.radius*m.radius*PP
  return np.stack((F,FE,FJA,FJP),axis=-1)
 def primitive(y):
  mu=.5*y[:,None]*(nodes+1);f=integrand(mu);return .5*y[:,None,None]*np.einsum('nkij,k->nij',f,weights)
 tau=np.cross(m.mid,m.normal);h=.5*m.length/m.radius;lo=(m.mid*np.cos(h)[:,None]-tau*np.sin(h)[:,None])[:,2];hi=(m.mid*np.cos(h)[:,None]+tau*np.sin(h)[:,None])[:,2]
 exact=primitive(hi)-primitive(lo);# independent direct edge integral (not anchored primitive)
 x,w=np.polynomial.legendre.leggauss(48);mu=.5*(hi-lo)[:,None]*(x+1)+lo[:,None];direct=.5*(hi-lo)[:,None,None]*np.einsum('nkij,k->nij',integrand(mu),w);primerr=float(np.max(abs(exact-direct))/max(1.,np.max(abs(direct))))
 closure=float(np.max(abs(b.div(m,np.asarray(exact,np.longdouble))))/max(1.,np.max(abs(exact))));assert primerr<1e-12 and closure<1e-12
 return dict(s=s.copy(),T=T.copy(),u=u.copy(),z=z.copy(),omega=omega,U=U0,exact=exact,cache={},primitiveRelative=primerr,closureRelative=closure)

def rawref(ref,m,dt):
 if dt not in ref['cache']:
  s,T,u,d=b.step(ref['s'],ref['T'],ref['u'],ref['z'],m,dt,ref['omega']);_,_,n=basis(m);north_delta=np.sum((s[:,:,None]*u-ref['s'][:,:,None]*ref['u'])*n[:,None,:],axis=2);ref['cache'][dt]=(d,north_delta)
 return ref['cache'][dt]

def step(s,T,u,z,m,dt,ref):
 if not np.isfinite(dt) or dt<=0 or np.any(z!=ref['z']):raise ValueError('finite timestep and same flat reference datum')
 omega=ref['omega'];A=m.area;c,e,n=basis(m);q=geom(s,T,u,z);sa,Ta,ua,d=b.step(s,T,u,z,m,dt,omega);dr,nref=rawref(ref,m,dt)
 # Shared conservative deviation fluxes. No reference mass/energy/J reset.
 ex=ref['exact'];F=d['F']-dr['F']+ex[:,:,0];FE=d['FE']-dr['FE']+ex[:,:,1];FJA=d['FJA']-dr['FJA']+ex[:,:,2];FJP=d['FJP']-dr['FJP']+ex[:,:,3]
 Si=d['Si']-dr['Si'];St=d['St'];assert np.count_nonzero(St)==0 and np.all(Si.sum(axis=1)==0)
 gross=m.accumulate(np.maximum(F,0),np.maximum(-F,0));donor=float(np.max(dt*gross/(A[:,None]*s)))
 if donor>.2:raise ValueError('corrected aggregate finite donor')
 sn=s+dt*b.scat(m,-F,F)/A[:,None]
 if np.any(sn<=0):raise ValueError('corrected positive mass')
 J0=Jdensity(m,s,u,omega);jinc=b.div(m,FJP)+b.div(m,FJA)+b.source(m,Si);Jn=np.asarray(np.asarray(J0,np.longdouble)+dt*jinc/A[:,None],float)
 # Subtract only discrete north reference trend: continuum equilibrium north
 # tendency zero; this is a fixed deviation residual, not imposing reference wind.
 north=np.sum(sa[:,:,None]*ua*n[:,None,:],axis=2)-nref;rel=Jn-omega*m.radius**2*c[:,None]**2*sn;mom=rel[:,:,None]/(m.radius*c[:,None,None])*e[:,None,:]+north[:,:,None]*n[:,None,:];un=mom/sn[:,:,None];K=.5*sn*np.sum(un*un,axis=2)
 Eprov=q['E']+dt*b.scat(m,-FE,FE)/A[:,None];Pn=G*sn[:,1];Pmid=.5*(q['Pi']+Pn);beta=R/G*np.log(G*sn.sum(axis=1)/Pn);den=CP*sn[:,0]+(Pmid-Pn)*beta
 if np.any(den<=0):raise ValueError('singular work adjustment')
 low=(Eprov[:,0]-K[:,0]-G*z*sn[:,0]+Pmid*q['h'])/den;h=beta*low;W=Pmid*(h-q['h']);up=(Eprov[:,1]+W-K[:,1]-G*z*sn[:,1]-Pn*h)/(CP*sn[:,1]);Tn=np.column_stack((low,up));new=geom(sn,Tn,un,z)
 em=q['E']+dt*scatter(m,FE)/A[:,None]+np.column_stack((-W,W));ms=s+dt*scatter(m,F)/A[:,None];jj=np.asarray(J0,np.longdouble)+dt*(scatter(m,FJP+FJA)+b.source(m,Si))/A[:,None];actual=Jdensity(m,sn,un,omega);char=sn*m.radius*np.sqrt(R*Tn*CP/(CP-R))
 torque=dt*np.sum(Si,axis=0,dtype=np.longdouble);active=m.accumulate((dt*abs(F)/(A[m.l,None]*s[m.l])>1e-10).astype(float),(dt*abs(F)/(A[m.r,None]*s[m.r])>1e-10).astype(float))
 return sn,Tn,un,dict(work=W,F=F,FE=FE,FJA=FJA,FJP=FJP,Si=Si,local_mass=float(np.max(abs(sn-ms))),local_E=float(np.max(abs(new['E']-em))),local_J=float(np.max(abs(actual-jj)/char)),donor=donor,torque=torque,multi=int(np.sum(np.max(active,axis=1)>=2)),northResidual=float(np.max(abs(nref)/(ref['s']*dt))),refRawMassDiv=float(np.max(abs(scatter(m,dr['F'])/A[:,None]))),refExactMassDiv=float(np.max(abs(scatter(m,ex[:,:,0])/A[:,None]))))

def scatter(m,F):
 a=np.zeros((m.n,)+F.shape[1:],dtype=np.longdouble);np.add.at(a,m.l,-F);np.add.at(a,m.r,F);return a

def run(m,z,s,T,u,seconds,dt,ref):
 if not np.isfinite(seconds+dt) or seconds<0 or dt<=0:raise ValueError('finite time')
 omega=ref['omega'];s=s.copy();T=T.copy();u=u.copy();A=m.area;q=geom(s,T,u,z);M=A@s;E=A@q['E'];J0=np.sum(A[:,None]*Jdensity(m,s,u,omega),axis=0,dtype=np.longdouble);J1=J0.copy();Jscale=float(sum(M))*m.radius*np.sqrt(R*280*CP/(CP-R));Wsum=0.;torque=np.zeros(2,np.longdouble);maxr=np.zeros(8);t=0.;old=state(s,T,u);u0=u.copy();multi=0;nr=0.;md=0.;ed=0.;maxdrift=0.
 while t<seconds:
  h=min(dt,seconds-t);s,T,u,d=step(s,T,u,z,m,h,ref);t+=h;q=geom(s,T,u,z);Wsum+=float(A@d['work']);torque+=d['torque'];Me=A@s;Ee=A@q['E'];J1=np.sum(A[:,None]*Jdensity(m,s,u,omega),axis=0,dtype=np.longdouble);maxdrift=max(maxdrift,float(np.max(np.linalg.norm(u-u0,axis=2))));nr=max(nr,d['northResidual']);md=max(md,d['refRawMassDiv']);ed=max(ed,d['refExactMassDiv']);multi=max(multi,d['multi'])
  rr=[np.max(abs(Me-M)/M),abs(sum(Ee-E))/abs(sum(E)),np.max(abs(Ee-E-np.array([-Wsum,Wsum])))/abs(sum(E)),d['local_mass'],d['local_E'],d['local_J'],float(np.max(abs(J1-J0-torque))/Jscale),d['donor']];maxr=np.maximum(maxr,rr)
 rms=lambda v:[float(np.sqrt(A@np.sum(v[:,j]**2,axis=1)/A.sum())) for j in range(2)]
 out=dict(cells=m.n,seconds=seconds,dt=dt,omega=omega,referenceU=ref['U'],initialWindRms=rms(u0),finalWindRms=rms(u),finalDriftRms=rms(u-u0),maxDrift=maxdrift,finalReferenceDifferenceRms=rms(u-ref['u']),mass0=M.tolist(),energy0=E.tolist(),initialJ=np.asarray(J0,float).tolist(),angularChange=np.asarray(J1-J0,float).tolist(),interfaceTorque=np.asarray(torque,float).tolist(),angularScale=Jscale,workJ=Wsum,meaningfulMultiEdgeCells=multi,referenceNorthResidualMax=nr,referenceRawMassDiv=md,referenceExactMassDiv=ed,primitiveRelative=ref['primitiveRelative'],primitiveClosureRelative=ref['closureRelative'],residuals=dict(zip(('mass','energy','layer_energy','local_mass','local_energy','local_J','layer_J','corrected_donor'),maxr.tolist())))
 return out,old,state(s,T,u)

def main():
 results={};spatial={320:{},1280:{}};cfg=[('plus20_sol',2,20.,20.,0.,88775,100,OMEGA),('minus20_sol',2,-20.,-20.,0.,88775,100,OMEGA),('heldout_plus7',3,7.3,7.3,0.,3600,50,OMEGA),('heldout_minus7',3,-7.3,-7.3,0.,3600,50,OMEGA),('zero_reference',2,0.,0.,0.,3600,100,OMEGA),('nonrotating12',2,12.,12.,0.,3600,100,0.),('pulse100',2,20.,20.,.006,7200,100,OMEGA),('pulse50',2,20.,20.,.006,7200,50,OMEGA),('pulse25',2,20.,20.,.006,7200,25,OMEGA),('wrong_reference',2,-10.,20.,.002,1800,50,OMEGA)]
 for name,lv,U,Uref,eps,sec,dt,omega in cfg:
  m,z,s,T,u=b.setup(lv,False,U,eps,omega=omega);_,zr,sr,Tr,ur=b.setup(lv,False,Uref,0.,omega=omega);ref=make_reference(m,zr,sr,Tr,ur,omega);r,a,f=run(m,z,s,T,u,sec,dt,ref);r.update(actualU=U,pulse=eps);results[name]=r;spatial[m.n][name+'_initial']=a;spatial[m.n][name+'_final']=f;print(name,r['maxDrift'],r['residuals'],flush=True)
  assert max(r['residuals'][k] for k in ('mass','energy','layer_energy','layer_J'))<1e-12
  if eps==0:assert r['maxDrift']<1e-7,name
  else:assert r['maxDrift']>1e-4 and r['meaningfulMultiEdgeCells']>0,name
 # Same Q84 actual selected flat baseline at matched 3600s and preserved initial state.
 baselines={}
 for U in (20.,-20.,7.3,-7.3):
  lv=2 if abs(U)==20 else 3;dt=100 if lv==2 else 50;m,z,s,T,u=b.setup(lv,False,U);r,_,_=b.run(m,z,s,T,u,3600,dt);baselines[str(U)]=dict(maxDrift=r['maxDrift'],finalDriftRms=r['finalDriftRms'])
 # Guards: nonflat reference, invalid time, wrong equilibrium shape, donor positivity through actual Q84 + corrected step.
 m,z,s,T,u=b.setup(2,False,20.);ref=make_reference(m,z,s,T,u,OMEGA);guards=0
 for f in [lambda:make_reference(m,z+100*m.xyz[:,0],s,T,u,OMEGA),lambda:make_reference(m,z,s,T,u+1.,OMEGA),lambda:step(s,T,u,z,m,0.,ref),lambda:step(s,T,u,z,m,1e9,ref)]:
  try:f()
  except ValueError:guards+=1
  else:raise AssertionError('guard failed')
 def diff(a,bx):
  x,y=spatial[320][a+'_final'],spatial[320][bx+'_final'];return dict(mass=float(np.max(abs(x[:,:2]-y[:,:2]))),T=float(np.max(abs(x[:,2:4]-y[:,2:4]))),u=float(np.max(abs(x[:,4:]-y[:,4:]))))
 archives={};sha=lambda f:hashlib.sha256(Path(f).read_bytes()).hexdigest()
 for n,fields in spatial.items():
  f=P/f'spatial-{n}.npz';np.savez_compressed(f,**fields);archives[str(n)]=dict(file=f.name,sha=sha(f),bytes=f.stat().st_size,keys=len(fields));assert f.stat().st_size<800000
 out=dict(cases=results,Q84_baselines=baselines,refine100_50=diff('pulse100','pulse50'),refine50_25=diff('pulse50','pulse25'),guards=guards,archives=archives,spatial_fields='s0,s1,T0,T1,u0xyz,u1xyz',source_sha={str(f.relative_to(ROOT)):sha(f) for f in (ROOT/'Q-84/experiment.py',ROOT/'Q-84/results.json',ROOT/'Q-78/experiment.py',ROOT/'Q-73/experiment.py',ROOT/'Q-59/terrain-320.npz',ROOT/'Q-59/terrain-1280.npz',Path(__file__))})
 (P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
