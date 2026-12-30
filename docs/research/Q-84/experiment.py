from pathlib import Path
import importlib.util,sys,numpy as np,json,hashlib
P=Path(__file__).resolve().parent;ROOT=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
b=load('q84_q78',ROOT/'Q-78/experiment.py');G,R,CP,RADIUS=b.G,b.R,b.CP,b.RADIUS;OMEGA=7.088e-5
geom,forces,trans,scat,scatter_ind,state,basis,arc,div,source=b.geom,b.forces,b.trans,b.scat,b.scatter_ind,b.state,b.basis,b.arc,b.div,b.source

def Jdensity(m,s,u,omega):
 c,_,_=basis(m);return b.jdens(m,s[:,:,None]*u)+omega*m.radius**2*c[:,None]**2*s

def step(s,T,u,z,m,dt,omega=OMEGA,*,work=True):
 if not np.isfinite(dt) or dt<=0 or not np.isfinite(omega) or abs(omega)>.001 or np.max(abs(np.sum(u*m.xyz[:,None,:],axis=2)))>1e-9:raise ValueError('finite dt/omega/tangent velocity')
 q=geom(s,T,u,z);A=m.area;L=m.length;l,r=m.l,m.r;c,e,n=basis(m);I=arc(m)
 acoustic=float(dt*np.max(m.accumulate(L,L)/A)*np.max(np.sqrt(R*T*CP/(CP-R))+np.linalg.norm(u,axis=2)))
 if acoustic>.5 or abs(2*omega*dt)>.25:raise ValueError('acoustic/Coriolis step bound')
 parts=forces(q,z,m);df=parts.sum(axis=0);imp=-.5*dt*L[:,None,None]*df[:,:,None]*m.normal[:,None,:];dvec=scat(m,trans(imp,m.mid,m.xyz[l]),trans(imp,m.mid,m.xyz[r]))/A[:,None,None]
 J0=Jdensity(m,s,u,omega);pf=.5*(q['PiInt'][l]+q['PiInt'][r]);FJP=pf*I[:,None];St=-parts[1]*I[:,None];Si=-parts[2]*I[:,None]
 pd=div(m,FJP);td=source(m,St);iid=source(m,Si);Jk=np.asarray(np.asarray(J0,np.longdouble)+dt*(pd+td+iid)/A[:,None],float)
 # Ω≠0: zonal Coriolis implicit in advected absolute J; actual meridional
 # traditional Coriolis only. Covariant vector advection retains metric term.
 ue=np.sum(u*e[:,None,:],axis=2);cor=-2*omega*m.xyz[:,2,None]*s*ue
 north=np.sum((s[:,:,None]*u+dvec)*n[:,None,:],axis=2)+dt*cor
 relk=Jk-omega*m.radius**2*c[:,None]**2*s;kicked=relk[:,:,None]/(m.radius*c[:,None,None])*e[:,None,:]+north[:,:,None]*n[:,None,:];uk=kicked/s[:,:,None]
 ul=trans(uk[l],m.xyz[l],m.mid);ur=trans(uk[r],m.xyz[r],m.mid);uf=.5*np.sum((ul+ur)*m.normal[:,None,:],axis=2);don=np.where(uf>=0,l[:,None],r[:,None]);j=np.arange(2)[None,:]
 F=L[:,None]*uf*s[don,j];vel=np.where((uf>=0)[:,:,None],ul,ur);FM=F[:,:,None]*vel;FE=L[:,None]*uf*(q['E'][don,j]+pf)
 # Common absolute axial flux, including planetary base at shared face.
 FJA=F*(m.radius*np.cross(m.mid[:,None,:],vel)[:,:,2]+omega*m.radius**2*(1-m.mid[:,2,None]**2))
 gross=m.accumulate(np.maximum(F,0),np.maximum(-F,0));fraction=float(np.max(dt*gross/(A[:,None]*s)))
 if fraction>.2:raise ValueError('aggregate donor bound')
 sn=s+dt*scat(m,-F,F)/A[:,None];adv=dt*scat(m,trans(-FM,m.mid,m.xyz[l]),trans(FM,m.mid,m.xyz[r]))/A[:,None,None]
 if np.any(sn<=0):raise ValueError('negative layer mass')
 ad=div(m,FJA);Jn=np.asarray(np.asarray(Jk,np.longdouble)+dt*ad/A[:,None],float);reln=Jn-omega*m.radius**2*c[:,None]**2*sn;north=np.sum((kicked+adv)*n[:,None,:],axis=2);mom=reln[:,:,None]/(m.radius*c[:,None,None])*e[:,None,:]+north[:,:,None]*n[:,None,:];un=mom/sn[:,:,None];K=.5*sn*np.sum(un*un,axis=2)
 # Rotating-frame E uses effective areoid gz (centrifugal absorbed); no
 # explicit extra centrifugal force or energy. Same Q78 moving work solve.
 Eprov=q['E']+dt*scat(m,-FE,FE)/A[:,None];Pn=G*sn[:,1];Pmid=.5*(q['Pi']+Pn) if work else np.zeros(len(s));beta=R/G*np.log(G*sn.sum(axis=1)/Pn);den=CP*sn[:,0]+(Pmid-Pn)*beta
 if np.any(den<=0):raise ValueError('singular work adjustment')
 low=(Eprov[:,0]-K[:,0]-G*z*sn[:,0]+Pmid*q['h'])/den;h=beta*low;W=Pmid*(h-q['h']);up=(Eprov[:,1]+W-K[:,1]-G*z*sn[:,1]-Pn*h)/(CP*sn[:,1]);Tn=np.column_stack((low,up));new=geom(sn,Tn,un,z)
 em=q['E']+dt*scatter_ind(m,FE)/A[:,None]+np.column_stack((-W,W));ms=s+dt*scatter_ind(m,F)/A[:,None]
 jj=np.asarray(J0,np.longdouble)+dt*(np.asarray(scatter_ind(m,FJP+FJA),np.longdouble)+td+iid)/A[:,None];actual=Jdensity(m,sn,un,omega);relJ=float(np.max(abs(actual-jj)/(sn*m.radius*np.sqrt(R*Tn*CP/(CP-R)))))
 torque=np.stack((dt*np.sum(St,axis=0,dtype=np.longdouble),dt*np.sum(Si,axis=0,dtype=np.longdouble)));rnd=np.stack((dt*np.sum(pd,axis=0,dtype=np.longdouble),dt*np.sum(ad,axis=0,dtype=np.longdouble)))
 active=m.accumulate((dt*abs(F)/(A[l,None]*s[l])>1e-10).astype(float),(dt*abs(F)/(A[r,None]*s[r])>1e-10).astype(float))
 return sn,Tn,un,dict(work=W,F=F,FE=FE,FJP=FJP,FJA=FJA,St=St,Si=Si,local_mass=float(np.max(abs(sn-ms))),local_E=float(np.max(abs(new['E']-em))),local_J=relJ,donor=fraction,acoustic=acoustic,torque=torque,flux_roundoff=rnd,multiple=int(np.sum(np.max(active,axis=1)>=2)))

def setup(level=2,terrain=True,Ueq=0.,eps=0.,layer=0,omega=OMEGA):
 if not np.isfinite(Ueq+eps+omega) or abs(Ueq)>100 or abs(eps)>=.2 or layer not in (0,1):raise ValueError('bounded setup')
 m,z,s,T,u=b.setup(level);M=float(sum(m.area@s));z=z.copy() if terrain else np.zeros(m.n);c,e,n=basis(m)
 wr=Ueq/m.radius;psi=-.5*(wr*wr+2*omega*wr)*m.radius**2*c*c;zi=float(max(z+psi/G)+10000.)-psi/G;fac=np.exp((zi-z)*G/(R*T[:,0]));Pi=G*M/(m.area@fac);s=np.column_stack((Pi*(fac-1)/G,np.full(m.n,Pi/G)));u=np.broadcast_to((Ueq*c)[:,None,None]*e[:,None,:],(m.n,2,3)).copy()
 if eps:
  f=m.xyz[:,0]+.4*m.xyz[:,1]*m.xyz[:,2];Mlayer=m.area@s[:,layer];s[:,layer]*=1+eps*f;s[:,layer]*=Mlayer/(m.area@s[:,layer])
 return m,z,s,T,u

def run(m,z,s,T,u,seconds,dt,omega=OMEGA,work=True):
 if not np.isfinite(seconds+dt) or seconds<0 or dt<=0:raise ValueError('finite time')
 s=s.copy();T=T.copy();u=u.copy();A=m.area;q=geom(s,T,u,z);M=A@s;E=A@q['E'];J0=np.sum(A[:,None]*Jdensity(m,s,u,omega),axis=0,dtype=np.longdouble);J1=J0.copy();scaleJ=float(sum(M))*m.radius*np.sqrt(R*280*CP/(CP-R));Wsum=0.;torque=np.zeros((2,2),np.longdouble);rnd=np.zeros((2,2),np.longdouble);maxr=np.zeros(9);peak=0.;multi=0;t=0;zi0=q['zi'];Pi0=q['Pi'];init=state(s,T,u);u0=u.copy();maxdrift=0.
 while t<seconds:
  h=min(dt,seconds-t);s,T,u,d=step(s,T,u,z,m,h,omega,work=work);t+=h;q=geom(s,T,u,z);Wsum+=float(A@d['work']);torque+=d['torque'];rnd+=d['flux_roundoff'];Me=A@s;Ee=A@q['E'];peak=max(peak,float(np.max(np.linalg.norm(u,axis=2))));maxdrift=max(maxdrift,float(np.max(np.linalg.norm(u-u0,axis=2))));multi=max(multi,d['multiple']);J1=np.sum(A[:,None]*Jdensity(m,s,u,omega),axis=0,dtype=np.longdouble);Jerr=float(np.max(abs(J1-J0-torque.sum(axis=0)))/scaleJ)
  inertial=float(abs(np.longdouble(sum(Ee-E))+omega*(sum(J1-J0)-sum(torque[0])))/max(1.,abs(np.longdouble(sum(E))+omega*sum(J0))))
  rr=[np.max(abs(Me-M)/M),abs(sum(Ee-E))/abs(sum(E)),np.max(abs(Ee-E-np.array([-Wsum,Wsum])))/abs(sum(E)),d['local_mass'],d['local_E'],d['local_J'],Jerr,d['donor'],inertial];maxr=np.maximum(maxr,rr)
 rms=lambda v:[float(np.sqrt(A@np.sum(v[:,j]**2,axis=1)/A.sum())) for j in range(2)]
 out=dict(cells=m.n,seconds=seconds,dt=dt,omega=omega,initialMass=M.tolist(),initialEnergy=E.tolist(),initialJ=np.asarray(J0,float).tolist(),initialInertialEnergy=float(np.longdouble(sum(E))+omega*sum(J0)),initialWindRms=rms(u0),finalWindRms=rms(u),finalDriftRms=rms(u-u0),maxDrift=maxdrift,peakWind=peak,initialInterfaceRange=[float(min(zi0)),float(max(zi0))],initialPressureRange=[float(min(Pi0)),float(max(Pi0))],interfaceShiftRange=[float(min(q['zi']-zi0)),float(max(q['zi']-zi0))],maxMultiEdgeActiveCells=multi,workJ=Wsum,angularChange=np.asarray(J1-J0,float).tolist(),terrainTorque=np.asarray(torque[0],float).tolist(),interfaceTorque=np.asarray(torque[1],float).tolist(),commonFluxRoundoff=np.asarray(rnd,float).tolist(),angularScale=scaleJ,inertialTerrainWork=float(omega*sum(torque[0])),residuals=dict(zip(('mass','energy','layer_energy','local_mass','local_energy','local_J_characteristic','layer_J','donor','inertial_energy_minus_terrain_work'),maxr.tolist())))
 return out,init,state(s,T,u)

def main():
 results={};spatial={320:{},1280:{}};cfg=[('flat_rest',2,False,0.,0.,88775,100),('MOLA_rest',2,True,0.,0.,88775,100),('MOLA_rest_1280',3,True,0.,0.,3600,50),('flat_gradient_320',2,False,20.,0.,3600,100),('flat_gradient_1280',3,False,20.,0.,3600,50),('MOLA_gradient_320',2,True,20.,0.,3600,100),('MOLA_gradient_1280',3,True,20.,0.,3600,50),('MOLA_pulse100',2,True,0.,.006,7200,100),('MOLA_pulse50',2,True,0.,.006,7200,50),('MOLA_pulse25',2,True,0.,.006,7200,25)]
 for name,lv,terrain,Ueq,eps,sec,dt in cfg:
  m,z,s,T,u=setup(lv,terrain,Ueq,eps);r,a,f=run(m,z,s,T,u,sec,dt);r.update(terrain=terrain,Ueq=Ueq,pulse=eps);results[name]=r;spatial[m.n][name+'_initial']=a;spatial[m.n][name+'_final']=f;print(name,r['peakWind'],r['finalDriftRms'],r['residuals'],flush=True)
  assert max(r['residuals'][k] for k in ('mass','energy','layer_energy','layer_J','inertial_energy_minus_terrain_work'))<1e-12
  if Ueq==eps==0:assert r['peakWind']<1e-8,name
  if eps:assert r['peakWind']>1e-3 and r['maxMultiEdgeActiveCells']>0
 # Prior flat randomized finite pressure perturbation plus moving velocities in
 # actual rotating frame: absolute J must not change in absence of terrain torque.
 m,z,s,T,u=b.flat(2,73,True);r,a,f=run(m,z,s,T,u,1200,50);results['flat_random_rotating']=r;spatial[m.n]['flat_random_rotating_initial']=a;spatial[m.n]['flat_random_rotating_final']=f;assert r['terrainTorque']==[0.,0.] and r['residuals']['layer_J']<1e-12
 # Instantaneous analytic gradient-wind drift, independent continuous scale.
 # north pressure required = f u + u² tanφ/R; no artificial equilibrium correction.
 inst=[]
 for lv in (2,3):
  for terrain in (False,True):
   m,z,s,T,u=setup(lv,terrain,20.);c,e,n=basis(m);target=(2*OMEGA*20+20**2/m.radius)*m.xyz[:,2]*c
   sn,tn,un,f=step(s,T,u,z,m,.1);a=(un-u)/.1;norm=lambda v:float(np.sqrt(m.area@np.sum(v*v,axis=1)/m.area.sum()));ref=norm(target[:,None]*n)
   inst.append(dict(cells=m.n,terrain=terrain,analyticBalanceAccelerationRms=ref,residualAccelerationRms=[norm(a[:,j]) for j in range(2)],relative=[norm(a[:,j])/ref for j in range(2)]))
 # Ω=0 actual Q78 comparison, and terrain datum +100km gauge.
 m,z,s,T,u=setup(2,True,0.,.003);_,_,a=run(m,z,s,T,u,600,50,omega=0.);_,_,f=b.run(m,z,s,T,u,600,50);zero=float(np.max(abs(a-f)))
 _,_,a=run(m,z,s,T,u,600,50);_,_,f=run(m,z+1e5,s,T,u,600,50);gauge=float(np.max(abs(a-f)));assert zero<1e-8 and gauge<1e-8
 guards=0
 for bad,dt,omega in [(u,-1,OMEGA),(u,np.nan,OMEGA),(u,1e9,OMEGA),(u+m.xyz[:,None,:],50,OMEGA),(u,50,np.nan)]:
  try:step(s,T,bad,z,m,dt,omega)
  except ValueError:guards+=1
  else:raise AssertionError('guard failed')
 def diff(a,b):
  x,y=spatial[320][a+'_final'],spatial[320][b+'_final'];return dict(mass=float(np.max(abs(x[:,:2]-y[:,:2]))),T=float(np.max(abs(x[:,2:4]-y[:,2:4]))),u=float(np.max(abs(x[:,4:]-y[:,4:]))))
 sha=lambda f:hashlib.sha256(Path(f).read_bytes()).hexdigest();archives={}
 for n,fields in spatial.items():
  f=P/f'spatial-{n}.npz';np.savez_compressed(f,**fields);archives[str(n)]=dict(file=f.name,sha=sha(f),bytes=f.stat().st_size,keys=len(fields));assert f.stat().st_size<800000
 output=dict(cases=results,instantaneous_gradient_wind=inst,refine100_50=diff('MOLA_pulse100','MOLA_pulse50'),refine50_25=diff('MOLA_pulse50','MOLA_pulse25'),zero_omega_Q78_max=zero,gauge_max=gauge,invalid_guards=guards,archives=archives,spatial_fields='s0,s1,T0,T1,u0xyz,u1xyz',source_sha={str(f.relative_to(ROOT)):sha(f) for f in (ROOT/'Q-59/terrain-320.npz',ROOT/'Q-59/terrain-1280.npz',ROOT/'Q-78/experiment.py',ROOT/'Q-73/experiment.py',ROOT/'Q-71/model.py',Path(__file__))})
 (P/'results.json').write_text(json.dumps(output,indent=2,allow_nan=False))
if __name__=='__main__':main()
