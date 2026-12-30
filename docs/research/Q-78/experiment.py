from pathlib import Path
import importlib.util,sys,numpy as np,json,hashlib
P=Path(__file__).resolve().parent;ROOT=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
b=load('q78_q73',ROOT/'Q-73/experiment.py');G,R,CP,RADIUS=b.G,b.R,b.CP,b.RADIUS
geom,forces,trans,scat,scatter_ind,setup,state=b.geom,b.forces,b.trans,b.scat,b.scatter_ind,b.setup,b.state

def basis(m):
 c=np.linalg.norm(m.xyz[:,:2],axis=1)
 if c.min()<1e-8:raise ValueError('pole-centered axial cell')
 e=np.column_stack((-m.xyz[:,1],m.xyz[:,0],np.zeros(m.n)))/c[:,None];n=np.cross(m.xyz,e);return c,e,n

def arc(m):return 2*m.radius**2*np.sin(m.length/(2*m.radius))*np.cross(m.mid,m.normal)[:,2]
def jdens(m,mom):return m.radius*np.cross(m.xyz[:,None,:],mom)[:,:,2]
def div(m,F):
 a=np.zeros((m.n,)+F.shape[1:],dtype=np.longdouble);np.add.at(a,m.l,-F);np.add.at(a,m.r,F);return a

def source(m,S):
 a=np.zeros((m.n,)+S.shape[1:],dtype=np.longdouble);np.add.at(a,m.l,S*.5);np.add.at(a,m.r,S*.5);return a

def step(s,T,u,z,m,dt,*,work=True):
 if not np.isfinite(dt) or dt<=0 or np.max(abs(np.sum(u*m.xyz[:,None,:],axis=2)))>1e-9:raise ValueError('positive dt/tangent velocity')
 q=geom(s,T,u,z);A=m.area;L=m.length;l,r=m.l,m.r;c,e,n=basis(m);I=arc(m)
 acoustic=float(dt*np.max(m.accumulate(L,L)/A)*np.max(np.sqrt(R*T*CP/(CP-R))+np.linalg.norm(u,axis=2)))
 if acoustic>.5:raise ValueError('acoustic step bound')
 parts=forces(q,z,m);df=parts.sum(axis=0)
 imp=-.5*dt*L[:,None,None]*df[:,:,None]*m.normal[:,None,:]
 dvec=scat(m,trans(imp,m.mid,m.xyz[l]),trans(imp,m.mid,m.xyz[r]))/A[:,None,None]
 J0=jdens(m,s[:,:,None]*u);pf=.5*(q['PiInt'][l]+q['PiInt'][r]);FJP=pf*I[:,None]
 St=-parts[1]*I[:,None];Si=-parts[2]*I[:,None]
 pd=div(m,FJP);td=source(m,St);iid=source(m,Si)
 Jk=np.asarray(np.asarray(J0,np.longdouble)+dt*(pd+td+iid)/A[:,None],float)
 north=np.sum((s[:,:,None]*u+dvec)*n[:,None,:],axis=2)
 kicked=Jk[:,:,None]/(m.radius*c[:,None,None])*e[:,None,:]+north[:,:,None]*n[:,None,:];uk=kicked/s[:,:,None]
 ul=trans(uk[l],m.xyz[l],m.mid);ur=trans(uk[r],m.xyz[r],m.mid);uf=.5*np.sum((ul+ur)*m.normal[:,None,:],axis=2);don=np.where(uf>=0,l[:,None],r[:,None]);j=np.arange(2)[None,:]
 F=L[:,None]*uf*s[don,j];vel=np.where((uf>=0)[:,:,None],ul,ur);FM=F[:,:,None]*vel;FE=L[:,None]*uf*(q['E'][don,j]+pf)
 FJA=F*m.radius*np.cross(m.mid[:,None,:],vel)[:,:,2]
 gross=m.accumulate(np.maximum(F,0),np.maximum(-F,0));fraction=float(np.max(dt*gross/(A[:,None]*s)))
 if fraction>.2:raise ValueError('aggregate donor bound')
 sn=s+dt*scat(m,-F,F)/A[:,None];adv=dt*scat(m,trans(-FM,m.mid,m.xyz[l]),trans(FM,m.mid,m.xyz[r]))/A[:,None,None]
 if np.any(sn<=0):raise ValueError('negative layer mass')
 ad=div(m,FJA);Jn=np.asarray(np.asarray(Jk,np.longdouble)+dt*ad/A[:,None],float)
 north=np.sum((kicked+adv)*n[:,None,:],axis=2);mom=Jn[:,:,None]/(m.radius*c[:,None,None])*e[:,None,:]+north[:,:,None]*n[:,None,:];un=mom/sn[:,:,None];K=.5*sn*np.sum(un*un,axis=2)
 Eprov=q['E']+dt*scat(m,-FE,FE)/A[:,None];Pn=G*sn[:,1];Pmid=.5*(q['Pi']+Pn) if work else np.zeros(len(s));beta=R/G*np.log(G*sn.sum(axis=1)/Pn);den=CP*sn[:,0]+(Pmid-Pn)*beta
 if np.any(den<=0):raise ValueError('singular work adjustment')
 low=(Eprov[:,0]-K[:,0]-G*z*sn[:,0]+Pmid*q['h'])/den;h=beta*low;W=Pmid*(h-q['h']);up=(Eprov[:,1]+W-K[:,1]-G*z*sn[:,1]-Pn*h)/(CP*sn[:,1]);Tn=np.column_stack((low,up));new=geom(sn,Tn,un,z)
 em=q['E']+dt*scatter_ind(m,FE)/A[:,None]+np.column_stack((-W,W));ms=s+dt*scatter_ind(m,F)/A[:,None]
 jj=np.asarray(J0,np.longdouble)+dt*(np.asarray(scatter_ind(m,FJP+FJA),np.longdouble)+td+iid)/A[:,None];actual=jdens(m,sn[:,:,None]*un);relJ=float(np.max(abs(actual-jj)/np.maximum(1.,np.maximum(abs(J0),abs(actual)))))
 active=m.accumulate((dt*abs(F)/(A[l,None]*s[l])>1e-10).astype(float),(dt*abs(F)/(A[r,None]*s[r])>1e-10).astype(float))
 torque=np.stack((dt*np.sum(St,axis=0,dtype=np.longdouble),dt*np.sum(Si,axis=0,dtype=np.longdouble)))
 flux_roundoff=np.stack((dt*np.sum(pd,axis=0,dtype=np.longdouble),dt*np.sum(ad,axis=0,dtype=np.longdouble)))
 return sn,Tn,un,dict(work=W,F=F,FE=FE,FJP=FJP,FJA=FJA,St=St,Si=Si,local_mass=float(np.max(abs(sn-ms))),local_E=float(np.max(abs(new['E']-em))),local_J=relJ,donor=fraction,acoustic=acoustic,torque=torque,flux_roundoff=flux_roundoff,multiple=int(np.sum(np.max(active,axis=1)>=2)))

def flat(level=2,seed=73,vel=False):
 m,z,s,T,u=setup(level);M=m.area@s;z=np.zeros(m.n);s=np.broadcast_to(M/m.area.sum(),s.shape).copy();rng=np.random.default_rng(seed);s[:,0]*=1+.003*rng.normal(size=m.n);s[:,0]*=M[0]/(m.area@s[:,0])
 if vel:
  c,e,n=basis(m);u[:,0]=.2*m.xyz[:,2,None]*e+.1*m.xyz[:,0,None]*n;u[:,1]=-.15*m.xyz[:,1,None]*e+.07*m.xyz[:,0,None]*n
 return m,z,s,T,u

def run(m,z,s,T,u,seconds,dt,work=True):
 if not np.isfinite(seconds) or not np.isfinite(dt) or seconds<0 or dt<=0:raise ValueError('finite time')
 s=s.copy();T=T.copy();u=u.copy();A=m.area;q=geom(s,T,u,z);M=A@s;E=A@q['E'];J0=np.sum(A[:,None]*jdens(m,s[:,:,None]*u),axis=0,dtype=np.longdouble);J1=J0.copy();scaleJ=float(sum(M))*m.radius*np.sqrt(R*280*CP/(CP-R));Wsum=0.;torque=np.zeros((2,2),np.longdouble);fluxrnd=np.zeros((2,2),np.longdouble);maxr=np.zeros(8);peak=0.;multi=0;t=0;f0=forces(q,z,m).sum(axis=0);zi0=q['zi'];Pi0=q['Pi'];init=state(s,T,u)
 while t<seconds:
  h=min(dt,seconds-t);s,T,u,d=step(s,T,u,z,m,h,work=work);t+=h;q=geom(s,T,u,z);Wsum+=float(A@d['work']);torque+=d['torque'];fluxrnd+=d['flux_roundoff'];Me=A@s;Ee=A@q['E'];peak=max(peak,float(np.max(np.linalg.norm(u,axis=2))));multi=max(multi,d['multiple']);J1=np.sum(A[:,None]*jdens(m,s[:,:,None]*u),axis=0,dtype=np.longdouble);Jerr=float(np.max(abs(J1-J0-torque.sum(axis=0)))/scaleJ)
  r=[np.max(abs(Me-M)/M),abs(sum(Ee-E))/abs(sum(E)),np.max(abs(Ee-E-np.array([-Wsum,Wsum])))/abs(sum(E)),d['local_mass'],d['local_E'],d['local_J'],Jerr,d['donor']];maxr=np.maximum(maxr,r)
 out=dict(cells=m.n,seconds=seconds,dt=dt,work=work,initialMass=M.tolist(),initialEnergy=E.tolist(),initialForceMax=float(np.max(abs(f0))),initialInterfaceRange=[float(min(zi0)),float(max(zi0))],initialPressureRange=[float(min(Pi0)),float(max(Pi0))],peakWind=peak,finalWindRms=[float(np.sqrt(A@np.sum(u[:,j]**2,axis=1)/A.sum())) for j in range(2)],interfaceShiftRange=[float(min(q['zi']-zi0)),float(max(q['zi']-zi0))],maxMultiEdgeActiveCells=multi,workJ=Wsum,initialJ=np.asarray(J0,float).tolist(),angularChange=np.asarray(J1-J0,float).tolist(),terrainTorque=np.asarray(torque[0],float).tolist(),interfaceTorque=np.asarray(torque[1],float).tolist(),commonFluxRoundoff=np.asarray(fluxrnd,float).tolist(),angularScale=scaleJ,residuals=dict(zip(('mass','energy','layer_energy','local_mass','local_energy','local_J','layer_J','donor'),maxr.tolist())))
 return out,init,state(s,T,u)

def main():
 results={};spatial={};cfg=[('isothermal_rest',2,265.6747507,0.,0,88775,100,True),('stratified_rest',2,280.,0.,0,88775,100,True),('heldout_rest',3,280.,0.,0,3600,50,True),('pulse100',2,280.,.006,0,7200,100,True),('pulse50',2,280.,.006,0,7200,50,True),('pulse25',2,280.,.006,0,7200,25,True),('upper_pulse',2,280.,.004,1,3600,100,True),('heldout_pulse',3,280.,.003,0,3600,50,True),('no_interface_work',2,280.,.006,0,7200,50,False)]
 for name,lv,Tu,ep,lay,sec,dt,w in cfg:
  m,z,s,T,u=setup(lv,Tu,ep,lay);r,a,f=run(m,z,s,T,u,sec,dt,w);r.update(pulse=ep,layer=lay,upperT=Tu);results[name]=r;spatial[name+'_initial']=a;spatial[name+'_final']=f;print(name,r['peakWind'],r['residuals'],flush=True)
  assert max(r['residuals'][k] for k in ('mass','energy','layer_energy','layer_J'))<1e-12
  if ep==0:assert r['peakWind']<1e-8,name
  else:assert r['peakWind']>1e-3 and r['maxMultiEdgeActiveCells']>0,name
 for name,lv,seed,vel,sec,dt in [('flat_prior_counter',2,73,False,1200,50),('flat_heldout_moving',3,78,True,1200,25)]:
  m,z,s,T,u=flat(lv,seed,vel);r,a,f=run(m,z,s,T,u,sec,dt);results[name]=r;spatial[name+'_initial']=a;spatial[name+'_final']=f;print(name,r['peakWind'],r['residuals'],flush=True)
  assert max(r['residuals'][k] for k in ('mass','energy','layer_energy','layer_J'))<1e-12 and r['peakWind']>1e-3 and r['terrainTorque']==[0.,0.]
 m,z,s,T,u=setup(2,280.,.006);q=geom(s,T,u,z);I=arc(m);t,w=np.polynomial.legendre.leggauss(16);a=.5*m.length[:,None]/m.radius*t;tan=np.cross(m.mid,m.normal);pos=m.mid[:,None,:]*np.cos(a)[:,:,None]+tan[:,None,:]*np.sin(a)[:,:,None];K=m.radius*np.cross([0,0,1.],pos);Ig=.5*m.length*(np.sum(K*m.normal[:,None,:],axis=2)@w)
 l,r=m.l,m.r;v=(t+1)/2;wg=w/2;pb=np.exp(np.log(q['Pb'][l,None])*(1-v)+np.log(q['Pb'][r,None])*v)@wg;pi=np.exp(np.log(q['Pi'][l,None])*(1-v)+np.log(q['Pi'][r,None])*v)@wg;di=q['zi'][r]-q['zi'][l];db=z[r]-z[l];a,bx,c,d=step(s,T,u,z,m,50.)
 st=-np.column_stack((pb*db,np.zeros(len(db))))*Ig[:,None];si=-np.column_stack((-pi*di,pi*di))*Ig[:,None]
 relative=lambda a,b:float(np.max(abs(a-b))/max(1.,float(np.max(abs(b)))))
 audit=dict(arcRelative=relative(I,Ig),cellArcClosureRelative=float(np.max(abs(div(m,I)))/max(abs(I))),terrainRelative=relative(d['St'],st),interfaceRelative=relative(d['Si'],si),pairedInterfaceExact=float(np.max(abs(np.sum(d['Si'],axis=1)))))
 assert max(audit.values())<1e-10
 _,_,af=run(m,z,s,T,u,1800,50);_,_,bf=run(m,z+1e5,s,T,u,1800,50);gauge=float(np.max(abs(af-bf)));assert gauge<1e-8
 guards=0
 for bad,dt in [(u,-1),(u,np.nan),(u,1e9),(u+m.xyz[:,None,:],50)]:
  try:step(s,T,bad,z,m,dt)
  except ValueError:guards+=1
  else:raise AssertionError('guard failed')
 def diff(a,b):
  x,y=spatial[a+'_final'],spatial[b+'_final'];return dict(mass=float(np.max(abs(x[:,:2]-y[:,:2]))),T=float(np.max(abs(x[:,2:4]-y[:,2:4]))),u=float(np.max(abs(x[:,4:]-y[:,4:]))))
 np.savez_compressed(P/'spatial.npz',**spatial);sha=lambda f:hashlib.sha256(Path(f).read_bytes()).hexdigest()
 old=json.loads((ROOT/'Q-73/root-qa.json').read_text())['flatPerturbation'];flat0=results['flat_prior_counter'];output=dict(cases=results,refine100_50=diff('pulse100','pulse50'),refine50_25=diff('pulse50','pulse25'),work_disabled_difference=diff('pulse50','no_interface_work'),arc_source_audit=audit,gauge_max=gauge,invalid_guards=guards,prior_flat_Q73=dict(angularChange=old['angularChange'],internalPressureTorque=old['angularContributions'][0],newAngularChange=sum(flat0['angularChange']),newTerrainTorque=sum(flat0['terrainTorque']),newInterfaceTorque=sum(flat0['interfaceTorque'])),spatial_sha=sha(P/'spatial.npz'),spatial_fields='s0,s1,T0,T1,u0xyz,u1xyz',source_sha={str(f.relative_to(ROOT)):sha(f) for f in (ROOT/'Q-59/terrain-320.npz',ROOT/'Q-59/terrain-1280.npz',ROOT/'Q-73/experiment.py',ROOT/'Q-73/root-qa.json',ROOT/'Q-71/model.py',ROOT/'Q-62/column.py',ROOT/'Q-37/core/thermo.py',Path(__file__))})
 (P/'results.json').write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
