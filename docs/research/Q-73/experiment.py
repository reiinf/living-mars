from pathlib import Path
import importlib.util,sys,numpy as np,json,hashlib
P=Path(__file__).resolve().parent; ROOT=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q71=load('q73_q71',ROOT/'Q-71/model.py');geo=q71.q37;G,R,CP,RADIUS=q71.G,q71.R,q71.CP,q71.RADIUS

def geom(s,T,u,z):
 s,T,u,z=(np.asarray(a,float) for a in (s,T,u,z))
 if s.ndim!=2 or s.shape[1]!=2 or T.shape!=s.shape or u.shape!=s.shape+(3,) or z.shape!=(len(s),) or not all(np.all(np.isfinite(a)) for a in (s,T,u,z)) or np.any(s<=0) or np.any((T<155)|(T>310)):raise ValueError('finite dry supported state')
 Pb=G*s.sum(axis=1);Pi=G*s[:,1];beta=R/G*np.log(Pb/Pi);h=beta*T[:,0];zi=z+h;PiInt=R*s*T;H=CP*s*T;K=.5*s*np.sum(u*u,axis=2);E=H+K+G*s*z[:,None]+np.column_stack((-Pi*h,Pi*h))
 return dict(Pb=Pb,Pi=Pi,beta=beta,h=h,zi=zi,PiInt=PiInt,H=H,K=K,E=E)

def logmean(a,b):
 d=b-a;v=np.divide(d,np.log1p(d/a),out=a.copy(),where=d!=0);return v

def forces(q,z,m):
 l,r=m.l,m.r;B=logmean(q['Pb'][l],q['Pb'][r]);I=logmean(q['Pi'][l],q['Pi'][r]);db=z[r]-z[l];di=q['zi'][r]-q['zi'][l];p=q['PiInt'][r]-q['PiInt'][l];t=np.column_stack((B*db,np.zeros(len(db))));i=np.column_stack((-I*di,I*di));return np.stack((p,t,i))

def trans(v,a,b):
 # v=(edge,layer,xyz); exact Q33 parallel transport on each layer.
 return np.stack([geo.transport(v[:,j],a,b) for j in range(2)],axis=1)
def scat(m,a,b):return m.accumulate(a.reshape(len(m.l),-1),b.reshape(len(m.r),-1)).reshape((m.n,)+a.shape[1:])
def scatter_ind(m,F):
 v=np.zeros((m.n,)+F.shape[1:]);np.add.at(v,m.l,-F);np.add.at(v,m.r,F);return v

def angular(m,mom):
 return float(np.sum(m.area[:,None]*m.radius*np.cross(m.xyz[:,None,:],mom)[:,:,2],dtype=np.longdouble))

def step(s,T,u,z,m,dt,*,work=True):
 if not np.isfinite(dt) or dt<=0 or np.max(abs(np.sum(u*m.xyz[:,None,:],axis=2)))>1e-9:raise ValueError('positive dt/tangent velocity')
 q=geom(s,T,u,z);A=m.area;L=m.length;l,r=m.l,m.r
 acoustic=float(dt*np.max(m.accumulate(L,L)/A)*np.max(np.sqrt(R*T*CP/(CP-R))+np.linalg.norm(u,axis=2)))
 if acoustic>.5:raise ValueError('acoustic step bound')
 # Every edge contributes simultaneously, transported to both cell centers.
 parts=forces(q,z,m);dm=[]
 for X in parts:
  imp=-.5*dt*L[:,None,None]*X[:,:,None]*m.normal[:,None,:]
  dm.append(scat(m,trans(imp,m.mid,m.xyz[l]),trans(imp,m.mid,m.xyz[r]))/A[:,None,None])
 kicked=s[:,:,None]*u+sum(dm);uk=kicked/s[:,:,None]
 ul=trans(uk[l],m.xyz[l],m.mid);ur=trans(uk[r],m.xyz[r],m.mid);uf=.5*np.sum((ul+ur)*m.normal[:,None,:],axis=2);don=np.where(uf>=0,l[:,None],r[:,None]);j=np.arange(2)[None,:]
 F=L[:,None]*uf*s[don,j];vel=np.where((uf>=0)[:,:,None],ul,ur);FM=F[:,:,None]*vel;FE=L[:,None]*uf*(q['E'][don,j]+.5*(q['PiInt'][l]+q['PiInt'][r]))
 gross=m.accumulate(np.maximum(F,0),np.maximum(-F,0));fraction=float(np.max(dt*gross/(A[:,None]*s)))
 if fraction>.2:raise ValueError('aggregate donor bound')
 sn=s+dt*scat(m,-F,F)/A[:,None];adv=dt*scat(m,trans(-FM,m.mid,m.xyz[l]),trans(FM,m.mid,m.xyz[r]))/A[:,None,None];mom=kicked+adv
 if np.any(sn<=0):raise ValueError('negative layer mass')
 # Tangent projection only removes roundoff of radial component; record effect.
 radial=np.sum(mom*m.xyz[:,None,:],axis=2);rawmom=mom.copy();mom=mom-radial[:,:,None]*m.xyz[:,None,:];un=mom/sn[:,:,None];K=.5*sn*np.sum(un*un,axis=2)
 Eprov=q['E']+dt*scat(m,-FE,FE)/A[:,None];Pn=G*sn[:,1];Pmid=.5*(q['Pi']+Pn) if work else np.zeros(len(s));beta=R/G*np.log(G*sn.sum(axis=1)/Pn);den=CP*sn[:,0]+(Pmid-Pn)*beta
 if np.any(den<=0):raise ValueError('singular work adjustment')
 low=(Eprov[:,0]-K[:,0]-G*z*sn[:,0]+Pmid*q['h'])/den;h=beta*low;W=Pmid*(h-q['h']);up=(Eprov[:,1]+W-K[:,1]-G*z*sn[:,1]-Pn*h)/(CP*sn[:,1]);Tn=np.column_stack((low,up));b=geom(sn,Tn,un,z)
 # Actual local scatter oracle using separate add.at; midpoint interface work.
 em=q['E']+dt*scatter_ind(m,FE)/A[:,None]+np.column_stack((-W,W));ms=s+dt*scatter_ind(m,F)/A[:,None]
 J=np.array([angular(m,d) for d in (*dm,adv,mom-rawmom)]);Jdiff=angular(m,mom)-angular(m,s[:,:,None]*u)
 active=m.accumulate((dt*abs(F)/(A[l,None]*s[l])>1e-10).astype(float),(dt*abs(F)/(A[r,None]*s[r])>1e-10).astype(float))
 return sn,Tn,un,dict(work=W,F=F,FE=FE,local_mass=float(np.max(abs(sn-ms))),local_E=float(np.max(abs(b['E']-em))),donor=fraction,acoustic=acoustic,J=J,Jdiff=Jdiff,multiple=int(np.sum(np.max(active,axis=1)>=2)),radial=float(np.max(abs(radial))))

def setup(level=2,Tu=280.,eps=0.,layer=0):
 if level not in (2,3) or not np.isfinite(Tu) or not (155<=Tu<=310) or not np.isfinite(eps) or abs(eps)>=.2 or layer not in (0,1):raise ValueError('finite bounded setup')
 m=geo.Mesh(level,RADIUS)
 with np.load(ROOT/f'Q-59/terrain-{m.n}.npz') as raw:
  assert np.array_equal(raw['xyz'],m.xyz) and np.array_equal(raw['meshArea'],m.area)
  z=raw['elevationMean'].copy();M=float(m.area@raw['dryMassKgM2'][1]);T=np.broadcast_to([265.6747507,Tu],(m.n,2)).copy();u=np.zeros((m.n,2,3));zi=float(max(z)+10000.);fac=np.exp((zi-z)*G/(R*T[:,0]));Pi=G*M/(m.area@fac);s=np.column_stack((Pi*(fac-1)/G,np.full(m.n,Pi/G)))
 if eps:
  f=m.xyz[:,0]+.4*m.xyz[:,1]*m.xyz[:,2];Mlayer=m.area@s[:,layer];s[:,layer]*=1+eps*f;s[:,layer]*=Mlayer/(m.area@s[:,layer])
 return m,z,s,T,u

def state(s,T,u):return np.column_stack((s,T,u.reshape(len(s),6)))
def run(m,z,s,T,u,seconds,dt,work=True):
 if not np.isfinite(seconds) or not np.isfinite(dt) or seconds<0 or dt<=0:raise ValueError('finite time')
 s=s.copy();T=T.copy();u=u.copy();A=m.area;q=geom(s,T,u,z);M=A@s;E=A@q['E'];J0=angular(m,s[:,:,None]*u);scaleJ=float(sum(M))*m.radius*np.sqrt(R*280*CP/(CP-R));Wsum=0.;Js=np.zeros(5);maxr=np.zeros(7);peak=0.;multi=0;t=0;f0=forces(q,z,m).sum(axis=0);zi0=q['zi'];Pi0=q['Pi'];init=state(s,T,u)
 while t<seconds:
  h=min(dt,seconds-t);s,T,u,d=step(s,T,u,z,m,h,work=work);t+=h;q=geom(s,T,u,z);Wsum+=float(A@d['work']);Js+=d['J'];Me=A@s;Ee=A@q['E'];peak=max(peak,float(np.max(np.linalg.norm(u,axis=2))));multi=max(multi,d['multiple']);Jerr=abs(angular(m,s[:,:,None]*u)-J0-sum(Js))/scaleJ
  r=[np.max(abs(Me-M)/M),abs(sum(Ee-E))/abs(sum(E)),np.max(abs(Ee-E-np.array([-Wsum,Wsum])))/abs(sum(E)),d['local_mass'],d['local_E'],Jerr,d['donor']];maxr=np.maximum(maxr,r)
 out=dict(cells=m.n,seconds=seconds,dt=dt,work=work,initialMass=M.tolist(),initialEnergy=E.tolist(),initialForceMax=float(np.max(abs(f0))),initialInterfaceRange=[float(min(zi0)),float(max(zi0))],initialPressureRange=[float(min(Pi0)),float(max(Pi0))],peakWind=peak,finalWindRms=[float(np.sqrt(A@np.sum(u[:,j]**2,axis=1)/A.sum())) for j in range(2)],interfaceShiftRange=[float(min(q['zi']-zi0)),float(max(q['zi']-zi0))],maxMultiEdgeActiveCells=multi,workJ=Wsum,angularContributions=Js.tolist(),angularChange=angular(m,s[:,:,None]*u)-J0,angularScale=scaleJ,residuals=dict(zip(('mass','energy','layer_energy','local_mass','local_energy','angular_discrete','donor'),maxr.tolist())))
 return out,init,state(s,T,u)

def main():
 results={};spatial={};cfg=[('isothermal_rest',2,265.6747507,0.,0,88775,100,True),('stratified_rest',2,280.,0.,0,88775,100,True),('heldout_rest',3,280.,0.,0,3600,50,True),('pulse100',2,280.,.006,0,7200,100,True),('pulse50',2,280.,.006,0,7200,50,True),('pulse25',2,280.,.006,0,7200,25,True),('upper_pulse',2,280.,.004,1,3600,100,True),('heldout_pulse',3,280.,.003,0,3600,50,True),('no_interface_work',2,280.,.006,0,7200,50,False)]
 for name,lv,Tu,ep,lay,sec,dt,w in cfg:
  m,z,s,T,u=setup(lv,Tu,ep,lay);r,a,b=run(m,z,s,T,u,sec,dt,w);r.update(pulse=ep,layer=lay,upperT=Tu);results[name]=r;spatial[name+'_initial']=a;spatial[name+'_final']=b
  print(name,r['peakWind'],r['residuals'],flush=True)
  assert r['residuals']['mass']<1e-12 and r['residuals']['energy']<1e-12 and r['residuals']['layer_energy']<1e-12 and r['residuals']['angular_discrete']<1e-12
  if ep==0:assert r['peakWind']<1e-8,name
  else:assert r['peakWind']>1e-3 and r['maxMultiEdgeActiveCells']>0,name
 # Independent exact pressure path quadrature and actual Q62 geometry at
 # predetermined cells, using actual full sphere initial/final states.
 m,z,s,T,u=setup(2,280.,.006);q=geom(s,T,u,z);l,r=m.l,m.r;nx,w=np.polynomial.legendre.leggauss(16);t=(nx+1)/2;w=w/2
 pb=np.exp(np.log(q['Pb'][l,None])*(1-t)+np.log(q['Pb'][r,None])*t)@w;pi=np.exp(np.log(q['Pi'][l,None])*(1-t)+np.log(q['Pi'][r,None])*t)@w;di=q['zi'][r]-q['zi'][l];db=z[r]-z[l];ref=q['PiInt'][r]-q['PiInt'][l]+np.column_stack((pb*db-pi*di,pi*di));forceerr=float(np.max(abs(ref-forces(q,z,m).sum(axis=0))))
 from dataclasses import replace
 p62=replace(q71.q62.P,R=R);oracle=[]
 for i in [0,77,159,319]:
  a=np.zeros((2,8));a[:,0]=s[i];a[:,4]=CP*s[i]*T[i];o=q71.q62.geometry(a,p62);oracle.append([abs(o['z_interface']-q['h'][i]),float(np.max(abs(o['E']+G*s[i]*z[i]-q['E'][i])))])
 # Gauge shift no physical terrain change; exact conservative energy gauge.
 a,_,af=run(m,z,s,T,u,1800,50);b,_,bf=run(m,z+1e5,s,T,u,1800,50);gauge=float(np.max(abs(af-bf)))
 assert forceerr<1e-5 and np.max(np.array(oracle)[:,0])<1e-8 and np.max(np.array(oracle)[:,1])<1e-5 and gauge<1e-8
 def diff(a,b):
  x,y=spatial[a+'_final'],spatial[b+'_final'];return dict(mass=float(np.max(abs(x[:,:2]-y[:,:2]))),T=float(np.max(abs(x[:,2:4]-y[:,2:4]))),u=float(np.max(abs(x[:,4:]-y[:,4:]))))
 np.savez_compressed(P/'spatial.npz',**spatial)
 sha=lambda f:hashlib.sha256(Path(f).read_bytes()).hexdigest()
 output=dict(cases=results,refine100_50=diff('pulse100','pulse50'),refine50_25=diff('pulse50','pulse25'),work_disabled_difference=diff('pulse50','no_interface_work'),pressure_path_error=forceerr,q62_geometry_max=np.max(oracle,axis=0).tolist(),gauge_max=gauge,angular_components=['layer_pressure_gradient','terrain_slope','paired_interface_slope','parallel_transported_advection','radial_roundoff_projection'],spatial_sha=sha(P/'spatial.npz'),spatial_fields='s0,s1,T0,T1,u0xyz,u1xyz',source_sha={str(f.relative_to(ROOT)):sha(f) for f in (ROOT/'Q-59/terrain-320.npz',ROOT/'Q-59/terrain-1280.npz',ROOT/'Q-71/model.py',ROOT/'Q-62/column.py',ROOT/'Q-37/core/thermo.py',Path(__file__))})
 (P/'results.json').write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
