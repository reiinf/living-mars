"""Dry finite two-column/two-layer terrain-edge experiment.
Hydrostatic layer geometry, cross-layer pressure slope and moving interface work.
Not a spherical solver or vertical momentum PDE.
"""
from pathlib import Path
import numpy as np,json,importlib.util,sys
ROOT=Path(__file__).resolve().parents[1]
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q62=load('q71_q62',ROOT/'Q-62/column.py')
q37=load('q71_q37',ROOT/'Q-37/core/thermo.py')
snap=json.loads((ROOT/'Q-59/snapshot.json').read_text())
G=3.71;CP=735.;R=8.31446261815324/(snap['dryMeanMolarMass']/1000);RADIUS=3396190.

def pair(level=2,variant='ridge'):
 m=q37.Mesh(level,RADIUS)
 with np.load(ROOT/f'Q-59/terrain-{m.n}.npz') as data:
  assert np.array_equal(data['meshArea'],m.area) and np.array_equal(data['xyz'],m.xyz)
  z=data['elevationMean'];dz=abs(z[m.r]-z[m.l])
  if variant=='ridge':j=int(np.argmax(dz))
  elif variant=='heldout':j=int(np.argsort(dz)[len(dz)*3//4])
  else:raise ValueError('unknown pair')
  i=np.array([m.l[j],m.r[j]])
  return dict(cells=i.tolist(),mesh=m.n,edge=j,area=m.area[i].copy(),z=z[i].copy(),length=float(m.length[j]),xyz=m.xyz[i].copy(),dry_ref=data['dryMassKgM2'][1,i].copy())

def geom(s,T,u,z):
 s,T,u,z=(np.asarray(a,float) for a in (s,T,u,z))
 if s.shape!=(2,2) or T.shape!=s.shape or u.shape!=s.shape or z.shape!=(2,) or not all(np.all(np.isfinite(a)) for a in (s,T,u,z)) or np.any(s<=0) or np.any((T<155)|(T>310)):raise ValueError('finite dry supported state')
 Pb=G*np.sum(s,axis=1);Pi=G*s[:,1];beta=R/G*np.log(Pb/Pi)
 zi_rel=beta*T[:,0];zi=z+zi_rel;PiInt=R*s*T;H=CP*s*T;K=.5*s*u*u
 boundary=np.column_stack((-Pi*zi_rel,Pi*zi_rel))
 E=H+K+G*s*z[:,None]+boundary
 return dict(Pb=Pb,Pi=Pi,zi=zi,zi_rel=zi_rel,PiInt=PiInt,H=H,K=K,E=E,beta=beta)

def logmean(a,b):
 if not np.isfinite(a+b) or min(a,b)<=0:raise ValueError('pressure log mean')
 if a==b:return a
 return (b-a)/np.log1p((b-a)/a)
def force(s,T,u,z):
 a=geom(s,T,u,z);db=z[1]-z[0];di=a['zi'][1]-a['zi'][0]
 B=logmean(*a['Pb']);I=logmean(*a['Pi']);dpi=a['PiInt'][1]-a['PiInt'][0]
 slope=np.array([B*db-I*di,I*di])
 # This is ∆Π+Pb∆zb−Pt∆zt; force = minus this across edge.
 return dpi+slope,dict(pressure=dpi,terrain=np.array([B*db,0.]),interface=np.array([-I*di,I*di]),total=dpi+slope)

def initial(pair,Tlow=265.6747507,Tup=280.,pulse=0.,layer=0):
 if not np.isfinite(pulse) or abs(pulse)>=.2 or layer not in (0,1):raise ValueError('finite bounded pulse')
 z=pair['z'];A=pair['area'];T=np.broadcast_to([Tlow,Tup],(2,2)).copy();u=np.zeros((2,2))
 # True hydrostatic reference: common absolute interface height and pressure.
 # Scale Pi so total finite mass exactly equals the corresponding Q59 pair.
 zi=max(z)+10000.;fac=np.exp((zi-z)*G/(R*Tlow));Pi=G*(A@pair['dry_ref'])/(A@fac)
 s=np.column_stack((Pi*(fac-1)/G,np.full(2,Pi/G)))
 if pulse:
  dm=pulse*min(A*s[:,layer]);s[0,layer]-=dm/A[0];s[1,layer]+=dm/A[1]
 return s,T,u
def step(s,T,u,pair,dt,*,interface_work=True):
 if not np.isfinite(dt) or dt<=0:raise ValueError('positive finite timestep')
 A,z,L=pair['area'],pair['z'],pair['length']
 if np.any(~np.isfinite(A)) or np.any(A<=0) or not np.isfinite(L) or L<=0:raise ValueError('finite edge geometry')
 a=geom(s,T,u,z);df,components=force(s,T,u,z)
 # Pressure kick first, then conservative drift with kicked face velocity.
 # A forward-Euler pressure+mass central update amplified rest roundoff;
 # kick/drift is the bounded acoustic symplectic-style ordering used here.
 acoustic=float(dt*L*np.max(np.sqrt(R*T*CP/(CP-R)))/np.min(A))
 if acoustic>.5:raise ValueError('acoustic step bound')
 kicked=s*u-.5*dt*L*df/A[:,None];uk=kicked/s
 uf=.5*(uk[0]+uk[1]);don=(uf<0).astype(int);j=np.arange(2)
 # Single shared actual mass, momentum and energy flux, no Rusanov mass diffusion.
 # Donor thermal+gravitational+kinetic energy, centered layer pressure work.
 F=L*uf*s[don,j];M=F*uk[don,j];FE=L*uf*(a['E'][don,j]+.5*(a['PiInt'][0]+a['PiInt'][1]))
 frac=float(np.max(dt*abs(F)/(A[don]*s[don,j])))
 if frac>.2:raise ValueError('finite donor/CFL bound')
 sign=np.array([-1.,1.])[:,None]
 sn=s+sign*dt*F/A[:,None];mom=kicked+sign*dt*M/A[:,None]
 if np.any(sn<=0):raise ValueError('negative layer mass')
 un=mom/sn;K=.5*sn*un*un;Eprov=a['E']+sign*dt*FE/A[:,None]
 # Exact finite pressure work across moving vertical material interface.
 # Lower layer: E_new=Eprov−Pmid Δzi.  Its new interface z_rel=beta*Tlow.
 Pn=G*sn[:,1];Pmid=.5*(a['Pi']+Pn) if interface_work else np.zeros(2);beta=R/G*np.log(G*sn.sum(axis=1)/Pn)
 den=CP*sn[:,0]+(Pmid-Pn)*beta
 if np.any(den<=0):raise ValueError('singular work adjustment')
 low=(Eprov[:,0]-K[:,0]-G*z*sn[:,0]+Pmid*a['zi_rel'])/den
 zi=beta*low;work=Pmid*(zi-a['zi_rel'])
 up=(Eprov[:,1]+work-K[:,1]-G*z*sn[:,1]-Pn*zi)/(CP*sn[:,1])
 Tn=np.column_stack((low,up));b=geom(sn,Tn,un,z)
 # Signed pressure work is negative in lower, positive in upper; no terrain work
 # at fixed wall. Interface momentum source paired in force(), not pinned.
 Eexpect=Eprov+np.column_stack((-work,work))
 err=float(np.max(abs(b['E']-Eexpect)))
 return sn,Tn,un,dict(F=F,FE=FE,momflux=M,df=df,components=components,work=work,workerr=err,donorfrac=frac)
def stock(s,T,u,pair):
 A=pair['area'];E=geom(s,T,u,pair['z'])['E']
 return A@s,float(A@E.sum(axis=1))
def metrics(s,T,u,pair):
 a=geom(s,T,u,pair['z']);return dict(s=s.tolist(),T=T.tolist(),u=u.tolist(),Pb=a['Pb'].tolist(),Pi=a['Pi'].tolist(),zi=a['zi'].tolist(),E=a['E'].tolist(),H=a['H'].tolist())
def run(pair,s,T,u,seconds,dt,*,interface_work=True):
 if not np.isfinite(seconds+dt) or seconds<0 or dt<=0:raise ValueError('time')
 s=s.copy();T=T.copy();u=u.copy();A=pair['area'];b0,e0=stock(s,T,u,pair);layerE0=A@geom(s,T,u,pair['z'])['E'];init=metrics(s,T,u,pair);t=0.;f0=force(s,T,u,pair['z'])[0]
 mr=0.;er=0.;wr=0.;don=0.;work=np.zeros(2);flux=np.zeros(2);fe=np.zeros(2);maxwind=0.;local_mass=0.;local_E=0.;history=[]
 while t<seconds:
  h=min(dt,seconds-t);old=s.copy();a=geom(s,T,u,pair['z'])
  s,T,u,d=step(s,T,u,pair,h,interface_work=interface_work);t+=h;b=geom(s,T,u,pair['z'])
  sign=np.array([-1.,1.])[:,None];local_mass=max(local_mass,float(np.max(abs(s-old-sign*h*d['F']/A[:,None]))))
  expected=a['E']+sign*h*d['FE']/A[:,None]+np.column_stack((-d['work'],d['work']))
  local_E=max(local_E,float(np.max(abs(b['E']-expected))))
  bi,ei=stock(s,T,u,pair);mr=max(mr,float(np.max(abs(bi-b0)/b0)));er=max(er,abs(ei-e0)/abs(e0));wr=max(wr,d['workerr']);don=max(don,d['donorfrac'])
  work+=A*d['work'];flux+=h*d['F'];fe+=h*d['FE'];maxwind=max(maxwind,float(np.max(abs(u))))
  if t==seconds or len(history)==0:history.append(dict(t=t,**metrics(s,T,u,pair)))
 layerE1=A@geom(s,T,u,pair['z'])['E'];layerDelta=layerE1-layerE0;layerExpected=np.array([-sum(work),sum(work)])
 return dict(layer_energy_delta=layerDelta.tolist(),layer_energy_work_expected=layerExpected.tolist(),layer_energy_res=float(max(abs(layerDelta-layerExpected))/abs(e0)),initial=init,final=metrics(s,T,u,pair),mass0=b0.tolist(),energy0=e0,mass_res=mr,energy_res=er,local_mass_error=local_mass,local_E_error=local_E,max_work_error=wr,max_donor=don,pressure_force_initial=f0.tolist(),interface_work_J=work.tolist(),mass_flux_kg=flux.tolist(),energy_flux_J=fe.tolist(),maxwind=maxwind,interface_work=interface_work,dt=dt,seconds=seconds,history=history)
