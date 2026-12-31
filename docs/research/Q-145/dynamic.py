"""Q145: Q138 actual frozen sphere + prognostic number/size drag with transparent radiation only."""
from pathlib import Path
import sys,contextlib,numpy as np
P=Path(__file__).resolve().parent;D=P.parent
sys.path.insert(0,str(D/'Q-138'));import kinetics as K
C=K.C;Q=K.Q;p=K.p;M=K.M
BASE=C.drag_rate

@contextlib.contextmanager
def scoped():
 assert Q.geometry is K.base_geometry and Q.step is K.base_step and Q.th.equilibrium is K.base_eq and C.ground.phase is K.base_phase and C.drag_rate is BASE
 try:
  Q.geometry=K.geom;Q.step=K.hstep;Q.th.equilibrium=K.frozen;C.ground.phase=K.frozen
  # Deliberately retain original Q114 transparent-water Q101 radiative heat.
  # This is not a forecast or a replacement for Q125 water-cloud optical closure.
  yield
 finally:Q.geometry=K.base_geometry;Q.step=K.base_step;Q.th.equilibrium=K.base_eq;C.ground.phase=K.base_phase;C.drag_rate=BASE

def radii(q,N,z):
 _,g=K.geom(q,z,p);I=Q.constituent(q)[:,:,2];A=N[:,:,2];R=np.zeros_like(I);v=np.zeros_like(I);kn=v.copy();re=v.copy();rate=v.copy();Pbase=np.column_stack((g['Pb'],g['Pi']));_,fac,_,_=C.geometry_factors(g)
 if np.any((I>0)&(A<=0)):raise ValueError('Q145 positive ice without counted active nuclei')
 if np.any(N<0):raise ArithmeticError('Q145 negative particle count')
 for i,j in np.argwhere(I>0):
  rr=M.radius(float(I[i,j]),float(A[i,j]),.8e-6);R[i,j]=rr
  try:d=C.q107.drag(float(g['T'][i,j]),float(Pbase[i,j]),rr)
  except ValueError as ex:raise ValueError(f'Q145 drag guard cell={i} layer={j} r={rr:.12g} T={g["T"][i,j]:.12g} P={Pbase[i,j]:.12g}: {ex}') from ex
  v[i,j]=d['v'];kn[i,j]=d['Kn'];re[i,j]=d['Re'];rate[i,j]=fac[i,j]*d['v']
 return dict(radius=R,velocity=v,Kn=kn,Re=re,rate=rate,T=g['T'],pressure=Pbase,ice=I)

def override(data):
 def drag_rate(a,j,r,active):
  # Actual Q114 pressure geometry supplied by caller must be same as
  # this explicit preoperator frozen-composition state.
  np.testing.assert_array_equal(a['T'],data['T']);np.testing.assert_array_equal(a['Pi'] if j==1 else a['Pb'],data['pressure'][:,j]);return tuple(np.where(active,data[key][:,j],0.) for key in ('rate','velocity','Kn','Re'))
 return drag_rate

def release_empty(q,N):
 # The kinetic source Q138 releases mantle-free nuclei on true finite
 # exhaustion; explicit zero-ice transport residual can also leave a count
 # due to q8 floating arithmetic. No ice is changed or created here.
 I=Q.constituent(q)[:,:,2];empty=(I==0)&(N[:,:,2]>0);released=np.where(empty,N[:,:,2],0.);N=N.copy();N[:,:,0]+=released;N[:,:,2]-=released
 return N,released

def run_step(q,s,N,Ng,z,m,record,omega,*,alpha=1.,fall=True):
 q=q.copy();s=s.copy();N=N.copy();Ng=Ng.copy();dt=record[0];A=m.area
 if not np.isfinite(dt) or dt<=0 or not np.isfinite(omega) or abs(omega)>.001:raise ValueError('Q145 positive finite time and omega')
 with scoped():
  q,a,B0,J0,jg0=C.book(q,s,z,m,omega,p);q0=q.copy();s0=s.copy();N0=N.copy();Ng0=Ng.copy();N,release0=release_empty(q,N);opening=radii(q,N,z)
  q,mix,ff=C.vertical_mix(q,z,m,dt,1000.,omega,p);f=ff['mixMass'];ratio=f[:,None]/q0[:,:,0];d=N[:,0]*ratio[:,0,None]-N[:,1]*ratio[:,1,None];N[:,0]-=d;N[:,1]+=d;N,release1=release_empty(q,N);Nm=N.copy();beforefall=radii(q,N,z)
  C.drag_rate=override(beforefall);q,fallled,fl=C.vertical_fall(q,z,m,dt,3e-6,omega,fall,p);I=beforefall['ice'];frac=np.divide(fl['fallMass'],I[:,1],out=np.zeros(len(q)),where=I[:,1]>0);fallN=N[:,1,2]*frac;N[:,1,2]-=fallN;N[:,0,2]+=fallN;N,release2=release_empty(q,N);Nf=N.copy();C.drag_rate=BASE
  q,s,rad,fr=C.heat(q,s,z,m,record,omega,True,p);N,release3=release_empty(q,N);beforeground=radii(q,N,z);Nr=N.copy()
  C.drag_rate=override(beforeground);q,s,gr,fg=C.ground_exchange(q,s,z,m,dt,3e-7,3e-6,fall,omega,p);I=beforeground['ice'];frac=np.divide(fg['ice_settled'],I[:,0],out=np.zeros(len(q)),where=I[:,0]>0);settleN=N[:,0,2]*frac;N[:,0,2]-=settleN;Ng+=settleN;N,release4=release_empty(q,N);Ngpre=N.copy();C.drag_rate=BASE
  q,a,Blocal,Jlocal,jglocal=C.book(q,s,z,m,omega,p);loc=Blocal-B0;loc[:,2]-=fr['ASR']-fr['OLR']
  if np.max(abs(loc[:,:2]))>1e-8 or np.max(abs(loc[:,2]))>3e-5 or np.max(abs(loc[:,3]))>1e-2:raise ArithmeticError('full local column and surface budget')
  qlocal=q.copy();q,d=Q.step(q,z,m,dt,omega,p0=p);F=d['F'];don=np.where(F>=0,m.l[:,None],m.r[:,None]);j=np.arange(2)[None,:];fn=F[:,:,None]*N[don,j]/qlocal[don,j,0,None];N+=dt*C.q84.scat(m,-fn,fn)/A[:,None,None];N,release5=release_empty(q,N);Nh=N.copy();radii(q,N,z)
  if np.any(q[:,:,5]/(q[:,:,0]-q[:,:,5])>.01) or np.any(q[:,:,7]>1e-12):raise ValueError('Q145 inherited trace/liquid guard')
  assert np.max(abs(d['phase_delta']))<=1e-12
  frozen=q.copy();q,N,ev=K.micro(q,z,N,dt,alpha=alpha);N,release6=release_empty(q,N);ml=C.account(frozen,q,z,m,omega,p);end=radii(q,N,z)
  if np.any(N<0) or np.any(Ng<0):raise ArithmeticError('negative nuclei after actual step')
  fr.update(**ff,**fl,**fg)
  led={key+'_'+kk:v for key,ld in [('mix',mix),('fall',fallled),('rad',rad),('ground',gr)] for kk,v in ld.items()};led.update(**{'h_'+key:d[key] for key in ('F','FE','Fspecies','FJP','FJA','St','Si','work','phi','phase_delta')},**fr)
  led.update(**{'fall_'+k:v[:,1] for k,v in beforefall.items()},**{'settle_'+k:v[:,0] for k,v in beforeground.items()},**{'end_'+k:v for k,v in end.items()},N_afterMix=Nm,N_afterFall=Nf,N_afterRad=Nr,N_afterGround=Ngpre,N_preMicro=Nh,N_fall=fallN,N_settle=settleN,N_release=np.stack((release0,release1,release2,release3,release4,release5,release6)),N_faceFlux=fn,phaseWork=ml['work'],phasePhi=ml['phi'],phaseE=ml['dE'],phaseDq=ml['dq'])
  return q,s,N,Ng,led,ev,frozen
