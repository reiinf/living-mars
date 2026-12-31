"""Independent output replay: retained+incoming constituent packets, dry energy
scatter and common-pressure geometry, actual archived MOLA face pair."""
from pathlib import Path
import json,numpy as np,hashlib
import model
P=Path(__file__).resolve().parent;D=P.parent
J=json.loads((P/'results.json').read_text());S=json.loads((D/'Q-103/snapshots.json').read_text());ld=np.longdouble
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest();count=0;worst={}
def check(ok):
 global count
 count+=1
 if not np.all(ok):raise AssertionError(f'check {count}')
def err(key,a,b,tol,denom=1.):
 e=float(np.max(abs(np.asarray(a,ld)-np.asarray(b,ld))/np.maximum(np.asarray(denom,ld),1e-300)))
 worst[key]=max(worst.get(key,0.),e);check(e<tol)
def archive(o):
 f=P/o['name'];check(f.stat().st_size==o['bytes']<800000);check(sha(f)==o['sha256']);return np.load(f,allow_pickle=False)
for k,h in J['inputs'].items():check(sha(D/k)==h)
check(sha(P/'model.py')==J['modelSha'])
g=ld('3.71');omega=ld('7.088e-5');radius=ld('3396190')
pair=None
for j,c in enumerate(J['cases']):
 X=archive(c['archive']);F=archive(c['fluxArchive']);st=archive(c['stageArchive'])
 A=X['area'].astype(ld);xyz=X['xyz'].astype(ld);z=X['z'].astype(ld);C0=X['C0'].astype(ld);Cn=X['C'].astype(ld)
 R=np.array(c['Ri'],ld);Cp=np.array(c['cpi'],ld)
 l,r=X['edges'].astype(int).T
 def hydro(C,T,u):
  s=C.sum(-1);Rk=C@R;cap=C@Cp;pb=g*s.sum(1);pi=g*s[:,1];h=Rk[:,0]/s[:,0]/g*T[:,0]*np.log(pb/pi)
  E=cap*T+.5*s*np.sum(u*u,axis=2)+g*z[:,None]*s+np.column_stack((-pi*h,pi*h))
  Jabs=omega*radius**2*(1-xyz[:,2,None]**2)*s+radius*s*(xyz[:,0,None]*u[:,:,1]-xyz[:,1,None]*u[:,:,0])
  return s,E,Jabs
 s0,E0,J0=hydro(C0,X['T0'].astype(ld),X['u0'].astype(ld));s1,E1,J1=hydro(Cn,X['T'].astype(ld),X['u'].astype(ld))
 check(np.all(C0>=0) and np.all(Cn>=0) and np.all(Cn[...,5]==0))
 book0=np.sum(A[:,None,None]*C0,axis=0,dtype=ld);book1=np.sum(A[:,None,None]*Cn,axis=0,dtype=ld)
 canon=np.array([v['kgM2'] for v in S['snapshots'][c['index']]['drySpecies'].values()],ld)*A.sum()
 err('canonicalSpecies',book0.sum(0),canon,1e-13,np.maximum(1,canon))
 err('globalLayerSpecies',book1,book0,1e-13,np.maximum(1,book0))
 # Replay *different* retain/incoming operator from actual archived F, no reliance
 # on model.step or Q113 split_once for oracle. Each species packet is bounded.
 C=C0.copy();E=E0.copy();W=np.zeros(len(A),ld)
 for k,dt in enumerate(F['dt']):
  mass=F['F'][k].astype(ld);Fi=F['Fi'][k].astype(ld);dt=ld(dt)
  don=np.where(mass>=0,l[:,None],r[:,None]);rec=np.where(mass>=0,r[:,None],l[:,None]);lay=np.arange(2)[None,:]
  stocks=A[:,None,None]*C;packet=abs(mass[...,None])*dt*C[don,lay]/C[don,lay].sum(-1,keepdims=True)
  retained=stocks.copy();incoming=np.zeros_like(stocks)
  np.add.at(retained,(don,lay),-packet);np.add.at(incoming,(rec,lay),packet)
  check(np.min(retained)>=0);err('faceConstituent',np.sign(mass[...,None])*packet,dt*Fi,1e-12,np.maximum(1,abs(dt*Fi)))
  C=(retained+incoming)/A[:,None,None]
  err('stageMass',C.sum(-1),st['sigmaSteps'][k],1e-13,st['sigmaSteps'][k])
  # Energy face directly from actual FE. Internal moving work must cancel
  # between layers of the same cell, independently of total global balance.
  fe=F['FE'][k].astype(ld)*dt;flux=np.zeros_like(E);np.add.at(flux,l,-fe);np.add.at(flux,r,fe)
  En=st['energySteps'][k].astype(ld);delta=En-E-flux/A[:,None];err('pairedWork',delta.sum(1),0,1e-12,np.sum(abs(En),axis=1));W+=delta[:,1];E=En
  if j==2 and k==len(F['dt'])-1:
   e,pick=np.unravel_index(np.argmax(abs(mass)),mass.shape);d=int(don[e,pick]);v=int(rec[e,pick]);pk=packet[e,pick];before=stocks[d,pick];recv=stocks[v,pick]
   # Isolate single actual edge packet, ignore other edges only in pair audit.
   dpost=before-pk;rpost=recv+pk
   check(np.min(dpost)>=0);err('actualPairSpecies',dpost+rpost,before+recv,1e-13,np.maximum(1,before+recv))
   err('actualPairEnergy',(-fe[e,pick])+fe[e,pick],0,1e-14)
   pair=dict(edge=int(e),layer=int(pick),donor=d,receiver=v,dtSeconds=float(dt),signedKgPerSecond=float(mass[e,pick]),totalPacketKg=float(pk.sum()),packetBySpeciesKg=np.asarray(pk,float).tolist(),signedEnergyPacketJ=float(fe[e,pick]),fractionDonor=float(pk.sum()/before.sum()),heightsM=[float(z[d]),float(z[v])])
 err('stageReplay',C,Cn,1e-13,np.maximum(1,Cn));err('totalWork',W,X['work'],1e-12,np.maximum(1e8,abs(X['work'])))
 escale=A@np.sum(abs(E0),axis=1);jscale=np.max(abs(A@J0))
 err('localFinalE',E,E1,1e-12,np.maximum(1,abs(E1)))
 err('actualLayerE',A@(E1-E0),np.array([-A@X['work'],A@X['work']]),1e-13,escale)
 err('globalE',A@np.sum(E1-E0,axis=1),0,1e-13,escale)
 torque=np.array(c['torque'],ld);dj=A@(J1-J0);err('absoluteJ',dj,torque.sum(0),1e-13,jscale)
 err('inertial',A@np.sum(E1-E0,axis=1)+omega*dj.sum(),omega*torque[0].sum(),1e-13,escale+abs(omega*(A@J0).sum()))
 err('interfaceTorque',torque[1].sum(),0,1e-13,max(1,abs(torque[1,0])))
 err('rms',np.sqrt(A@np.sum(X['u'].astype(ld)**2,axis=2)/A.sum()),c['finalWindRMS'],1e-12)
 if c['mode']=='uniform' or c['mode']=='hetero-balancedRT':check(max(c['finalWindRMS'])<1e-9)
 elif c['mode']=='hetero-fixedT':check(max(c['finalWindRMS'])>1e-3)
 if c['parity'] is not None:check(max(c['parity'].values())<1e-8)
# Actual guard tests independent of archived trajectories.
r,x,z,s,T,u,*_=model.q109.setup(8,5000.);C=s[:,:,None]*x['massFraction'];guards=0
for bad,Tbad,dt in [(C.copy(),T.copy(),-1.),(C.copy(),T.copy(),1e9),(C.copy(),T*0+400.,100.),(C.copy(),T.copy(),100.)]:
 if guards==3:bad[...,5]=1e-8
 try:model.step(bad,Tbad,u,z,model.q109.m,dt)
 except ValueError:guards+=1
 else:check(False)
check(guards==4 and pair is not None)
out=dict(checks=count,maxResiduals=worst,actualMolaPair=pair,strictRejected=guards)
(P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2))
