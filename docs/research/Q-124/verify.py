"""Independent raw state/flux books, exact source replay, held-out actual scope and guards."""
import run as r,accelerated as opt
from pathlib import Path
import hashlib,json,dataclasses
import numpy as np
m=opt.coupled;P=Path(__file__).resolve().parent;D=P.parent
report=json.loads((P/'results.json').read_text());count=0;worst={}
def ck(v,name):
 global count
 assert v,name;count+=1

def err(a,b,tol,k):
 v=float(np.max(abs(np.asarray(a)-np.asarray(b)),initial=0));worst[k]=max(worst.get(k,0.),v);ck(v<=tol,(k,v,tol))
def exact(a,b,k):ck(r.bits(a,b),k)
def sp(q):return np.stack((q[:,:,0]-q[:,:,5],q[:,:,6],np.maximum(q[:,:,5]-q[:,:,6]-q[:,:,7],0.),q[:,:,7]),axis=2)

def independent_book(q,s,T,z,xyz,mesh,omega):
 sig=q[:,:,0];d=sig-q[:,:,5];v=q[:,:,6];pi=m.G*sig[:,1];pb=m.G*sig.sum(axis=1)
 h=(m.p.R*d[:,0]+m.p.Rv*v[:,0])*T[:,0]/(m.G*sig[:,0])*np.log(pb/pi)
 E=q[:,:,4]+m.G*z[:,None]*sig+np.column_stack((-pi*h,pi*h))
 # Cartesian axis cross product and co-rotating planetary lever arm.
 rel=np.cross(xyz[:,None,:],q[:,:,1:4])[:,:,2]*mesh.radius
 lever=np.sum(xyz[:,:2]**2,axis=1)*omega*mesh.radius**2
 J=rel+lever[:,None]*sig;Jg=lever*s[:,0]+s[:,3]
 book=np.column_stack((d.sum(axis=1),q[:,:,5].sum(axis=1)+s[:,0],E.sum(axis=1)+s[:,1]+s[:,2]+m.G*z*s[:,0],J.sum(axis=1)+Jg))
 return h,pi,E,J,Jg,book

for f,h in report['sourceSHA'].items():ck(r.sha((D/f).read_bytes())==h,'source hash')
for name,v in report['cases'].items():
 for rec in v['archive']:
  pp=P/rec['name'];ck(pp.stat().st_size==rec['size'] and rec['size']<800000 and r.sha(pp.read_bytes())==rec['sha256'],'archive file hash')
  with np.load(pp,allow_pickle=False) as f:
   ck(set(f.files)==set(rec['arrays']),'archive field set')
   for k,a in rec['arrays'].items():ck(list(f[k].shape)==a['shape'] and r.sha(f[k].tobytes())==a['sha256'],'archive array hash')
 for f,h in v['original_Q114_archive'].items():ck(r.sha((D/'Q-114'/f).read_bytes())==h,'prior raw archive hash')
 init,records,omega,opts=r.initialize(v['config']);mesh=init[3];p0=init[4];A=mesh.area;la=A.astype(np.longdouble);z=init[2];xyz=mesh.xyz
 with np.load(P/(name+'-cumulative.npz'),allow_pickle=False) as b,np.load(D/'Q-114'/(name+'-cumulative.npz'),allow_pickle=False) as upstream:
  for k in b.files:
   if k!='packet':exact(b[k],upstream[k],('original cumulative',k))
  B=[]
  for side in ('initial','final'):
   q=b[side+'_q'];s=b[side+'_s'];T=b[side+'_T'];h,pi,E,J,Jg,book=independent_book(q,s,T,z,xyz,mesh,omega);B.append(np.sum(la[:,None]*book,axis=0,dtype=np.longdouble))
   err(sp(q),b[side+'_species'],1e-12,'independent constituents');err(pi,b[side+'_Pi'],1e-12,'independent Pi');err(h,b[side+'_h'],1e-10,'independent h');err(E,b[side+'_E'],3e-7,'independent E');err(J/(q[:,:,0]*mesh.radius*400.),b[side+'_J']/(q[:,:,0]*mesh.radius*400.),2e-15,'independent J');err(Jg,b[side+'_groundJ'],1e-4,'independent ground J');err(book[:,:2],b[side+'_book'][:,:2],1e-12,'finite stocks');ck(np.min(sp(q))>=0 and np.all(T>=155) and np.all(T<=310),'bounded atmosphere')
  delta=B[1]-B[0];delta[2]-=la@(b['I_ASR']-b['I_OLR']);delta[3]-=b['I_h_St'].sum(dtype=np.longdouble);denom=[abs(B[0][0]),max(1.,abs(B[0][1])),abs(B[0][2]),abs(B[0][0])*mesh.radius*400.]
  err(delta/denom,0.,2e-11,'independent whole air+ground ledger')
  err((delta[2]+omega*delta[3])/(B[0][2]+omega*B[0][3]),0.,2e-11,'independent inertial ledger')
  q=b['final_q'];s=b['final_s'];T=b['final_T'];u=q[:,:,1:4]/q[:,:,0,None];Ts=opt.BASE_DECODE(s,p0,m.CS,m.CD)[0]
  pp=np.column_stack((T,Ts,b['final_Pi'],b['final_h'],q[:,:,5].sum(axis=1),sp(q)[:,:,2:].sum(axis=(1,2)),s[:,0],np.sqrt(np.sum(u*u,axis=2)),s[:,3]))
  # The first column moisture sum may differ in dependent-expression order;
  # exact packet convention uses explicit conserved phase sum, not a new W.
  pp[:,5]=sp(q)[:,:,1:].sum(axis=(1,2));exact(pp,b['packet'],'lossless view')
  ck(pp.nbytes==v['snapshot']['bytes'] and r.sha(pp.tobytes())==v['snapshot']['sha256'],'snapshot byte count')
  if name=='source_off':ck(np.count_nonzero(q[:,:,5])==0,'zero atmospheric water')
 with np.load(P/(name+'-last-stage.npz'),allow_pickle=False) as a,np.load(D/'Q-114'/(name+'-stage1.npz'),allow_pickle=False) as upstream:
  for k in a.files:
   if not k.startswith('diag_'):exact(a[k],upstream[k],('original stage',k))
  h=float(a['record'][0]);before=a['pre_q'];after=a['post_q'];local=a['qlocal'];pred=before.copy()
  # Actual local conserved change in every q8 field from four separate subledgers.
  for k in ('mix','fall','rad','ground'):pred+=a[k+'_dq']
  err(pred,local,1e-6,'local q8 book')
  err(a['post_s'][:,0]-a['pre_s'][:,0],a['ice_settled']+a['liquid_settled']+a['deposited']-a['evaporated'],1e-12,'surface water transfer')
  err(a['post_s'][:,1]-a['pre_s'][:,1],a['surfaceHeat']+a['condensate_energy']+a['vapour_energy'],1e-7,'surface enthalpy transfer')
  err(a['post_s'][:,2]-a['pre_s'][:,2],a['deepHeat'],1e-7,'deep enthalpy transfer')
  dq=sp(after)-sp(local)-a['h_phase_delta'];face=np.zeros_like(dq);np.add.at(face,mesh.l,-a['h_Fspecies']);np.add.at(face,mesh.r,a['h_Fspecies']);err(dq,h*face/A[:,None,None],2e-12,'shared spherical finite phase flux')
  _,geo=m.q108.geometry(local,z,p0)
  product=geo['Pi']*geo['h']-a['pre_Pi']*a['pre_h']
  work=sum(a[k+'_work']+a[k+'_phi'] for k in ('mix','fall','rad','ground'))
  err(product,work,4e-6,'local paired pressure product')
  err(a['post_Pi']*a['post_h']-geo['Pi']*geo['h'],a['h_work']+a['h_phi'],4e-6,'horizontal paired pressure product')
 # Replay optimized real path, not archive comparison alone.
 with opt.exact_session(p0):candidate=r.trajectory(init,records,omega,opts,save=True)
 ck(candidate['hashes']==v['stageHashes'] and candidate['finalSHA']==v['finalSHA'],'complete actual replay')
 for method,rows in v['timings'].items():
  ck(len(rows)==3,'triplicate')
  for k in ('total_cpu_s','step_cpu_s','wall_s'):
   ck(min(a[k]for a in rows)>0,'positive times');err(np.median([a[k]for a in rows]),v['medians'][method][k],1e-15,'median')
 err(v['medians']['candidate']['total_cpu_s']/v['medians']['baseline']['total_cpu_s'],v['total_ratio'],1e-15,'paired ratio')
# Independent actual mixed seeded run, different parameters, no phase assumptions.
cfg=dict(scenario='cold_surface',seconds=211.,dt=73.,omega=-5.7e-5,seed=(.19,.28),eps=-.0021,datum=42000.,zoff=100000.,K=432.1,r=2.7e-6)
init,recs,omega,opts=r.initialize(cfg);p0=init[4];base=r.trajectory(init,recs,omega,opts,save=True)
with opt.exact_session(p0,probe=True) as calls:
 cand=r.trajectory(init,recs,omega,opts,save=True)
r.check_match(base,cand);ck(max(cand['rowResidual'])<2e-11,'heldout actual balance')
# Exact surface scalar guards and invalid/fallback controls. Include warm, cold,
# triple, zero stock, duplicate rows and altered effective g/href/cpv.
mesh=init[3];N=32;rng=np.random.default_rng(124);F=rng.uniform(.001,2.,N);F[::5]=0.;T=rng.uniform(157.,308.,N);T[::4]=273.16;T[1:3]=[155.,310.];F[2:4]=F[0:2];T[2:4]=T[0:2]
from types import SimpleNamespace
small=SimpleNamespace(n=N,xyz=mesh.xyz[:N],area=mesh.area[:N],radius=mesh.radius)
params=[p0,dataclasses.replace(p0,g=7.1),dataclasses.replace(p0,href=-123.),dataclasses.replace(p0,cpv=p0.cpv+10.)]
ss=[opt.ground.surface_state(F,T,T,small,p,m.CS,m.CD)for p in params]
expected=[opt.BASE_DECODE(s,p,m.CS,m.CD)for s,p in zip(ss,params)]
with opt.exact_session(p0,probe=True) as surfacecalls:
 for rep in range(3):
  for s,p,expect in zip(ss,params,expected):
   got=opt.ground.surface_decode(s,p,m.CS,m.CD)
   for a,b in zip(got,expect):exact(a,b,'heldout exact scalar surface')
 ck(surfacecalls['offsetFallback']>0 and surfacecalls['surfaceHits']>0 and surfacecalls['surfaceMisses']>0,'finite cache fallback')
 try:
  with opt.exact_session(p0):pass
 except RuntimeError:ck(True,'nested prohibited')
 else:raise AssertionError('nested accepted')
 malformed=[ss[0].copy(),ss[0].copy(),ss[0].copy()];malformed[0][0,0]=-1.;malformed[1][0,1]=1e20;malformed[2][0,2]=0.
 for s in malformed:
  try:opt.BASE_DECODE(s,p0,m.CS,m.CD)
  except ValueError as e:msg=str(e)
  else:raise AssertionError('baseline guard omitted')
  try:opt.ground.surface_decode(s,p0,m.CS,m.CD)
  except ValueError as e:ck(str(e)==msg,'same invalid input guard')
  else:raise AssertionError('optimized guard omitted')
ck(opt.ground.surface_decode is opt.BASE_DECODE and opt.m.step is opt.BASE_STEP and opt.m.geometry is opt.BASE_GEOMETRY and opt.m.th.equilibrium is opt.BASE_EQ and opt.PARAMS.vapour_offset is opt.BASE_OFFSET,'scope restored')
try:
 with opt.exact_session(p0):raise RuntimeError('sentinel')
except RuntimeError as e:ck(str(e)=='sentinel','scope error')
ck(opt.ground.surface_decode is opt.BASE_DECODE and opt.m.th.equilibrium is opt.BASE_EQ,'restore after exception')
f=dict(checks=count,maxResiduals=worst,heldoutActual=dict(config=cfg,stageHashes=cand['hashes'],globalResidual=cand['rowResidual'],probe=calls),heldoutSurfaceRows=N*len(params),heldoutSurfaceRepetitions=3,surfaceProbe=surfacecalls,scope='Independent archive and actual replay; no live runtime/IX')
(P/'verification.json').write_text(json.dumps(f,indent=2,allow_nan=False)+'\n');print(count,worst,cand['rowResidual'],surfacecalls)
