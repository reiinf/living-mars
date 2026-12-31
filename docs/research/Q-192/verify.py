"""Independent actual checkpoint, query budget and cumulative matched trajectory audit."""
from pathlib import Path
import numpy as np,json,hashlib,math,sys
import provider as V
K=V.K;P=V.P;D=V.D;m,z,*_=K.C.q101.inputs();A=m.area.astype(np.longdouble);keys=V.KEYS;table=V.Policy()
checks=0;maxerr={};replay={};prefix='--prefix' in sys.argv;noexact='--no-exact' in sys.argv
def eq(a,b,label,atol=0.,rtol=0.):
 global checks
 a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape,(label,a.shape,b.shape)
 e=float(np.max(abs(a-b),initial=0));scale=max(1.,float(np.max(abs(b),initial=0)));assert e<=atol+rtol*scale,(label,e,atol,rtol,scale);checks+=max(1,a.size);maxerr[label]=max(e,maxerr.get(label,0.));return e
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def hh(x):return hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()
def load(meta):
 p=P/meta['file'];assert sha(p)==meta['sha256'] and p.stat().st_size==meta['bytes'];f=np.load(p,allow_pickle=False);assert set(f.files)==set(meta['arrays'])
 for k,v in meta['arrays'].items():assert hh(f[k])==v['sha256'] and list(f[k].shape)==v['shape'];global checks;checks+=f[k].size
 return f
def stock(q,s):
 b=np.stack(((q[:,:,0]-q[:,:,5]).sum(axis=1),q[:,:,5].sum(axis=1)+s[:,0],q[:,:,4].sum(axis=1)+s[:,1]+s[:,2]+K.p.g*z*(q[:,:,0].sum(axis=1)+s[:,0]),m.radius*np.cross(m.xyz[:,None,:],q[:,:,1:4])[:,:,2].sum(axis=1)+K.C.OMEGA*m.radius**2*np.sum(m.xyz[:,:2]**2,axis=1)*(q[:,:,0].sum(axis=1)+s[:,0])+s[:,3]),axis=1)
 return A@b.astype(np.longdouble)
def origins(f):
 N,U,Ng=[f[k]for k in ('N','U','Ng')];return A@(N.reshape(m.n,2,2,3).sum(axis=(1,3))+U.sum(axis=(1,3))+Ng.reshape(m.n,2,3).sum(axis=2)).astype(np.longdouble)
def independent_preheat(f):
 # Recover actual frozen q from independent component transfer plus retained
 # original q8 stage deltas. Derive per-bin counts/mass using same actual
 # opening face mix, actual pressure T and independent terminal formula.
 q=f['q0'];I=f['I0'];N=f['N0'];dt=f['record'][0]
 with K.X.K.K.scoped():
  qmix,mix,ff=K.C.vertical_mix(q,z,m,dt,1000.,K.C.OMEGA,K.p)
 ratio=ff['mixMass'][:,None]/q[:,:,0];dI=ratio[:,0,None]*I[:,0]-ratio[:,1,None]*I[:,1];dN=ratio[:,0,None]*N[:,0]-ratio[:,1,None]*N[:,1];I=I.copy();N=N.copy();I[:,0]-=dI;I[:,1]+=dI;N[:,0]-=dN;N[:,1]+=dN;qmix,_=K.sync(qmix,I);_,g=K.K138.geom(qmix,z,K.p);T=g['T'];Pa=np.column_stack((g['Pb'],g['Pi']));_,fac,_,_=K.C.geometry_factors(g)
 rr=K.radius(I,N);rate=np.zeros_like(I[:,1])
 for c,k in np.argwhere(I[:,1]>0):rate[c,k]=V.D179.drag(float(T[c,1]),float(Pa[c,1]),float(rr[c,1,k]))['v']*fac[c,1]
 fract=-np.expm1(-rate*dt);fi=I[:,1]*fract;fn=N[:,1]*fract;I[:,0]+=fi;I[:,1]-=fi;N[:,0]+=fn;N[:,1]-=fn
 qf=q+f['mix_dq']+f['fall_dq'];qf,_=K.sync(qf,I);return qf,I,N
def query_audit(q,info,mode):
 x=q['coords'];codes=info['codes'];assert len(x)==info['positiveCohorts'];assert len(q['colhash'])==info['columns'];assert len(set(q['colhash']))==len(q['colhash']);assert x.shape[1]==8
 kinds={};bound=0.;large=[]
 for col in range(len(q['colhash'])):
  remain=V.tab.BUDGET;rows=x[x[:,0]==col];assert len(rows)>0 and len(set((a[4],a[5])for a in rows))==len(rows)
  for a in rows:
   i,T,r,area,j,k,code,cost=a;kind=codes[int(code)];assert 160<=T<=270 and .8<=r<=250 and area>0 and 0<=j<2 and 0<=k<6
   if mode=='exact':
    assert kind=='exact' and cost==0
   else:
    M,why,charge,cell=table.lookup(T,r,area,remain,mode)
    if M is None:assert kind==('exact-'+why if why!='exact' else 'exact') and cost==0
    else:
     assert kind==why and charge==cost;assert V.tab.passive(M);remain-=cost
     rowidx=np.flatnonzero(np.all(x==a,axis=1));assert len(rowidx)==1;assert q['momenthash'][rowidx[0]].decode()==V.digest(M)
   kinds[kind]=kinds.get(kind,0)+1
   if r>100:
    large.append((r,area,kind));assert kind!='empirical';assert kind.startswith('exact') if area*V.tab.UPPER>V.tab.BUDGET else True
  eq(np.array(V.tab.BUDGET-remain),np.array(q['budget'][col]),'per-column independently recomputed budget',atol=1e-18);bound=max(bound,V.tab.BUDGET-remain)
 assert kinds==info['kinds'];return dict(queries=len(x),maxBudget=bound,large=large)
def stage_input_audit(sample,query):
 q,I,N=independent_preheat(sample);T=K.K138.geom(q,z,K.p)[1]['T'];rr=K.radius(I,N);pos=I>0
 # Recover independently every positive actual query by sorted (T,r,area,l,k).
 # No hash dependence on rounding of q8 stage additions.
 want=[]
 for c,l,k in np.argwhere(pos):
  r=float(rr[c,l,k]*1e6);want.append([float(T[c,l]),r,float(N[c,l,k]*math.pi*(r*1e-6)**2),l,k])
 got=query['coords'][:,1:6];want=np.array(want);assert len(want)==len(got)
 # Coordinates sorting by r, layer, bin robust to ulp T at fixed source.
 ix=np.lexsort((want[:,0],want[:,2],want[:,1],want[:,3],want[:,4]));jx=np.lexsort((got[:,0],got[:,2],got[:,1],got[:,3],got[:,4]));eq(want[ix],got[jx],'actual positive preheat cohort coordinate/area',atol=1e-10,rtol=5e-14)
 return len(want)
def radiative_audit(sample,query,info,mode):
 # Independent exact legacy or Q167 extended direct moments for every bin
 # of actual significant >100um column, with unchanged accepted table
 # lookup for qualifying bins; independent passive Q167 adding.
 q,I,N=independent_preheat(sample);T=K.K138.geom(q,z,K.p)[1]['T'];rr=K.radius(I,N);c=int(np.argmax(rr.max(axis=(1,2))));Ts,_,_=K.C.ground.surface_decode(sample['s0'],K.p,K.C.CS,K.C.CD);S=K.C.q101.q83.sun(m,sample['record']);la=np.degrees(np.arcsin(m.xyz[c,2]));alb=.2 if la>=50 else .3 if la<=-50 else .23;mom=np.zeros((2,37,3));remain=V.tab.BUDGET;coords=query['coords'];codes=info['codes'];expected=[]
 for l,k in np.argwhere(I[c]>0):
  r=float(rr[c,l,k]*1e6);t=float(T[c,l]);aa=float(N[c,l,k]*math.pi*(r*1e-6)**2)
  # Match coordinate to actual query; use full recorded coordinates when
  # independently reconstructed temperature differs by a floating ULP.
  ix=np.flatnonzero((coords[:,4]==l)&(coords[:,5]==k)&(np.isclose(coords[:,1],t,atol=1e-11,rtol=1e-14))&(np.isclose(coords[:,2],r,atol=1e-11,rtol=1e-14))&(np.isclose(coords[:,3],aa,atol=1e-30,rtol=1e-13)))
  assert len(ix)==1,(c,l,k,len(ix));i=int(ix[0]);col,tt,rrr,area,j,kk,code,cost=coords[i];kind=codes[int(code)];expected.append(int(col))
  if kind.startswith('exact'):
   props=K.O.properties(tt,rrr) if rrr<=100 else K.L.properties(tt,rrr);M=np.vstack(props)
  else:M,why,charge,_=table.lookup(tt,rrr,area,remain,mode);assert why==kind and charge==cost;remain-=cost
  assert V.digest(M)==query['momenthash'][i].decode(),(mode,c,l,k,kind);mom[l]+=area*M
 assert len(set(expected))==1;col=expected[0]
 flux=K.L.flux_moments(float(Ts[c]),T[c],q[c],mom,float(S[c]),float(S[c]/sample['record'][3]),alb)
 err=eq(flux,query['flux'][col],'independent actual significant large-column flux',atol=1e-8);eq(mom[:,0,0],query['tau'][col],'independent actual significant large-column depth',atol=1e-10)
 return dict(cell=c,maxRadius=float(rr[c].max()),bins=len(expected),maxFluxError=err,maxTau=float(mom[:,0,0].max()))
src=D/'Q-186/event-state-00.npz';f0=np.load(src);b0=stock(f0['q'],f0['s']);n0=origins(f0);cases={};data={};Q={};output={};source0=np.load(D/'Q-186/event-first.npz');assert all(np.array_equal(source0[k],f0[k])for k in keys)
for mode in ('coarse','refined'):
 path=P/(mode+'.json')
 if not path.exists():raise RuntimeError('missing '+mode)
 r=json.load(open(path));assert (r['status']=='complete' or (prefix and mode=='refined')) and r['sourceSHA']==sha(src) and r['oldFirstSHA']==sha(D/'Q-186/event-first.npz');cases[mode]=r;data[mode]=[];Q[mode]=[];output[mode]=[]
 prev=f0;lab=np.zeros((m.n,5))
 for j,row in enumerate(r['steps']):
  state=load(row['state']);query=load(row['query']);assert row['time']==24400+r['dt']*(j+1) and row['reverse']==False;assert max(row['bookResidual'])<2e-10 and max(row['originResidual'])<2e-12
  for k in keys:assert hh(state[k])==row['digests'][k]
  b=stock(state['q'],state['s']);err=(b-b0-np.array([0,0,row['toa'],row['terrain']],np.longdouble))/np.maximum(1,abs(b0));nr=(origins(state)-n0)/np.maximum(1,abs(n0));assert np.max(abs(err))<2e-10 and np.max(abs(nr))<2e-12
  assert np.min(state['I'])>=0 and np.min(state['N'])>=0 and np.min(state['U'])>=0 and np.min(state['Ng'])>=0
  eq(state['q'][:,:,5]-state['q'][:,:,6],state['I'].sum(axis=2),'explicit mantle q8 representation',atol=1e-14)
  # Independently audit all end-stage positive radius force records, exact
  # old Q155 overlap or strict Q179 continuum extension. Do not relax optics.
  old=K.X.D155.drag
  try:K.X.D155.drag=V.D179.drag;g=K.validate(state['q'],state['I'],state['N'],z,True)
  finally:K.X.D155.drag=old
  assert np.max(g['Re'])<45 and np.max(g['KnD'])<=1 and np.max(g['Ma'])<.1
  drag=row['timing']['drag'];assert drag['calls']==drag['legacy']+drag['extended'] and drag['maxForceRelative']<2e-13
  for T,Pb,radius,v,R,Ma,Kn,e in drag['extensionRows']:
   assert Kn<.01 and R<45 and Ma<.1 and abs(e)<2e-13
   d=V.D179.drag(T,Pb,radius);assert d.get('domain')=='Q179 continuum extension';eq(np.array(v),np.array(d['v']),'extension exact recorded force')
  # Stratified actual endpoint force parity test, all extended and 16
  # representative legacy states; independent Re-space terminal root.
  pos=np.argwhere(state['I']>0);pick=set(tuple(x)for x in pos[np.linspace(0,len(pos)-1,min(16,len(pos)),dtype=int)]) if len(pos)else set()
  pick.update(tuple(x)for x in np.argwhere((g['Re']>10)|(g['Ma']>.01)))
  for c,l,k in sorted(pick):
   T=float(g['T'][c,l]);Pb=float(g['P'][c,l]);radius=float(g['r'][c,l,k]);d=V.D179.drag(T,Pb,radius)
   try:base=V.D155(T,Pb,radius)
   except ValueError:assert d.get('domain')=='Q179 continuum extension'
   else:assert base==d
   from scipy.optimize import brentq
   a=d['rho']*2*radius/d['mu'];C=d['slip'];F=d['Fg'];mu=d['mu'];dia=2*radius
   R0=brentq(lambda R:3*np.pi*mu*dia*(R/a)*(1+.15*R**.687)/C-F,0.,max(45.,d['Re']*2),xtol=1e-14)
   eq(np.array(R0/a),np.array(d['v']),'independent terminal force Re root',atol=2e-12)
  checks+=len(pick)
  qa=query_audit(query,row['info'],'hybrid');output[mode].append(dict(time=row['time'],globalBookResidual=np.asarray(err,float).tolist(),originResidual=np.asarray(nr,float).tolist(),query=qa))
  if j==0:
   sm=load(row['sample']);assert all(np.array_equal(sm[k+'0'],prev[k])for k in keys);assert all(np.array_equal(sm[k],state[k])for k in keys);stage_input_audit(sm,query);output[mode][-1]['independentOpticalRow']=radiative_audit(sm,query,row['info'],'hybrid')
  if j==len(r['steps'])-1 :
   sm=load(r['latestSample']);assert all(np.array_equal(sm[k+'0'],prev[k])for k in keys);assert all(np.array_equal(sm[k],state[k])for k in keys);stage_input_audit(sm,query)
  lin=load(row['lineageArchive'])['line'];pre,arrival,dep,evap,end=lin[:,:5].T;eq(pre,prev['s'][:,0],'lineage actual prior surface');eq(end,state['s'][:,0],'lineage actual ending surface');eq(end,pre+arrival+dep-evap,'actual ground water transfer',atol=1e-10);assert np.all((dep==0)|(evap==0)) and np.all(evap<=pre+arrival+1e-12)
  # Recompute per-cell chronological lower/upper label interval, and
  # independent conditional perfectly mixed reservoir sensitivity.
  for c in range(m.n):
   xx=float(arrival[c]);e=float(evap[c]);W=float(pre[c]+xx)
   lab[c,:4]+=xx
   if e>0:lab[c,1]=max(0.,lab[c,1]-e);lab[c,2]=min(lab[c,2],max(0.,W-e));lab[c,3]=lab[c,3]*(1-e/W) if W>0 else 0.;lab[c,4]+=e
  eq(lab,lin[:,5:],'independently chronological lineage label',atol=1e-14)
  assert np.all(lab[:,1]<=lab[:,3]+1e-12) and np.all(lab[:,3]<=lab[:,2]+1e-12) and np.all(lab[:,2]<=end+1e-12)
  for kk,ii in [('arrival',0),('lower',1),('upper',2),('mixed',3),('evaporated',4)]:eq(np.array(float(A@lab[:,ii].astype(np.longdouble))),np.array(row['lineage'][kk]),'reported lineage global '+kk,atol=1e-4,rtol=1e-14)
  if j==0 or j==len(r['steps'])-1 and not (prefix and mode=='refined'):
   sm=load(row['sample'] if j==0 else r['latestSample']);eq(sm['groundCohortI'].sum(axis=1),arrival,'actual sampled finite ground arrival');eq(sm['deposited'],dep,'actual sampled vapour deposited');eq(sm['evaporated'],evap,'actual sampled vapour evaporated')
  prev=state;data[mode].append(state);Q[mode].append(query)
 print('verified',mode,len(r['steps']),flush=True)
# Both controls use identical opening states but actual forcing/time evolution
# differs between 200 and 2x100. Only common accepted horizon compared.
def phase_sample(f):
 global checks
 Ipre=f['I']-f['phaseChange'];Np=f['N']+f['phaseRelease']-f['phaseBorn'];Up=f['U'].copy();Up[:,:,:,0]-=f['phaseRelease'].reshape(m.n,2,2,3).sum(axis=3);Up[:,:,:,0]+=f['phaseBorn'].reshape(m.n,2,2,3).sum(axis=3)
 eq(f['frozen'][:,:,5]-f['frozen'][:,:,6],Ipre.sum(axis=2),'reconstructed shared phase opening mantle',atol=2e-14)
 eq(f['frozen'][:,:,:6],f['q'][:,:,:6],'actual phase fixed finite H dry W momentum')
 o0=Np.reshape(m.n,2,2,3).sum(axis=(1,3))+Up.sum(axis=(1,3));o1=f['N'].reshape(m.n,2,2,3).sum(axis=(1,3))+f['U'].sum(axis=(1,3));eq(o0,o1,'phase local origin count',atol=1e-8,rtol=2e-14)
 ev=f['phaseEventTime'];r=f['phaseRelease'];eq(f['phaseGrowGross']-f['phaseSublimGross'],f['phaseChange'],'gross finite phase increments',atol=2e-14);assert np.array_equal(ev>=0,r>0);assert np.all((ev<0)|((ev<=f['record'][0])&(f['N']==0)&(f['I']==0)));checks+=ev.size
 return dict(events=int(np.count_nonzero(ev>=0)),positiveOpeningEvents=int(np.count_nonzero((ev>=0)&(Ipre>0))),minEvent=float(ev[ev>=0].min()) if np.any(ev>=0) else None,maxEvent=float(ev.max()) if np.any(ev>=0)else None)
phaseProbe={}
for name in ('coarse','refined'):
 r=cases[name];phaseProbe[name+'First']=phase_sample(load(r['steps'][0]['sample']))
 if len(r['steps'])>1 and not prefix:phaseProbe[name+'Last']=phase_sample(load(r['latestSample']))
matched=[];pair=dict(phase=phaseProbe,comparison='actual same-start common accepted duration only; no convergence theorem')
if cases['coarse']['steps'][-1]['time']==cases['refined']['steps'][-1]['time']:
 a,b=data['coarse'][-1],data['refined'][-1];field={}
 for k in keys:
  d=float(np.max(abs(a[k]-b[k])));scale=max(1e-30,float(np.max(abs(a[k]))));field[k]=dict(abs=d,relativeToMax=d/scale,bitwise=np.array_equal(a[k],b[k]))
 ea=cases['coarse']['steps'][-1];eb=cases['refined']['steps'][-1]
 matched.append(dict(time=ea['time'],fields=field,iceRelative=eb['airIce']/ea['airIce']-1,settledRelative=eb['settled']/ea['settled']-1,settledDelta=eb['settled']-ea['settled'],groundWaterDelta=eb['groundWater']-ea['groundWater'],toaDelta=eb['toa']-ea['toa'],coarseLineage=ea['lineage'],refinedLineage=eb['lineage'],coarseBirth=sum(x['lineage']['activatedCount']for x in cases['coarse']['steps']),refinedBirth=sum(x['lineage']['activatedCount']for x in cases['refined']['steps'])))
out=dict(checks=checks,maxErrors=maxerr,actualStages=output,matchedPhysicalAudit=pair,matchedTrajectory=matched,sourceSHA={str(p.relative_to(D)):sha(p)for p in (P/'provider.py',P/'run.py',P/'verify.py',D/'Q-168/cohorts.py',D/'Q-185/model.py',D/'Q-186/phase_event.py',D/'Q-178/accelerator.py',D/'Q-179/model.py',D/'Q-172/table.py',D/'Q-172/table.npz',D/'Q-167/model.py',D/'Q-155/model.py')})
(P/('verification-prefix.json' if prefix else 'verification.json')).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print('PASS',checks,pair,flush=True)
