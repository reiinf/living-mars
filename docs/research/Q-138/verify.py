"""Independent packet/temperature/phase verification of actual Q138 archives."""
from pathlib import Path
import hashlib,json,numpy as np
import kinetics as K
P=Path(__file__).resolve().parent;D=P.parent
m,z,*_=K.C.q101.inputs();A=m.area
checks=0;maxerr={};replays=[];birth=[];guard=[];matched=[]
def check(a,b,label,atol=0.,rtol=0.):
 global checks
 a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape,(label,a.shape,b.shape);e=float(np.max(abs(a-b))) if a.size else 0.;scale=max(1.,float(np.max(abs(b)))) if b.size else 1.;assert e<=atol+rtol*scale,(label,e,atol,rtol,scale);checks+=max(1,a.size);maxerr[label]=max(e,maxerr.get(label,0.))
def sha(x):return hashlib.sha256(x.read_bytes()).hexdigest()
def species(q):return np.stack((q[:,:,0]-q[:,:,5],q[:,:,6],q[:,:,5]-q[:,:,6]-q[:,:,7],q[:,:,7]),axis=2)
def independent_geo(q):
 s,W,V,L=q[:,:,0],q[:,:,5],q[:,:,6],q[:,:,7];D=s-W;I=W-V-L;H=q[:,:,4]-.5*np.sum(q[:,:,1:4]**2,axis=2)/s;T=(H-W*(K.p.vapour_offset+K.p.href))/(K.p.cp*D+K.p.cpv*W)
 for c,l in np.argwhere(I>0):T[c,l]=K.M.temp(float(H[c,l]),float(D[c,l]),float(W[c,l]),float(I[c,l]))
 Pb=K.G*s.sum(axis=1);Pi=K.G*s[:,1];h=(K.p.R*D[:,0]+K.p.Rv*V[:,0])*T[:,0]*np.log(Pb/Pi)/(K.G*s[:,0]);E=q[:,:,4]+K.G*s*z[:,None]+np.column_stack((-Pi*h,Pi*h));return T,Pb,Pi,h,E

def scatter(flow):
 out=np.zeros((m.n,*flow.shape[1:]));np.add.at(out,m.l,-flow);np.add.at(out,m.r,flow);return out

def independent_nuclei(st):
 q=st['q0'].copy();N=st['N0'].copy();Ng=st['Ng0'].copy();f=st['mixMass'];d=f[:,None]*(N[:,0]/q[:,0,0,None]-N[:,1]/q[:,1,0,None]);N[:,0]-=d;N[:,1]+=d;q+=st['mix_dq'];I=species(q)[:,:,2];ratio=np.divide(st['fallMass'],I[:,1],out=np.zeros(len(q)),where=I[:,1]>0);f=ratio*N[:,1,2];N[:,1,2]-=f;N[:,0,2]+=f;q+=st['fall_dq']+st['rad_dq'];I=species(q)[:,:,2];frac=np.divide(st['ice_settled'],I[:,0],out=np.zeros(len(q)),where=I[:,0]>0);f=N[:,0,2]*frac;N[:,0,2]-=f;Ng+=f;q+=st['ground_dq'];F=st['h_F'];don=np.where(F>=0,m.l[:,None],m.r[:,None]);edge=F[:,:,None]/q[don,np.arange(2)[None,:],0,None]*N[don,np.arange(2)[None,:]];N+=st['record'][0]*scatter(edge)/A[:,None,None];return N,Ng,q

results={};cases={}
for path in sorted(P.glob('*.json')):
 if path.name in ('verification.json','results.json'):continue
 r=json.load(open(path));name=r['name'];cases[name]=r;alpha=r.get('alpha',1.);src=D/r['source'];assert sha(src)==r['sourceSHA'];source=np.load(src)
 for meta in r['archives']:
  pp=P/meta['name'];assert pp.stat().st_size==meta['size'] and sha(pp)==meta['sha256'];f=np.load(pp,allow_pickle=False);assert set(f.files)==set(meta['arrays']);
  for key,mm in meta['arrays'].items():assert list(f[key].shape)==mm['shape'] and hashlib.sha256(f[key].tobytes()).hexdigest()==mm['sha256'];checks+=1
  if 'summary' in pp.name:results[name]=f;continue
  q,s,N,Ng=f['q0'],f['s0'],f['N0'],f['Ng0'];rec=f['record'];u,g,V,W,led,di,ev,ml,fr=K.step(q,s,N,Ng,z,m,rec,K.C.OMEGA,n=r['n'],alpha=alpha)
  for k,v in [('q',u),('s',g),('N',V),('Ng',W),('frozen',fr),('events',ev),*led.items(),('phaseWork',ml['work']),('phasePhi',ml['phi']),('phaseE',ml['dE']),('phaseDq',ml['dq'])]:check(f[k],v,'actual replay '+k)
  # Independent water phase bookkeeping before microphysics. Ground/vertical
  # can move existing vapor/ice, never create it.
  qmix=q+f['mix_dq'];check(species(qmix).sum(axis=1),species(q).sum(axis=1),'mix phase conserved',atol=1e-10)
  qfall=qmix+f['fall_dq'];check(species(qfall).sum(axis=1),species(qmix).sum(axis=1),'fall phase conserved',atol=1e-10)
  qrad=qfall+f['rad_dq'];check(species(qrad),species(qfall),'radiation no phase projection',atol=1e-12)
  qgr=qrad+f['ground_dq'];expected=species(qrad).copy();expected[:,0,1]-=f['grant'];expected[:,0,2]-=f['ice_settled'];expected[:,0,3]-=f['liquid_settled'];check(species(qgr),expected,'ground finite phase packets',atol=1e-10)
  exp=species(qgr)+rec[0]*scatter(f['h_Fspecies'])/A[:,None,None];check(species(fr),exp,'horizontal conserved V I independently',atol=1e-10);check(f['h_phase_delta'],np.zeros_like(f['h_phase_delta']),'no hidden horizontal projection',atol=1e-12)
  T,Pb,Pi,h,E=independent_geo(fr);T2,Pb2,Pi2,h2,E2=independent_geo(u);check(u[:,:,:6],fr[:,:,:6],'phase only changes V',atol=0);check(u[:,:,7],fr[:,:,7],'no liquid from micro',atol=0);check(E2-E,np.column_stack((-Pi*(h2-h),Pi*(h2-h))),'micro pressure-work exact',atol=3e-6)
  check(species(u)[:,:,1]+species(u)[:,:,2],species(fr)[:,:,1]+species(fr)[:,:,2],'water kinetic mass',atol=1e-12)
  Npre,Ngpre,_=independent_nuclei(f);check(W,Ngpre,'counted ground sedimentation',rtol=2e-15);check(V.sum(axis=2),Npre.sum(axis=2),'local kinetic nucleus count',rtol=2e-15)
  for event in ev:
   c,l,Tstart,S,critical,oldi,Inew,Nact,radius,rate=event;c=int(c);l=int(l);Pa=float(Pb[c] if l==0 else Pi[c]);d,w,i,H,temp=K.M.decode(fr[c,l],Pa)
   check(np.array([temp,S]),np.array([Tstart,K.M.pv(Pa,d,w-i)/K.M.psat(temp)]),'actual Q137 initial supersaturation',atol=1e-12)
   check(np.asarray(radius),np.asarray(K.M.radius(Inew,Nact,.8e-6)),'finite mantle geometry',atol=1e-15)
   rhs=K.M.flux(K.M.temp(H,d,w,Inew),Pa,d,w,Inew,Nact,.8e-6,alpha)
   if Inew==0 and i>0 and rhs<0:assert -i-rec[0]*rhs>=-1e-13 # finite exhaustion complementarity, not equality
   else:check(np.array(Inew-i),np.array(rec[0]*rhs),'implicit mass kinetics',atol=1e-13)
   if i==0 and Npre[c,l,2]==0 and Inew>0:
    assert S>=K.M.critical(temp,'AIDA') and S>K.M.pressure_eq(temp,.8e-6)/K.M.psat(temp);check(np.asarray(Nact),np.asarray(Npre[c,l,0]),'exact eligible finite fraction',rtol=2e-15)
    vol=(K.M.p.R*d+K.M.p.Rv*(w-i))*temp/Pa;effective=float(Nact/.01/vol/1e6);rows,qout,*_=K.M.run(fr[c,l],Pa,float(rec[0]),float(rec[0]),n=effective,alpha=alpha)
    check(qout,u[c,l],'original Q137 one-step actual kernel',atol=2e-13)
    birth.append(dict(case=name,time=float(rec[1]+rec[0]/2),cell=c,layer=l,S=float(S),T=float(temp),critical=float(critical),ice=float(Inew),radius=float(radius),effectiveNcm3=effective))
  replays.append(pp.name)
 f=results[name];check(f['q0'],source['pre_q'],'actual Q132 opening q');check(f['s0'],source['pre_s'],'actual Q132 opening s');assert np.max(species(f['q0'])[:,:,2])==0;stats=f['stats'];assert np.max(stats[:,10:15])<2e-10
 if r['n']==0:assert np.max(stats[:,5:9])==0 and not np.any(f['N'])
 if r['failure']:
  q,s,N,Ng=[f[k].copy() for k in ('q','s','N','Ng')];old=[x.copy() for x in (q,s,N,Ng)]
  try:K.step(q,s,N,Ng,z,m,r['failure']['record'],K.C.OMEGA,n=r['n'],alpha=alpha)
  except (ValueError,RuntimeError,ArithmeticError) as e:assert str(e)==r['failure']['message'] and type(e).__name__==r['failure']['type'];assert all(np.array_equal(a,b) for a,b in zip(old,(q,s,N,Ng)));guard.append(name)
  else:raise AssertionError('guard unexpectedly accepted')
 # Replay actual Q132 equilibrium archived first birth from the same opening.
 with K.batch.scoped(K.p,clouds=True,fast=True,batched=True):eq,ss,_,_=K.C.step(source['pre_q'],source['pre_s'],z,m,source['record'],K.C.OMEGA)
 check(eq,source['post_q'],'original Q132 equilibrium actual replay',atol=2e-7);check(ss,source['post_s'],'original Q132 ground actual replay',atol=2e-7);check(eq[:,:,5:],source['post_q'][:,:,5:],'original Q132 phase actual replay',atol=1e-12)
 psrc=np.load(D/'Q-132'/(r['case']+'-cumulative.npz'));sc=json.load(open(D/'Q-132'/(r['case']+'.json')))['case'];eqstats=psrc['stats'];t=r['accepted'];i=np.flatnonzero(eqstats[:,0]==min(t,eqstats[-1,0]));matched.append(dict(case=name,time=float(t),equilibriumFirstCloudTime=sc['firstIce']['time'],equilibriumIceAtMatchedEndpointKg=float(eqstats[i[0],17]+eqstats[i[0],20]) if len(i) else None,kineticIceKg=float(stats[-1,6])))
 print('verified',name,'stages',r['steps'],flush=True)
# Actual no-nuclei vs finite before activation must be bitwise same q trajectory
# at sampled first state, same state diagnostics to instant of activation.
for prefix in ('held','peri'):
 zero=results[prefix+'0'];one=results[prefix+'1'];a=zero['stats'];b=one['stats'];j=int(np.flatnonzero(b[:,6]>0)[0]);check(a[:j,:7],b[:j,:7],'matched preactivation physical stats');a0=np.load(P/(prefix+'0-step0.npz'));b0=np.load(P/(prefix+'1-step0.npz'));check(a0['q'],b0['q'],'matched first q');check(a0['s'],b0['s'],'matched first ground')
report=dict(checks=checks,archiveReplays=replays,firstActivationIndependent=birth,guardReplays=guard,matchedEquilibrium=matched,maxAbsoluteErrors=maxerr,sourceSHA={str(f.relative_to(D)):sha(f) for f in [P/'kinetics.py',P/'run.py',P/'verify.py',D/'Q-108/model.py',D/'Q-114/model.py',D/'Q-125/model.py',D/'Q-132/batch.py',D/'Q-137/model.py',D/'Q-45/warm-column/model.py']})
(P/'verification.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print('PASS',checks,len(replays),birth,guard,flush=True)
