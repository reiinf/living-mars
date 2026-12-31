"""Independent Q156 actual moving replay, force balance, optic source and matched controls."""
from pathlib import Path
import hashlib,json,numpy as np,math
import extended as K
P=Path(__file__).resolve().parent;D=P.parent;m,z,*_=K.C.q101.inputs();A=m.area
checks=0;maxerr={};replays=[];guards=[];summary={};data={};overlap=[];oldGuards=[];caseRows={};opticRows=0

def check(a,b,label,atol=0.,rtol=0.):
 global checks
 a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape,(label,a.shape,b.shape);e=float(np.max(abs(a-b))) if a.size else 0.;scale=max(1.,float(np.max(abs(b)))) if b.size else 1.;assert e<=atol+rtol*scale,(label,e,atol,rtol,scale);checks+=max(1,a.size);maxerr[label]=max(e,maxerr.get(label,0.))
def sha(x):return hashlib.sha256(x.read_bytes()).hexdigest()
def species(q):return np.stack((q[:,:,0]-q[:,:,5],q[:,:,6],q[:,:,5]-q[:,:,6]-q[:,:,7],q[:,:,7]),axis=2)
def scatter(flow):
 out=np.zeros((m.n,*flow.shape[1:]));np.add.at(out,m.l,-flow);np.add.at(out,m.r,flow);return out

def geometry(q):
 s,W,V,L=q[:,:,0],q[:,:,5],q[:,:,6],q[:,:,7];D=s-W;I=W-V-L;H=q[:,:,4]-.5*np.sum(q[:,:,1:4]**2,axis=2)/s;T=(H-W*(K.p.vapour_offset+K.p.href))/(K.p.cp*D+K.p.cpv*W)
 for c,l in np.argwhere(I>0):T[c,l]=K.K.K.M.temp(float(H[c,l]),float(D[c,l]),float(W[c,l]),float(I[c,l]))
 Pb=K.p.g*s.sum(axis=1);Pi=K.p.g*s[:,1];h=(K.p.R*D[:,0]+K.p.Rv*V[:,0])*T[:,0]*np.log(Pb/Pi)/(K.p.g*s[:,0]);E=q[:,:,4]+K.p.g*s*z[:,None]+np.column_stack((-Pi*h,Pi*h));return T,np.column_stack((Pb,Pi)),h,E

def book(q,s):
 B=np.stack(((q[:,:,0]-q[:,:,5]).sum(axis=1),q[:,:,5].sum(axis=1)+s[:,0],q[:,:,4].sum(axis=1)+s[:,1]+s[:,2]+K.p.g*z*(q[:,:,0].sum(axis=1)+s[:,0]),m.radius*np.cross(m.xyz[:,None,:],q[:,:,1:4])[:,:,2].sum(axis=1)+K.C.OMEGA*m.radius**2*np.sum(m.xyz[:,:2]**2,axis=1)*(q[:,:,0].sum(axis=1)+s[:,0])+s[:,3]),axis=1);return A.astype(np.longdouble)@B.astype(np.longdouble)

def check_drag(q,N,f,stage,l):
 T,P,h,E=geometry(q);I=species(q)[:,:,2];s=q[:,:,0];V=q[:,:,6];Rsum=K.p.R*(s-q[:,:,5])+K.p.Rv*V;fac=P[:,l]/(Rsum[:,l]*T[:,l]);r=np.zeros(m.n);v=r.copy();rate=r.copy();Re=r.copy();Kn=r.copy()
 for c in np.flatnonzero(I[:,l]>0):
  assert N[c,l,2]>0;r[c]=(0.8e-6**3+I[c,l]/(4*np.pi/3*917*N[c,l,2]))**(1/3);d=K.D155.drag(float(T[c,l]),float(P[c,l]),float(r[c]));v[c]=d['v'];rate[c]=v[c]*fac[c];Re[c]=d['Re'];Kn[c]=d['Kn']
  # Independent dimensional force balance from source viscosity/density,
  # actual radius and solved v, not same function's returned force fields.
  mu=K.D155.vmu(float(T[c,l]));rho=P[c,l]/(K.D155.RCO2*T[c,l]);diam=2*r[c];lam=mu/P[c,l]*math.sqrt(math.pi*K.D155.RCO2*T[c,l]/2);kn=lam/diam;re=rho*diam*v[c]/mu;ma=v[c]/math.sqrt(K.D155.GAMMA*K.D155.RCO2*T[c,l]);assert 0<=kn<=1 and 0<=re<=10 and 0<=ma<=.01;sl=1+kn*(2.514+.8*math.exp(-.55/kn));force=3*math.pi*mu*diam*v[c]*(1+.15*re**.687)/sl;grav=4*math.pi/3*r[c]**3*(917-rho)*K.p.g;check(np.array(force/grav),np.array(1.),'independent Q155 force balance',atol=3e-13)
 for fld,val in [('radius',r),('velocity',v),('rate',rate),('Re',Re),('Kn',Kn)]:check(f[stage+'_'+fld],val,'Q155 independent '+stage+' '+fld,atol=1e-10,rtol=2e-14)
 frac=-np.expm1(-rate*f['record'][0]);check(f['fallMass' if l==1 else 'ice_settled'],I[:,l]*frac,'finite sedimentation mass',atol=1e-12);check(f['N_fall' if l==1 else 'N_settle'],N[:,l,2]*frac,'finite sedimentation nuclei',atol=1e-7,rtol=2e-14)

for casefile in ('heldfastclear','heldfastresume','heldslowresume'):
 fn=P/(casefile+'.json')
 if not fn.exists():
  # The independent verifier may be launched while the slow actual run
  # completes. Wait only for this known atomic manifest, not an arbitrary
  # simulation interval; explicit 600s wall limit.
  import time,subprocess,sys
  until=time.monotonic()+600
  while not fn.exists():
   if time.monotonic()>until:raise RuntimeError('missing final archive '+str(fn))
   time.sleep(2)
  subprocess.run([sys.executable,'-B',str(P/'compact.py')],check=True)
 r=json.load(open(fn));name=r['name'];caseRows[name]=r;src=D/r['source'];assert sha(src)==r['sourceSHA'];source=np.load(src);alpha=r['alpha'];broad=r['broadband']
 for meta in r['archives']:
  pp=P/meta['name'];assert pp.stat().st_size==meta['size'] and sha(pp)==meta['sha256'];f=np.load(pp,allow_pickle=False);assert set(f.files)==set(meta['arrays']);
  for key,mm in meta['arrays'].items():assert list(f[key].shape)==mm['shape'] and hashlib.sha256(f[key].tobytes()).hexdigest()==mm['sha256'];checks+=1
  if 'summary' in pp.name:data[name]=f;continue
  q,s,N,Ng=f['q0'],f['s0'],f['N0'],f['Ng0'];rec=f['record'];orig=K.K.broadband_heat
  try:
   if r.get('parallel',False):
    import parallel as Par
    K.K.broadband_heat=Par.fast
   u,g,V,W,led,ev,fr=K.run_step(q,s,N,Ng,z,m,rec,K.C.OMEGA,alpha=alpha,broadband=broad)
  finally:K.K.broadband_heat=orig
  for k,v in [('q',u),('s',g),('N',V),('Ng',W),('frozen',fr),('events',ev),*led.items()]:
   if k in f.files:check(f[k],v,'actual Q156 sampled replay '+k)
   else:
    mm=meta['omitted'][k];assert list(v.shape)==mm['shape'] and hashlib.sha256(v.tobytes()).hexdigest()==mm['sha256'];checks+=v.size
  t=float(rec[1]+rec[0]/2);j=int(round((t-r['start'])/r['dt']))-1;assert hashlib.sha256(b''.join(np.asarray(x,dtype='<f8').tobytes() for x in (u,g,V,W))).hexdigest()==r['digests'][j]
  qm=q+f['mix_dq'];qf=qm+f['fall_dq'];qr=qf+f['rad_dq'];qg=qr+f['ground_dq'];check(species(qr),species(qf),'radiation frozen W/V/I',atol=1e-12);check(species(fr),species(qg)+rec[0]*scatter(f['h_Fspecies'])/A[:,None,None],'independent horizontal phase',atol=1e-10);check(f['q'][:,:,:6],fr[:,:,:6],'micro conservative fields');assert np.max(abs(f['h_phase_delta']))<=1e-12
  check_drag(qm,f['N_afterMix'],f,'fall',1);check_drag(qr,f['N_afterRad'],f,'settle',0)
  if broad:
   T,PB,h,E=geometry(qf);Ts,Td,_=K.C.ground.surface_decode(s,K.p,K.C.CS,K.C.CD);S=K.C.q101.q83.sun(m,rec);lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23);cloud=np.any(species(qf)[:,:,2]>0,axis=1);check(f['optActive'],cloud.astype(float),'actual cloud mask');assert np.all(f['optRadius'][~cloud]==0) and np.all(f['optTau'][~cloud]==0)
   # Direct independent optical arithmetic on first active, maximum
   # tau and maximum radius columns (entire stage still replays all rows).
   ids=np.flatnonzero(cloud);selected=np.unique([int(ids[0]),int(np.argmax(f['optTau'].sum(axis=1))),int(np.unravel_index(f['optRadius'].argmax(),f['optRadius'].shape)[0])]) if len(ids) else []
   for c in selected:
    flux,meta=K.newflux(float(Ts[c]),T[c],qf[c],led['N_afterFall'][c,:,2],float(S[c]),float(S[c]/rec[3]),float(alb[c]),source='compiled');assert np.max(meta['r'])<=100 and np.all(T[c][species(qf[c:c+1])[:,:,2][0]>0]>=160) and np.all(T[c][species(qf[c:c+1])[:,:,2][0]>0]<=270);check(f['optActual'][c],rec[0]*flux,'independent actual optical flux',atol=1e-7);check(f['optTau'][c],meta['sw'][:,0],'independent optical depth',atol=1e-10);check(f['optRadius'][c],meta['r']*1e-6,'derived optical radius',atol=1e-15);opticRows+=1
    check(np.array(flux[:4].sum()),np.array(0.),'LW flux closure',atol=1e-9);check(np.array(flux[4:].sum()),np.array(S[c]),'SW flux closure',atol=1e-8)
  check(f['rad_dq'][:,:,4],f['layerHeat'],'actual atmospheric enthalpy',atol=1e-7);check(g[:,1]-s[:,1],f['surfaceHeat']+f['condensate_energy']+f['vapour_energy'],'actual surface heat H+KE',atol=2e-6)
  replays.append(pp.name)
 f=data[name];check(f['q0'],source['q'],'actual Q150 endpoint q');check(f['s0'],source['s'],'actual Q150 endpoint ground');check(f['N0'],source['N'],'actual finite endpoint N');check(f['Ng0'],source['Ng'],'actual finite endpoint ground N');stats=f['stats'];assert np.max(stats[:,11:16])<2e-10
 b0=book(f['q0'],f['s0']);b1=book(f['q'],f['s']);bb=b1-b0-np.array([0.,0.,r['toa'],r['terrain']],np.longdouble);rr0=np.asarray(abs(bb)/np.maximum(1.,abs(b0)),float);assert np.max(rr0)<2e-10
 N0=A.astype(np.longdouble)@(f['N0'].sum(axis=(1,2))+f['Ng0']).astype(np.longdouble);N1=A.astype(np.longdouble)@(f['N'].sum(axis=(1,2))+f['Ng']).astype(np.longdouble);assert abs(N1-N0)/max(1.,N0)<2e-12
 if r['failure']:
  args=[f[k].copy() for k in ('q','s','N','Ng')];old=[x.copy() for x in args]
  try:
   if r.get('parallel',False):
    import parallel as Par
    K.K.broadband_heat=Par.fast
   K.run_step(*args,z,m,r['failure']['record'],K.C.OMEGA,alpha=alpha,broadband=broad)
  except (ValueError,RuntimeError,ArithmeticError) as e:assert str(e)==r['failure']['message'] and type(e).__name__==r['failure']['type'];assert all(np.array_equal(a,b) for a,b in zip(args,old));guards.append(name)
  else:raise AssertionError('guard unexpectedly accepted')
  finally:K.K.broadband_heat=orig
 # Original Q150 archived last stage exact replay when original Q107 drag
 # selected, and reproduce original next failure. New law overlaps last
 # accepted old stage as an independent comparison, not equality claim.
 if broad:
  source=np.load(D/'Q-150'/(r['case']+'-last.npz'));prior=json.load(open(D/'Q-150'/(r['case']+'.json')));a=[source[k] for k in ('q0','s0','N0','Ng0')];old=K.run_step(*a,z,m,source['record'],K.C.OMEGA,alpha=alpha,broadband=True,mode='legacy');new=K.run_step(*a,z,m,source['record'],K.C.OMEGA,alpha=alpha,broadband=True,mode='loth')
  for k,v in zip(('q','s','N','Ng'),old[:4]):check(v,source[k],'old mode Q150 actual overlap exact')
  oi=old[4]['end_radius'];ni=new[4]['end_radius'];overlap.append(dict(case=name,time=prior['accepted'],oldMaxRadius=float(oi.max()),newMaxRadius=float(ni.max()),oldGroundSettledKg=float(A@old[4]['ice_settled']),newGroundSettledKg=float(A@new[4]['ice_settled']),oldUpperFallKg=float(A@old[4]['fallMass']),newUpperFallKg=float(A@new[4]['fallMass'])))
  args=[source[k].copy() for k in ('q','s','N','Ng')]
  try:K.run_step(*args,z,m,prior['failure']['record'],K.C.OMEGA,alpha=alpha,broadband=True,mode='legacy')
  except ValueError as ex:assert str(ex)==prior['failure']['message'];oldGuards.append(name)
  else:raise AssertionError('Q150 legacy guard unexpectedly accepted')
 summary[name]=dict(accepted=r['accepted'],elapsed=r['accepted']-r['start'],steps=r['steps'],final=r['final'],maxGlobalResidual=stats[:,11:16].max(axis=0).tolist(),independentEndpointResidual=rr0.tolist(),failure=r['failure'])
 print('verified',name,'steps',r['steps'],flush=True)
# Serial prefix checkpoint evidence: independently sample actual archived
# stages, keep recorded all-step stats, join exact state hash to resume.
prefixes=json.load(open(P/'prefix-manifest.txt'));joined={};prefixReplays=[]
for base,pref in prefixes.items():
 p=P/pref['file'];assert sha(p)==pref['sha256'];f=np.load(p);stats=f['stats'];assert len(stats)==pref['steps'] and stats[-1,0]==pref['accepted'];assert np.max(stats[:,11:16])<2e-10
 assert sha(P/pref['source'])==pref['sourceSHA'];old=np.load(P/pref['source'])
 resume=data[base+'resume'];c=caseRows[base+'resume'];assert c['start']==pref['accepted']
 for key,k2 in [('q','q0'),('s','s0'),('N','N0'),('Ng','Ng0')]:check(f[key],resume[k2],'exact serial-to-parallel checkpoint continuity')
 for meta in pref['archives']:
  pp=P/meta['name'];assert pp.stat().st_size==meta['size'] and sha(pp)==meta['sha256'];a=np.load(pp);assert set(a.files)==set(meta['arrays']);
  for key,mm in meta['arrays'].items():assert list(a[key].shape)==mm['shape'] and hashlib.sha256(a[key].tobytes()).hexdigest()==mm['sha256'];checks+=1
  q,s,N,Ng=[a[k] for k in ('q0','s0','N0','Ng0')];out=K.run_step(q,s,N,Ng,z,m,a['record'],K.C.OMEGA,alpha=pref['alpha'],broadband=True)
  for key,val in zip(('q','s','N','Ng'),out[:4]):check(a[key],val,'serial prefix sample replay '+key)
  for key,val in out[4].items():check(a[key],val,'serial prefix sample replay ledger '+key)
  if pp.name.endswith('step0.npz'):
   for key,val in zip(('q','s','N','Ng'),(q,s,N,Ng)):check(val,old[key],'original Q150 endpoint to serial prefix initial')
  prefixReplays.append(pp.name)
 # cumulative flux diagnostics add only offset-dependent columns, while
 # absolute ice, ground abundance, time and counts already come from resume.
 combined=resume['stats'].copy();idx=[16,17,18,20,21,22,*range(29,37)];combined[:,idx]+=stats[-1,idx];combined=np.vstack((stats,combined));joined[base]=combined
 summary[base+'joined']=dict(accepted=float(combined[-1,0]),elapsed=float(combined[-1,0]-float(old['record'][1]+old['record'][0]/2)),steps=len(combined),final=combined[-1].tolist(),maxGlobalResidual=combined[:,11:16].max(axis=0).tolist(),prefixAccepted=pref['accepted'],prefixSteps=pref['steps'],resumeSteps=len(resume['stats']),failure=c['failure'])
# Actual same start matched transparent run, compare only accepted overlap.
a=np.load(D/'Q-150'/'heldfast-last.npz');b=data['heldfastclear'];
for key in ('q0','s0','N0','Ng0'):check(a[key[:-1]],b[key],'matched same-start state exact')
sa,sb=joined['heldfast'],b['stats'];t=min(sa[-1,0],sb[-1,0]);i=np.flatnonzero(sa[:,0]==t)[0];j=np.flatnonzero(sb[:,0]==t)[0];matched=dict(seconds=float(t),broadband=sa[i].tolist(),transparent=sb[j].tolist())
report=dict(checks=checks,replays=replays,prefixReplays=prefixReplays,guards=guards,summary=summary,oldModeExactOverlap=overlap,oldGuards=oldGuards,matchedTransparent=matched,opticRows=opticRows,maxAbsoluteErrors=maxerr,dataHashes=K.K.expected,sourceSHA={str(f.relative_to(D)):sha(f) for f in [P/'extended.py',P/'run.py',P/'verify.py',D/'Q-150/coupled.py',D/'Q-155/model.py',D/'Q-144/model.py',D/'Q-145/dynamic.py']})
(P/'verification.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print('PASS',checks,len(replays),guards,flush=True)
