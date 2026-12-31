"""Independent Q145 actual replay, full finite budgets and local drag/counts."""
from pathlib import Path
import hashlib,json,numpy as np
import dynamic as K
P=Path(__file__).resolve().parent;D=P.parent;m,z,*_=K.C.q101.inputs();A=m.area
checks=0;maxerr={};replays=[];guards=[];summary={};cases={};data={};sublim={};strict=[]
def check(a,b,label,atol=0.,rtol=0.):
 global checks
 a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape,(label,a.shape,b.shape);e=float(np.max(abs(a-b))) if a.size else 0.;scale=max(1.,float(np.max(abs(b)))) if b.size else 1.;assert e<=atol+rtol*scale,(label,e,atol,rtol,scale);checks+=max(1,a.size);maxerr[label]=max(e,maxerr.get(label,0.))
def sha(x):return hashlib.sha256(x.read_bytes()).hexdigest()
def species(q):return np.stack((q[:,:,0]-q[:,:,5],q[:,:,6],q[:,:,5]-q[:,:,6]-q[:,:,7],q[:,:,7]),axis=2)
def scatter(flow):
 out=np.zeros((m.n,*flow.shape[1:]));np.add.at(out,m.l,-flow);np.add.at(out,m.r,flow);return out

def geometry(q):
 s,W,V,L=q[:,:,0],q[:,:,5],q[:,:,6],q[:,:,7];D=s-W;I=W-V-L;H=q[:,:,4]-.5*np.sum(q[:,:,1:4]**2,axis=2)/s;T=(H-W*(K.p.vapour_offset+K.p.href))/(K.p.cp*D+K.p.cpv*W)
 for c,l in np.argwhere(I>0):T[c,l]=K.M.temp(float(H[c,l]),float(D[c,l]),float(W[c,l]),float(I[c,l]))
 Pb=K.p.g*s.sum(axis=1);Pi=K.p.g*s[:,1];h=(K.p.R*D[:,0]+K.p.Rv*V[:,0])*T[:,0]*np.log(Pb/Pi)/(K.p.g*s[:,0]);E=q[:,:,4]+K.p.g*s*z[:,None]+np.column_stack((-Pi*h,Pi*h));return T,np.column_stack((Pb,Pi)),h,E

def validate_drag(q,N,st,stage,l,enabled):
 T,P,h,E=geometry(q);I=species(q)[:,:,2];s=q[:,:,0];V=q[:,:,6];Rsum=K.p.R*(s-q[:,:,5])+K.p.Rv*V;fac=P[:,l]/(Rsum[:,l]*T[:,l]);r=np.zeros(m.n);v=r.copy();kn=r.copy();re=r.copy();rate=r.copy()
 for c in np.flatnonzero(I[:,l]>0):
  assert N[c,l,2]>0;r[c]=(0.8e-6**3+I[c,l]/(4*np.pi/3*917*N[c,l,2]))**(1/3)
  # Actual Q107 physics independently evaluated at recovered T,P,r.
  d=K.C.q107.drag(float(T[c,l]),float(P[c,l]),float(r[c]));v[c]=d['v'];kn[c]=d['Kn'];re[c]=d['Re'];rate[c]=v[c]*fac[c]
 for fld,val in [('radius',r),('velocity',v),('Kn',kn),('Re',re),('rate',rate),('T',T[:,l]),('pressure',P[:,l]),('ice',I[:,l])]:check(st[stage+'_'+fld],val,'independent '+stage+' '+fld,atol=1e-10,rtol=2e-14)
 frac=-np.expm1(-rate*st['record'][0]) if enabled else np.zeros(m.n);mass=I[:,l]*frac;count=N[:,l,2]*frac
 check(st['fallMass' if l==1 else 'ice_settled'],mass,'finite settling mass',atol=1e-12,rtol=2e-14);check(st['N_fall' if l==1 else 'N_settle'],count,'finite settling nucleus count',atol=1e-7,rtol=2e-14)
 return mass,count

def book(q,s):
 B=np.stack(((q[:,:,0]-q[:,:,5]).sum(axis=1),q[:,:,5].sum(axis=1)+s[:,0],q[:,:,4].sum(axis=1)+s[:,1]+s[:,2]+K.p.g*z*(q[:,:,0].sum(axis=1)+s[:,0]),m.radius*np.cross(m.xyz[:,None,:],q[:,:,1:4])[:,:,2].sum(axis=1)+K.C.OMEGA*m.radius**2*np.sum(m.xyz[:,:2]**2,axis=1)*(q[:,:,0].sum(axis=1)+s[:,0])+s[:,3]),axis=1);return A.astype(np.longdouble)@B.astype(np.longdouble)

def check_release(N,rel):
 N=N.copy();N[:,:,0]+=rel;N[:,:,2]-=rel;assert np.min(N)>=-1e-10;return N

for fn in sorted(P.glob('*.json')):
 if fn.name in ('verification.json','results.json'):continue
 r=json.load(open(fn));name=r['name'];cases[name]=r;src=D/r['source'];assert sha(src)==r['sourceSHA'];source=np.load(src);alpha=r['alpha'];fall=r['fall']
 for meta in r['archives']:
  pp=P/meta['name'];assert pp.stat().st_size==meta['size'] and sha(pp)==meta['sha256'];f=np.load(pp,allow_pickle=False);assert set(f.files)==set(meta['arrays']);
  for key,mm in meta['arrays'].items():assert list(f[key].shape)==mm['shape'] and hashlib.sha256(f[key].tobytes()).hexdigest()==mm['sha256'];checks+=1
  if 'summary' in pp.name:data[name]=f;continue
  q,s,N,Ng=f['q0'],f['s0'],f['N0'],f['Ng0'];rec=f['record'];u,g,V,W,led,ev,fr=K.run_step(q,s,N,Ng,z,m,rec,K.C.OMEGA,alpha=alpha,fall=fall)
  for k,v in [('q',u),('s',g),('N',V),('Ng',W),('frozen',fr),('events',ev),*led.items()]:check(f[k],v,'actual replay '+k)
  # Independent dry/vapour/ice ledger on full sphere, all paths frozen
  # except explicit phase source after horizontal handoff.
  qm=q+f['mix_dq'];qf=qm+f['fall_dq'];qr=qf+f['rad_dq'];qg=qr+f['ground_dq'];check(species(qm).sum(axis=1),species(q).sum(axis=1),'mix phase conserved',atol=1e-10);check(species(qf).sum(axis=1),species(qm).sum(axis=1),'fall phase conserved',atol=1e-10);check(species(qr),species(qf),'rad no conversion',atol=1e-12)
  exp=species(qr).copy();exp[:,0,1]-=f['grant'];exp[:,0,2]-=f['ice_settled'];check(species(qg),exp,'ground finite water species',atol=1e-10);check(species(fr),species(qg)+rec[0]*scatter(f['h_Fspecies'])/A[:,None,None],'horizontal conserved phase',atol=1e-10);assert np.max(abs(f['h_phase_delta']))<=1e-12
  N=check_release(N,f['N_release'][0]);swap=f['mixMass'];d=swap[:,None]*(N[:,0]/q[:,0,0,None]-N[:,1]/q[:,1,0,None]);N[:,0]-=d;N[:,1]+=d;N=check_release(N,f['N_release'][1]);check(N,f['N_afterMix'],'mix count',rtol=2e-14)
  fm,fc=validate_drag(qm,N,f,'fall',1,fall);N[:,1,2]-=fc;N[:,0,2]+=fc;N=check_release(N,f['N_release'][2]);check(N,f['N_afterFall'],'fall count',rtol=2e-14)
  N=check_release(N,f['N_release'][3]);check(N,f['N_afterRad'],'rad count',rtol=2e-14);gm,gc=validate_drag(qr,N,f,'settle',0,fall);N[:,0,2]-=gc;N=check_release(N,f['N_release'][4]);check(N,f['N_afterGround'],'ground count',rtol=2e-14);check(W,Ng+gc,'ground bank count',rtol=2e-14)
  F=f['h_F'];don=np.where(F>=0,m.l[:,None],m.r[:,None]);edge=F[:,:,None]/qg[don,np.arange(2)[None,:],0,None]*N[don,np.arange(2)[None,:]];N+=rec[0]*scatter(edge)/A[:,None,None];N=check_release(N,f['N_release'][5]);check(N,f['N_preMicro'],'horizontal count',rtol=2e-14);check(N.sum(axis=2),V.sum(axis=2),'kinetic counted nucleus conservation',rtol=2e-14)
  # Independent transferred enthalpy/KE for ice packet, no inferred precipitation.
  T,PP,h,E=geometry(qm);u0=qm[:,1,1:4]/qm[:,1,0,None];H=fm*(np.array([K.M.hi(float(tt)) for tt in T[:,1]])+.5*np.sum(u0*u0,axis=1));check(f['fallPacket'][:,4],H,'ice fall enthalpy+KE',atol=1e-9,rtol=2e-14);check(f['fallPacket'][:,1:4],fm[:,None]*u0,'ice fall momentum',atol=1e-12)
  T,Pb,h,E=geometry(qr);u0=qr[:,0,1:4]/qr[:,0,0,None];H=gm*(np.array([K.M.hi(float(tt)) for tt in T[:,0]])+.5*np.sum(u0*u0,axis=1));check(f['condensate_energy'],H,'ice ground enthalpy+KE',atol=1e-9,rtol=2e-14);check(g[:,0]-s[:,0],f['ice_settled']+f['grant'],'surface mass ledger',atol=1e-10);check(g[:,1]-s[:,1],f['surfaceHeat']+f['condensate_energy']+f['vapour_energy'],'surface energy ledger',atol=2e-6)
  T,Pb,h,E=geometry(fr);T2,Pb2,h2,E2=geometry(f['q']);check(f['q'][:,:,:6],fr[:,:,:6],'micro conservative fields');check(E2-E,np.column_stack((-Pb[:,1]*(h2-h),Pb[:,1]*(h2-h))),'micro moving pressure work',atol=3e-6)
  replays.append(pp.name)
 f=data[name];check(f['q0'],source['pre_q'],'actual Q132 initial q');check(f['s0'],source['pre_s'],'actual Q132 initial ground');assert not np.any(species(f['q0'])[:,:,2]);stats=f['stats'];assert np.max(stats[:,11:16])<2e-10
 # Global independent endpoint book; TOA and terrain axial from archived sums.
 b0=book(f['q0'],f['s0']);b1=book(f['q'],f['s']);bb=b1-b0-np.array([0.,0.,r['toa'],r['terrain']],np.longdouble);rr=np.asarray(abs(bb)/np.maximum(1.,abs(b0)),float);assert np.max(rr)<2e-10
 N0=A.astype(np.longdouble)@(f['N0'].sum(axis=(1,2))+f['Ng0']).astype(np.longdouble);N1=A.astype(np.longdouble)@(f['N'].sum(axis=(1,2))+f['Ng']).astype(np.longdouble);assert abs(N1-N0)/max(1.,N0)<2e-12
 if r['n']==0:assert not np.any(stats[:,5:10]) and not np.any(f['N']) and not np.any(f['Ng'])
 if not fall:assert not np.any(stats[:,16:20])
 # Sum actual phase-path events and finite exhaustion (release count), not
 # attribution of all ground evaporation to just-arrived dust/ice.
 ev=f['events'];growth=loss=release=0.;recipientLoss=0.
 for e in ev:
  _,c,l,T,S,crit,oldi,newi,Nact,rad,flux=e;c=int(c);l=int(l);mass=(newi-oldi)*A[c];growth+=max(mass,0.);loss+=max(-mass,0.);release+=Nact*A[c] if oldi>0 and newi==0 and flux<0 else 0.
  if l==0 and f['I_fallMass'][c]>0:recipientLoss+=max(-mass,0.)
 sublim[name]=dict(atmosphericGrowthKg=growth,atmosphericSublimatedKg=loss,fullMantleNRelease=release,lowerSublimationInCellsWithAnyFallKg=recipientLoss,transportEmptyNRelease=float(stats[-1,22]))
 if r['failure']:
  args=[f[k].copy() for k in ('q','s','N','Ng')];old=[x.copy() for x in args]
  try:K.run_step(*args,z,m,r['failure']['record'],K.C.OMEGA,alpha=alpha,fall=fall)
  except (ValueError,RuntimeError,ArithmeticError) as e:assert str(e)==r['failure']['message'] and type(e).__name__==r['failure']['type'];assert all(np.array_equal(a,b) for a,b in zip(args,old));guards.append(name)
  else:raise AssertionError('guard was bypassed')
 summary[name]=dict(accepted=r['accepted'],elapsed=r['accepted']-r['start'],steps=r['steps'],final=r['final'],maxGlobalResidual=stats[:,11:16].max(axis=0).tolist(),independentEndpointResidual=rr.tolist(),failure=r['failure'])
 print('verified',name,'steps',r['steps'],flush=True)
# Actual strict prior Q138 negative controls: use their own final states and
# reproduce exact optical rejection, with no relaxation in the original code.
for name in ('held1','peri1','heldslow'):
 r=json.load(open(D/'Q-138'/(name+'.json')));f=np.load(D/'Q-138'/(name+'-summary.npz'));args=[f[k].copy() for k in ('q','s','N','Ng')]
 try:K.K.step(*args,z,m,r['failure']['record'],K.C.OMEGA,n=r['n'],alpha=r.get('alpha',1.))
 except ValueError as ex:assert str(ex)==r['failure']['message'];strict.append(dict(case=name,error=str(ex),sec=r['accepted']))
 else:raise AssertionError('strict Q138 guard not reproduced')
# Zero nuclei match prior Q138 actual exact first stage and physical history prefix.
a=np.load(P/'heldzero-step0.npz');b=np.load(D/'Q-138'/'held0-step0.npz');check(a['q'],b['q'],'zero nuclei q parity');check(a['s'],b['s'],'zero nuclei s parity');a=data['heldzero']['stats'];b=np.load(D/'Q-138'/'held0-summary.npz')['stats'][:len(a)];check(a[:,:6],b[:,:6],'zero nuclei saturation history exact',atol=1e-14);check(a[:,10],b[:,9],'zero nuclei ground history exact',atol=0.)
a=data['heldslow']['stats'];b=data['heldslowoff']['stats'];t=min(a[-1,0],b[-1,0]);i=np.flatnonzero(a[:,0]==t)[0];j=np.flatnonzero(b[:,0]==t)[0];matched=dict(seconds=float(t),fall=a[i].tolist(),nofall=b[j].tolist())
report=dict(checks=checks,replays=replays,guards=guards,strictQ138Controls=strict,summary=summary,sublimation=sublim,matchedTransparentFallControl=matched,maxAbsoluteErrors=maxerr,sourceSHA={str(f.relative_to(D)):sha(f) for f in [P/'dynamic.py',P/'run.py',P/'verify.py',D/'Q-138/kinetics.py',D/'Q-143/model.py',D/'Q-107/model.py',D/'Q-114/model.py']})
(P/'verification.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print('PASS',checks,len(replays),guards,flush=True)
