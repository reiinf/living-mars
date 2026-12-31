"""Q150 independent stage replay, direct optical source, refined quadrature and shared budgets."""
from pathlib import Path
import hashlib,json,numpy as np,inspect,importlib.util
import coupled as K
P=Path(__file__).resolve().parent;D=P.parent;m,z,*_=K.C.q101.inputs();A=m.area
checks=0;maxerr={};replays=[];guards=[];summary={};data={};fine=[];transparent=[]
def check(a,b,label,atol=0.,rtol=0.):
 global checks
 a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape,(label,a.shape,b.shape);e=float(np.max(abs(a-b))) if a.size else 0.;scale=max(1.,float(np.max(abs(b)))) if b.size else 1.;assert e<=atol+rtol*scale,(label,e,atol,rtol,scale);checks+=max(1,a.size);maxerr[label]=max(e,maxerr.get(label,0.))
def sha(x):return hashlib.sha256(x.read_bytes()).hexdigest()
def species(q):return np.stack((q[:,:,0]-q[:,:,5],q[:,:,6],q[:,:,5]-q[:,:,6]-q[:,:,7],q[:,:,7]),axis=2)
def scatter(flow):
 out=np.zeros((m.n,*flow.shape[1:]));np.add.at(out,m.l,-flow);np.add.at(out,m.r,flow);return out

def geometry(q):
 s,W,V,L=q[:,:,0],q[:,:,5],q[:,:,6],q[:,:,7];D=s-W;I=W-V-L;H=q[:,:,4]-.5*np.sum(q[:,:,1:4]**2,axis=2)/s;T=(H-W*(K.p.vapour_offset+K.p.href))/(K.p.cp*D+K.p.cpv*W)
 for c,l in np.argwhere(I>0):T[c,l]=K.K.M.temp(float(H[c,l]),float(D[c,l]),float(W[c,l]),float(I[c,l]))
 Pb=K.p.g*s.sum(axis=1);Pi=K.p.g*s[:,1];h=(K.p.R*D[:,0]+K.p.Rv*V[:,0])*T[:,0]*np.log(Pb/Pi)/(K.p.g*s[:,0]);E=q[:,:,4]+K.p.g*s*z[:,None]+np.column_stack((-Pi*h,Pi*h));return T,np.column_stack((Pb,Pi)),h,E

def book(q,s):
 B=np.stack(((q[:,:,0]-q[:,:,5]).sum(axis=1),q[:,:,5].sum(axis=1)+s[:,0],q[:,:,4].sum(axis=1)+s[:,1]+s[:,2]+K.p.g*z*(q[:,:,0].sum(axis=1)+s[:,0]),m.radius*np.cross(m.xyz[:,None,:],q[:,:,1:4])[:,:,2].sum(axis=1)+K.C.OMEGA*m.radius**2*np.sum(m.xyz[:,:2]**2,axis=1)*(q[:,:,0].sum(axis=1)+s[:,0])+s[:,3]),axis=1);return A.astype(np.longdouble)@B.astype(np.longdouble)

def check_drag(q,N,st,stage,l):
 T,P,h,E=geometry(q);I=species(q)[:,:,2];s=q[:,:,0];V=q[:,:,6];Rsum=K.p.R*(s-q[:,:,5])+K.p.Rv*V;fac=P[:,l]/(Rsum[:,l]*T[:,l]);r=np.zeros(m.n);v=r.copy();rate=r.copy()
 for c in np.flatnonzero(I[:,l]>0):
  assert N[c,l,2]>0;r[c]=(0.8e-6**3+I[c,l]/(4*np.pi/3*917*N[c,l,2]))**(1/3);d=K.C.q107.drag(float(T[c,l]),float(P[c,l]),float(r[c]));v[c]=d['v'];rate[c]=v[c]*fac[c]
 for fld,val in [('radius',r),('velocity',v),('rate',rate)]:check(st[stage+'_'+fld],val,'independent '+stage+' '+fld,atol=1e-10,rtol=2e-14)
 frac=-np.expm1(-rate*st['record'][0]);check(st['fallMass' if l==1 else 'ice_settled'],I[:,l]*frac,'finite sedimentation mass',atol=1e-12);check(st['N_fall' if l==1 else 'N_settle'],N[:,l,2]*frac,'finite sedimentation nuclei',atol=1e-7,rtol=2e-14)

# Independent refined quadrature: same original Q144 column source, only
# replace direct properties default refine=1 with refine=2 for heldout check.
s=inspect.getsource(K.O.column_flux);old='properties(float(T[j]),float(r[j]),source)';assert s.count(old)==1;s=s.replace(old,'refined(float(T[j]),float(r[j]),source)');ns=dict(K.O.column_flux.__globals__,refined=lambda t,r,source:K.O.properties(t,r,source,2));exec(compile(s,'<Q150 refined direct Q144>','exec'),ns);refined_col=ns['column_flux']
for fn in sorted(P.glob('*.json')):
 if fn.name in ('verification.json','results.json'):continue
 r=json.load(open(fn));name=r['name'];src=D/r['source'];assert sha(src)==r['sourceSHA'];source=np.load(src);alpha=r['alpha'];refpath=D/r['transparentReference'];assert sha(refpath)==r['transparentReferenceSHA'];ref=np.load(refpath);rr=json.load(open(D/'Q-145'/(r['case']+'.json')))
 for meta in r['archives']:
  pp=P/meta['name'];assert pp.stat().st_size==meta['size'] and sha(pp)==meta['sha256'];f=np.load(pp,allow_pickle=False);assert set(f.files)==set(meta['arrays']);
  for key,mm in meta['arrays'].items():assert list(f[key].shape)==mm['shape'] and hashlib.sha256(f[key].tobytes()).hexdigest()==mm['sha256'];checks+=1
  if 'summary' in pp.name:data[name]=f;continue
  q,s,N,Ng=f['q0'],f['s0'],f['N0'],f['Ng0'];rec=f['record'];u,g,V,W,led,ev,fr=K.run_step(q,s,N,Ng,z,m,rec,K.C.OMEGA,alpha=alpha,fall=True,broadband=True)
  for k,v in [('q',u),('s',g),('N',V),('Ng',W),('frozen',fr),('events',ev),*led.items()]:check(f[k],v,'actual Q150 stage replay '+k)
  t=float(rec[1]+rec[0]/2);j=int(round((t-r['start'])/r['dt']))-1;assert hashlib.sha256(b''.join(np.asarray(x,dtype='<f8').tobytes() for x in (u,g,V,W))).hexdigest()==r['digests'][j]
  qm=q+f['mix_dq'];qf=qm+f['fall_dq'];qr=qf+f['rad_dq'];qg=qr+f['ground_dq'];check(species(qr),species(qf),'radiation frozen W/V/I',atol=1e-12);check(species(fr),species(qg)+rec[0]*scatter(f['h_Fspecies'])/A[:,None,None],'independent horizontal phase',atol=1e-10);check(f['q'][:,:,:6],fr[:,:,:6],'micro conservative fields');assert np.max(abs(f['h_phase_delta']))<=1e-12
  check_drag(qm,f['N_afterMix'],f,'fall',1);check_drag(qr,f['N_afterRad'],f,'settle',0)
  # Recompute actual optical flux from the independent frozen enthalpy/phase
  # geometry on exact pre-rad state. For every cloud row use Q144 itself.
  T,PB,h,E=geometry(qf);Ts,Td,_=K.C.ground.surface_decode(s,K.p,K.C.CS,K.C.CD);S=K.C.q101.q83.sun(m,rec);lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23);cloud=np.any(species(qf)[:,:,2]>0,axis=1);check(f['optActive'],cloud.astype(float),'actual cloud mask');assert np.all(f['optRadius'][~cloud]==0) and np.all(f['optTau'][~cloud]==0)
  for c in np.flatnonzero(cloud):
   # Independent caloric arithmetic may differ in T by a few ulps; use
   # direct spectral solver and tight numerical flux/area checks.
   flux,meta=K.O.column_flux(float(Ts[c]),T[c],qf[c],f['N_afterFall'][c,:,2],float(S[c]),float(S[c]/rec[3]),float(alb[c]),source='compiled');check(f['optActual'][c],rec[0]*flux,'independent actual optical flux',atol=1e-7);check(f['optTau'][c],meta['sw'][:,0],'independent optical depth',atol=1e-10);check(f['optRadius'][c],meta['r']*1e-6,'derived optical radius',atol=1e-15)
   # Independent original Q101 clear per-column flux, same moment/T.
   sr,ar,olr,pr=K.C.q101.moist_lw(float(Ts[c]),T[c],qf[c]);asr=(1-alb[c])*S[c];frac=qf[c,:,0]-qf[c,:,5];frac/=frac.sum();clear=np.r_[sr,ar,olr,.92*asr,.08*asr*frac,S[c]-asr];check(f['optBase'][c],rec[0]*clear,'matched current clear optical flux',atol=1e-7);check(f['optDelta'][c],rec[0]*(flux-clear),'actual cloud delta',atol=1e-7)
   sens=K.C.q95.SENS*(Ts[c]-T[c,0]);cond=K.C.q95.COND*(Ts[c]-Td[c]);F=rec[0]*(flux[1:3]+flux[5:7]);F[0]+=rec[0]*sens;Fs=rec[0]*(flux[0]+flux[4]-sens-cond);check(f['layerHeat'][c],F,'actual moving layer optical heat',atol=1e-7);check(np.array(f['surfaceHeat'][c]),np.array(Fs),'actual moving ground optical heat',atol=1e-7)
   check(np.array(flux[:4].sum()),np.array(0.),'LW flux closure',atol=1e-9);check(np.array(flux[4:].sum()),np.array(S[c]),'SW flux closure',atol=1e-8)
  if np.any(cloud):
   c=int(np.argmax(f['optTau'].sum(axis=1)));flux,_=refined_col(float(Ts[c]),T[c],qf[c],f['N_afterFall'][c,:,2],float(S[c]),float(S[c]/rec[3]),float(alb[c]));err=abs(flux-f['optActual'][c]/rec[0]);assert np.max(err)<.05;fine.append(dict(case=name,time=t,cell=c,maxFluxDifferenceWm2=float(err.max()),differences=err.tolist(),r=f['optRadius'][c].tolist()))
  check(f['rad_dq'][:,:,4],f['layerHeat'],'actual heat into atmospheric enthalpy',atol=1e-7);check(g[:,1]-s[:,1],f['surfaceHeat']+f['condensate_energy']+f['vapour_energy'],'actual surface heat and H/KE ledger',atol=2e-6)
  replays.append(pp.name)
 f=data[name];check(f['q0'],source['q'],'actual Q145 birth q');check(f['s0'],source['s'],'actual Q145 birth ground');check(f['N0'],source['N'],'actual finite birth N');check(f['Ng0'],source['Ng'],'actual finite birth ground N');stats=f['stats'];assert np.max(stats[:,11:16])<2e-10
 b0=book(f['q0'],f['s0']);b1=book(f['q'],f['s']);bb=b1-b0-np.array([0.,0.,r['toa'],r['terrain']],np.longdouble);rr0=np.asarray(abs(bb)/np.maximum(1.,abs(b0)),float);assert np.max(rr0)<2e-10
 N0=A.astype(np.longdouble)@(f['N0'].sum(axis=(1,2))+f['Ng0']).astype(np.longdouble);N1=A.astype(np.longdouble)@(f['N'].sum(axis=(1,2))+f['Ng']).astype(np.longdouble);assert abs(N1-N0)/max(1.,N0)<2e-12
 # Exact original Q145 transparent actual stage matched to same birth and
 # time. Prior Q145 full independently checked archive supplies whole curve.
 first=np.load(P/(name+'-step0.npz'));refstep=next((D/'Q-145').glob(r['case']+'-step*-settle*.npz'));prior=np.load(refstep);assert np.array_equal(first['record'],prior['record'])
 out=K.run_step(first['q0'],first['s0'],first['N0'],first['Ng0'],z,m,first['record'],K.C.OMEGA,alpha=alpha,fall=True,broadband=False)
 for k,u in zip(('q','s','N','Ng'),out[:4]):check(u,prior[k],'matched actual transparent Q145 stage exact')
 # Compare just common accepted times; actual Q145 trajectories were run
 # from same birth checkpoint (zero sedimentation before birth).
 pairs=[]
 for row in stats:
  j=np.flatnonzero(ref['stats'][:,0]==row[0]);
  if len(j):b=ref['stats'][j[0]];pairs.append([row[0],row[6],row[7],row[9],row[16],row[17],b[6],b[7],b[9],b[16],b[17]])
 check(np.array(pairs),np.array(r['matched']),'actual matched accepted prefix exact');transparent.append(dict(case=name,last=pairs[-1],refsource=r['transparentReference']))
 if r['failure']:
  args=[f[k].copy() for k in ('q','s','N','Ng')];old=[x.copy() for x in args]
  try:K.run_step(*args,z,m,r['failure']['record'],K.C.OMEGA,alpha=alpha,fall=True,broadband=True)
  except (ValueError,RuntimeError,ArithmeticError) as e:assert str(e)==r['failure']['message'] and type(e).__name__==r['failure']['type'];assert all(np.array_equal(a,b) for a,b in zip(args,old));guards.append(name)
  else:raise AssertionError('guard unexpectedly accepted')
 summary[name]=dict(accepted=r['accepted'],elapsed=r['accepted']-r['start'],steps=r['steps'],final=r['final'],maxGlobalResidual=stats[:,11:16].max(axis=0).tolist(),independentEndpointResidual=rr0.tolist(),failure=r['failure'])
 print('verified',name,'steps',r['steps'],flush=True)
# Clear exact parity Q138 at actual ice-free opening, both zero nuclei and
# finite no activation. Not just Q144 standalone legacy optics comparison.
for name in ('held0','held1','peri0','peri1'):
 f=np.load(D/'Q-138'/(name+'-step0.npz'));args=[f[k] for k in ('q0','s0','N0','Ng0')];r=K.run_step(*args,z,m,f['record'],K.C.OMEGA,alpha=1.,fall=True,broadband=True)
 for k,v in zip(('q','s','N','Ng'),r[:4]):check(v,f[k],'exact clear actual Q138 parity')
 assert np.all(r[4]['optActive']==0)
report=dict(checks=checks,replays=replays,guards=guards,summary=summary,matchedTransparent=transparent,refinedQuadrature= fine,maxAbsoluteErrors=maxerr,dataHashes=K.expected,sourceSHA={str(f.relative_to(D)):sha(f) for f in [P/'coupled.py',P/'run.py',P/'verify.py',D/'Q-144/model.py',D/'Q-144/results.json',D/'Q-145/dynamic.py',D/'Q-138/kinetics.py']})
(P/'verification.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print('PASS',checks,len(replays),guards,flush=True)
