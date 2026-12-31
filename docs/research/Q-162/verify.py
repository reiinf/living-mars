"""Q162 independent cohort stock/origin transport, energy and actual optical/zero controls."""
from pathlib import Path
import json,hashlib,numpy as np,math
import cohorts as K
P=Path(__file__).resolve().parent;D=P.parent;m,z,*_=K.C.q101.inputs();A=m.area
checks=0;maxerr={};replays=[];guards=[];summary={};data={};cases={};opt=[];orig_res={}
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def check(a,b,label,atol=0.,rtol=0.):
 global checks
 a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape,(label,a.shape,b.shape);e=float(np.max(abs(a-b))) if a.size else 0.;scale=max(1.,float(np.max(abs(b)))) if b.size else 1.;assert e<=atol+rtol*scale,(label,e,atol,rtol,scale);checks+=max(1,a.size);maxerr[label]=max(e,maxerr.get(label,0.))
def scatter(flow):
 out=np.zeros((m.n,*flow.shape[1:]));np.add.at(out,m.l,-flow);np.add.at(out,m.r,flow);return out

def sphere_book(q,s):
 B=np.stack(((q[:,:,0]-q[:,:,5]).sum(axis=1),q[:,:,5].sum(axis=1)+s[:,0],q[:,:,4].sum(axis=1)+s[:,1]+s[:,2]+K.p.g*z*(q[:,:,0].sum(axis=1)+s[:,0]),m.radius*np.cross(m.xyz[:,None,:],q[:,:,1:4])[:,:,2].sum(axis=1)+K.C.OMEGA*m.radius**2*np.sum(m.xyz[:,:2]**2,axis=1)*(q[:,:,0].sum(axis=1)+s[:,0])+s[:,3]),axis=1);return A.astype(np.longdouble)@B.astype(np.longdouble)
def origins(N,U,Ng,bins):
 a=N.reshape(m.n,2,2,bins).sum(axis=(1,3))+U.sum(axis=(1,3))+Ng.reshape(m.n,2,bins).sum(axis=2);return A.astype(np.longdouble)@a.astype(np.longdouble)
def geom(q,I):
 S,W,V=q[:,:,0],q[:,:,5],q[:,:,6];D=S-W;H=q[:,:,4]-.5*np.sum(q[:,:,1:4]**2,axis=2)/S;T=(H-W*(K.p.vapour_offset+K.p.href))/(K.p.cp*D+K.p.cpv*W);ice=I.sum(axis=2)
 for c,l in np.argwhere(ice>0):T[c,l]=K.M.temp(float(H[c,l]),float(D[c,l]),float(W[c,l]),float(ice[c,l]))
 P=np.column_stack((K.p.g*S.sum(axis=1),K.p.g*S[:,1]));return T,P,q[:,:,1:4]/S[:,:,None]
def mix(Y,sig,f):
 ratio=f[:,None]/sig;shape=(len(Y),)+(1,)*(Y.ndim-2);d=ratio[:,0].reshape(shape)*Y[:,0]-ratio[:,1].reshape(shape)*Y[:,1];out=Y.copy();out[:,0]-=d;out[:,1]+=d;return out,d

def face(Y,q,F,dt):
 donor=np.where(F>=0,m.l[:,None],m.r[:,None]);j=np.arange(2)[None,:];r=F/q[donor,j,0];flux=r.reshape(r.shape+(1,)*(Y.ndim-2))*Y[donor,j];out=Y+dt*scatter(flux)/A.reshape((m.n,)+(1,)*(Y.ndim-1));return out,flux

def sediment(q,I,N,dt,l):
 # Independent per-bin terminal law. Common temperature from explicit ice
 # enthalpy, actual layer base pressure and CO2 speed; no single radius.
 T,P,u=geom(q,I);S=q[:,:,0];V=q[:,:,6];fac=P[:,l]/((K.p.R*(S[:,l]-q[:,l,5])+K.p.Rv*V[:,l])*T[:,l]);rr=K.radius(I,N);rate=np.zeros_like(I[:,l]);Re=np.zeros_like(rate)
 for c,k in np.argwhere(I[:,l]>0):
  r=rr[c,l,k];d=K.X.D155.drag(float(T[c,l]),float(P[c,l]),float(r));rate[c,k]=d['v']*fac[c];Re[c,k]=d['Re'];assert abs(d['forceRelative'])<2e-13
 f=-np.expm1(-rate*dt);F=I[:,l]*f;FN=N[:,l]*f;hh=np.zeros(m.n);mask=F.sum(axis=1)>0;hh[mask]=np.array([K.M.hi(float(x))for x in T[mask,l]])+.5*np.sum(u[mask,l]**2,axis=1);enthalpy=F*hh[:,None];return F,FN,enthalpy,rr[:,l],Re

def sync(q,I):
 q=q.copy();q[:,:,6]=q[:,:,5]-I.sum(axis=2);return q
for name in ('zero','cohortclear','cohortfastresume'):
 fn=P/(name+'.json')
 if not fn.exists():
  import time,subprocess,sys
  until=time.monotonic()+600
  while not fn.exists():
   if time.monotonic()>until:raise RuntimeError('missing final archive '+str(fn))
   time.sleep(2)
  subprocess.run([sys.executable,'-B',str(P/'compact.py')],check=True)
 r=json.load(open(fn));cases[name]=r;src=D/r['source'];assert sha(src)==r['sourceSHA'];source=np.load(src);bins=r['bins'];var=r['var'];alpha=r['alpha'];broad=r['broadband']
 for meta in r['archives']:
  pp=P/meta['name'];assert pp.stat().st_size==meta['size'] and sha(pp)==meta['sha256'];f=np.load(pp,allow_pickle=False);assert set(f.files)==set(meta['arrays']);
  for key,mm in meta['arrays'].items():assert list(f[key].shape)==mm['shape'] and hashlib.sha256(f[key].tobytes()).hexdigest()==mm['sha256'];checks+=1
  if 'summary' in pp.name:data[name]=f;continue
  q,s,I,N,U,Ng=[f[k]for k in ('q0','s0','I0','N0','U0','Ng0')];rec=f['record'];t=float(rec[1]+rec[0]/2);j=int(round((t-r['start'])/r['dt']))-1;q1,s1,I1,N1,U1,G1,led,fr=K.run_step(q,s,I,N,U,Ng,z,m,rec,K.C.OMEGA,var=var,bins=bins,alpha=alpha,broad=broad,reverse=bool((j+r.get('offset',0))%2))
  for k,v in [('q',q1),('s',s1),('I',I1),('N',N1),('U',U1),('Ng',G1),('frozen',fr),*led.items()]:
   if k in f.files:check(f[k],v,'actual full stage exact '+k)
   else:mm=meta['omitted'][k];assert list(v.shape)==mm['shape'] and hashlib.sha256(v.tobytes()).hexdigest()==mm['sha256'];checks+=v.size
  assert hashlib.sha256(b''.join(np.asarray(x,dtype='<f8').tobytes() for x in (q1,s1,I1,N1,U1,G1))).hexdigest()==r['digests'][j]
  # Independent actual mass/count by source-origin and bin, not merely sum.
  fmass=led['mixMass'];T0,P0,u0=geom(q,I);S0=q[:,:,0];V0=q[:,:,6];ice0=I.sum(axis=2);Hice0=np.zeros_like(I);mask=I>0
  hh=np.zeros_like(T0);cmask=ice0>0
  if np.any(cmask):hh[cmask]=np.array([K.M.hi(float(x))for x in T0[cmask]])+.5*np.sum(u0[cmask]**2,axis=1)
  Hice0=I*hh[:,:,None];gasKE=.5*(S0-ice0)*np.sum(u0*u0,axis=2);energy0=K.p.cp*(S0-q[:,:,5])*T0+V0*np.vectorize(K.M.hv)(T0)+gasKE+Hice0.sum(axis=2);check(energy0,q[:,:,4],'cohort enthalpy+KE total opening',atol=2e-6)
  imH=fmass*(energy0[:,0]/S0[:,0]-energy0[:,1]/S0[:,1]);check(imH,led['mixPacket'][:,4],'actual mix packet with component H+KE',atol=1e-8,rtol=2e-14)
  Im,im=mix(I,q[:,:,0],fmass);Nm,nm=mix(N,q[:,:,0],fmass);Um,um=mix(U,q[:,:,0],fmass);check(im,led['mixCohortI'],'mix cohort I',atol=1e-14);check(nm,led['mixCohortN'],'mix cohort N',rtol=2e-14);check(um,led['mixFree'],'mix free origin N',rtol=2e-14);qm=sync(q+f['mix_dq'],Im)
  F,FN,H,rr,Re=sediment(qm,Im,Nm,rec[0],1);check(F,led['fallCohortI'],'upper fall per-bin I',atol=1e-12);check(FN,led['fallCohortN'],'upper fall per-bin N',atol=1e-7,rtol=2e-14);check(H.sum(axis=1),led['fallPacket'][:,4],'upper per-bin ice H+KE packet',atol=1e-9,rtol=2e-14);check(rr,led['fallR'],'actual upper cohort radii',atol=1e-12)
  If=Im.copy();If[:,0]+=F;If[:,1]-=F;Nf=Nm.copy();Nf[:,0]+=FN;Nf[:,1]-=FN;qf=sync(qm+f['fall_dq'],If);qr=sync(qf+f['rad_dq'],If);check(qr[:,:,5:],qf[:,:,5:],'radiation fixed phase',atol=1e-14)
  G,GN,H,rr,Re=sediment(qr,If,Nf,rec[0],0);check(G,led['groundCohortI'],'ground per-bin I',atol=1e-12);check(GN,led['groundCohortN'],'ground per-bin N',atol=1e-7,rtol=2e-14);check(H.sum(axis=1),led['groundPacket'][:,4],'ground per-bin ice H+KE packet',atol=1e-9,rtol=2e-14);check(rr,led['groundR'],'actual lower cohort radii',atol=1e-12);Ig=If.copy();Ig[:,0]-=G;Ngas=Nf.copy();Ngas[:,0]-=GN;check(Ig,led['localI'],'local origin ice',atol=1e-12);check(Ngas,led['localN'],'local origin active number',rtol=2e-14);check(Um,led['localU'],'local free origin number',rtol=2e-14);check(Ng+GN,G1,'retained ground origin nucleus number',rtol=2e-14)
  Ih,fi=face(Ig,f['localQ'],f['h_F'],rec[0]);Nh,fn=face(Ngas,f['localQ'],f['h_F'],rec[0]);Uh,fu=face(Um,f['localQ'],f['h_F'],rec[0]);check(fi,led['faceI'],'actual face cohort ice flux',atol=1e-8,rtol=2e-14);check(fn,led['faceN'],'actual face active number flux',rtol=2e-14);check(fu,led['faceU'],'actual face free origin number flux',rtol=2e-14);check(Ih,led['preMicroI'],'actual explicit preMicro ice',atol=1e-12);check(Nh,led['preMicroN'],'actual preMicro active number',rtol=2e-14);check(Uh,led['preMicroU'],'actual preMicro free number',rtol=2e-14)
  # Independent actual Q108 total shared face energy using each cohort's
  # common donor T/u enthalpy and KE component, plus aggregate gas/pressure.
  ql=f['localQ'];Tl,Pl,ul=geom(ql,Ig);S=ql[:,:,0];W=ql[:,:,5];V=ql[:,:,6];ii=Ig.sum(axis=2);hh=np.zeros_like(Tl);mask=ii>0
  if np.any(mask):hh[mask]=np.array([K.M.hi(float(x))for x in Tl[mask]])+.5*np.sum(ul[mask]**2,axis=1)
  He=K.p.cp*(S-W)*Tl+V*np.vectorize(K.M.hv)(Tl)+.5*(S-ii)*np.sum(ul*ul,axis=2)+(Ig*hh[:,:,None]).sum(axis=2)
  piint=(K.p.R*(S-W)+K.p.Rv*V)*Tl;Pi=Pl[:,1];height=piint[:,0]/(K.p.g*S[:,0])*np.log(Pl[:,0]/Pi);E=He+K.p.g*S*z[:,None]+np.column_stack((-Pi*height,Pi*height));pf=.5*(piint[m.l]+piint[m.r]);F=f['h_F'];don=np.where(F>=0,m.l[:,None],m.r[:,None]);j=np.arange(2)[None,:];FE=F*(E[don,j]+pf)/S[don,j];check(FE,led['h_FE'],'actual face H+KE pressure energy with cohort component',atol=.01,rtol=2e-13)
  check(Ih+led['phaseChange'],I1,'finite shared phase cohort changes',atol=1e-12);check(Nh+led['phaseBorn']-led['phaseRelease'],N1,'activation/exhaustion active cohort count',rtol=2e-14);UU=Uh.copy();UU[:,:,:,0]+=led['phaseRelease'].reshape(m.n,2,2,bins).sum(axis=3)-led['phaseBorn'].reshape(m.n,2,2,bins).sum(axis=3);check(UU,U1,'released/activated free origin N',rtol=2e-14);check(q1[:,:,:6],fr[:,:,:6],'micro conserves dry,W,H,momentum');assert np.max(abs(f['representationErrors']))<1e-12 and np.max(abs(f['h_phase_delta']))<1e-12
  # Independent same-state optical sum of all finite bins, one maximally
  # opaque column per sample (all columns reexecuted above).
  if broad and np.any(f['optActive']):
   c=int(np.argmax(f['optTau'].sum(axis=1)));T,PP,u=geom(qf,If);Ts,*_=K.C.ground.surface_decode(s,K.p,K.C.CS,K.C.CD);S=K.C.q101.q83.sun(m,rec);la=np.degrees(np.arcsin(m.xyz[c,2]));alb=.2 if la>=50 else .3 if la<=-50 else .23;flux,meta=K.optical_column(float(Ts[c]),T[c],qf[c],If[c],Nf[c],float(S[c]),float(S[c]/rec[3]),alb);check(meta['sw'][:,0],f['optTau'][c],'independent finite-bin optical depth',atol=1e-10);check(np.array(flux[:4].sum()),np.array(0.),'LW flux closure',atol=1e-9);check(np.array(flux[4:].sum()),np.array(S[c]),'SW flux closure',atol=1e-8);opt.append(dict(case=name,time=t,cell=c,bins=int(np.count_nonzero(If[c])),maxTau=float(meta['sw'][:,0].max())))
  check(s1[:,1]-s[:,1],led['surfaceHeat']+led['condensate_energy']+led['vapour_energy'],'ground finite H+KE and heat',atol=2e-6)
  replays.append(pp.name)
 f=data[name];ss=source['pre_q' if name=='zero' else 'q'];sg=source['pre_s' if name=='zero' else 's'];check(f['q0'],ss,'actual starting q');check(f['s0'],sg,'actual starting ground')
 if r.get('prefix'):
  for k in ('I','N','U','Ng'):check(f[k+'0'],source[k],'exact durable prefix to continuation '+k)
 else:
  oldN=np.zeros((*ss.shape[:2],3)) if name=='zero' else source['N'];check(f['I0'].sum(axis=2),K.Q.constituent(ss)[:,:,2],'conditional split exact total mantle',atol=1e-14);check(f['N0'].sum(axis=2),oldN[:,:,2],'conditional split exact active N',rtol=2e-15);check(f['U0'].sum(axis=2),oldN[:,:,:2],'conditional split exact free/inactive origin N',rtol=2e-15)
 stats=f['stats'];assert np.max(stats[:,8:13])<2e-10
 o0=origins(f['N0'],f['U0'],f['Ng0'],bins);o1=origins(f['N'],f['U'],f['Ng'],bins);originRel=np.asarray(abs(o1-o0)/np.maximum(1.,abs(o0)),float);assert np.max(originRel)<2e-12;orig_res[name]=originRel.tolist();b0=sphere_book(f['q0'],f['s0']);b1=sphere_book(f['q'],f['s']);bb=b1-b0-np.array([0.,0.,r['toa'],r['terrain']],np.longdouble);rr0=np.asarray(abs(bb)/np.maximum(1.,abs(b0)),float);assert np.max(rr0)<2e-10
 if r['failure']:
  args=[f[k].copy()for k in ('q','s','I','N','U','Ng')];old=[x.copy() for x in args]
  try:K.run_step(*args,z,m,r['failure']['record'],K.C.OMEGA,var=var,bins=bins,alpha=alpha,broad=broad,reverse=bool((r['steps']+r.get('offset',0))%2))
  except (ValueError,RuntimeError,ArithmeticError) as e:assert str(e)==r['failure']['message'] and type(e).__name__==r['failure']['type'];assert all(np.array_equal(a,b) for a,b in zip(args,old));guards.append(name)
  else:raise AssertionError('guard unexpectedly accepted')
 summary[name]=dict(accepted=r['accepted'],elapsed=r['accepted']-r['start'],steps=r['steps'],final=r['final'],maxGlobalResidual=stats[:,8:13].max(axis=0).tolist(),independentEndpointResidual=rr0.tolist(),failure=r['failure']);print('verified',name,'steps',r['steps'],flush=True)
# Serial optical prefix saved before restarting the same exact direct
# implementation for final 400 s. Verify full sampled prefix, source and
# checkpoint identity, not a reconstruction of omitted initial steps.
pref=json.load(open(P/'prefix-manifest.txt'));pp=P/pref['file'];assert sha(pp)==pref['sha256'];f=np.load(pp);pstats=f['stats'];assert len(pstats)==pref['steps'] and pstats[-1,0]==pref['accepted'];assert np.max(pstats[:,8:13])<2e-10
old=np.load(P/pref['initialSource']);assert sha(P/pref['initialSource'])==pref['sourceSHA'];sample=P/pref['sample']['name'];assert sha(sample)==pref['sample']['sha256'];a=np.load(sample)
for k,mm in pref['sample']['arrays'].items():assert hashlib.sha256(a[k].tobytes()).hexdigest()==mm['sha256'];assert list(a[k].shape)==mm['shape']
check(a['q0'],old['q'],'conditional source Q150 q exact');check(a['s0'],old['s'],'conditional source Q150 s exact');check(a['I0'].sum(axis=2),K.Q.constituent(old['q'])[:,:,2],'conditional mantle total',atol=1e-14);check(a['N0'].sum(axis=2),old['N'][:,:,2],'conditional N total',rtol=2e-15);check(a['U0'].sum(axis=2),old['N'][:,:,:2],'conditional free/inactive N',rtol=2e-15)
q1,s1,I1,N1,U1,G1,ld,fr=K.run_step(*[a[k]for k in ('q0','s0','I0','N0','U0','Ng0')],z,m,a['record'],K.C.OMEGA,var=.1,bins=3,alpha=1,broad=True,reverse=False)
for k,val in [('q',q1),('s',s1),('I',I1),('N',N1),('U',U1),('Ng',G1),('frozen',fr),*ld.items()]:check(a[k],val,'actual serial prefix sampled replay '+k)
# Conditional origin number conserved across full prefix endpoint, same
# origin labels preserved. Prior inherited ground bank remains unlabelled.
o0=origins(a['N0'],a['U0'],a['Ng0'],3);op=origins(f['N'],f['U'],f['Ng'],3);assert np.max(abs(op-o0)/np.maximum(1.,abs(o0)))<2e-12
resume=data['cohortfastresume'];assert cases['cohortfastresume']['start']==pref['accepted'];forjoin=resume['stats'].copy();idx=[13,14,16,17,18,19];forjoin[:,idx]+=pstats[-1,idx];joined=np.vstack((pstats,forjoin));summary['cohortfastjoined']=dict(accepted=float(joined[-1,0]),elapsed=float(joined[-1,0]-float(old['record'][1]+old['record'][0]/2)),steps=len(joined),final=joined[-1].tolist(),maxGlobalResidual=joined[:,8:13].max(axis=0).tolist(),failure=cases['cohortfastresume']['failure'])
# No-nuclei exact observed prebirth trajectory and first real step.
a=np.load(P/'zero-first.npz');b=np.load(D/'Q-138/held0-step0.npz');check(a['q'],b['q'],'exact zero nuclei Q138 q');check(a['s'],b['s'],'exact zero nuclei Q138 s');a=data['zero']['stats'];b=np.load(D/'Q-138/held0-summary.npz')['stats'][:len(a)];check(a[:,1],b[:,1],'exact zero RH history');check(a[:,7],b[:,9],'exact zero ground history');assert not np.any(data['zero']['I']) and not np.any(data['zero']['N'])
# Actual matched same-start monodisperse Q156 control; compare only overlap.
pre=np.load(D/'Q-156'/'heldfast-prefix.npz')['stats'];res=np.load(D/'Q-156'/'heldfastresume-summary.npz')['stats'].copy();idx=[16,17,18,20,21,22,*range(29,37)];res[:,idx]+=pre[-1,idx];mono=np.vstack((pre,res));clear=np.load(D/'Q-156'/'heldfastclear-summary.npz')['stats'];same=[]
for name,ref in [('cohortfast',mono),('cohortclear',clear)]:
 s=joined if name=='cohortfast' else data[name]['stats'];t=min(s[-1,0],ref[-1,0]);i=np.flatnonzero(s[:,0]==t)[0];j=np.flatnonzero(ref[:,0]==t)[0];same.append(dict(case=name,time=float(t),cohortI=float(s[i,2]+s[i,3]),monoI=float(ref[j,6]+ref[j,7]),cohortSettle=float(s[i,14]),monoSettle=float(ref[j,17]),cohortR=float(s[i,5]),monoR=float(ref[j,9])))
report=dict(checks=checks,replays=replays,prefixReplay=pref['sample']['name'],guards=guards,summary=summary,originCountResidual=orig_res,independentOpticalRows=opt,matchedMono=same,maxAbsoluteErrors=maxerr,sourceSHA={str(f.relative_to(D)):sha(f) for f in [P/'cohorts.py',P/'run.py',P/'verify.py',D/'Q-156/extended.py',D/'Q-161/model.py',D/'Q-144/model.py',D/'Q-155/model.py']})
(P/'verification.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print('PASS',checks,len(replays),guards,flush=True)
