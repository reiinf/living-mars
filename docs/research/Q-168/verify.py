"""Q168 independent cohort stock/origin transport, energy and actual optical/zero controls."""
from pathlib import Path
import json,hashlib,numpy as np,math,sys
resume_only='--resume-only' in sys.argv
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
for name in (('clearresume',) if resume_only else ('broad','clear','tailclear','tailbroad')):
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
  # Separate per-bin quadrature accumulation: actual geometry, every positive cohort.
  if broad and np.any(f['optActive']):
   rr=K.radius(If,Nf);large=np.argwhere((If>0)&(rr>100e-6));candidates=[c]
   if len(large):candidates.append(int(large[0,0]))
   for cc in sorted(set(candidates)):
    moments=np.zeros((2,37,3));rad=rr[cc]*1e6
    for ll,kk in np.argwhere(If[cc]>0):
     rrr=float(rad[ll,kk]);tt=float(T[cc,ll]);props=K.O.properties(tt,rrr) if rrr<=100 else K.L.properties(tt,rrr)
     aa=Nf[cc,ll,kk]*math.pi*(rrr*1e-6)**2;moments[ll]+=np.vstack(props)*aa
    check(moments[:,0,0],f['optTau'][cc],'independent explicit sum across ALL finite bins',atol=1e-10)
    aa=.2 if np.degrees(np.arcsin(m.xyz[cc,2]))>=50 else .3 if np.degrees(np.arcsin(m.xyz[cc,2]))<=-50 else .23
    flux=K.L.flux_moments(float(Ts[cc]),T[cc],qf[cc],moments,float(S[cc]),float(S[cc]/rec[3]),aa)
    ref,_=K.optical_column(float(Ts[cc]),T[cc],qf[cc],If[cc],Nf[cc],float(S[cc]),float(S[cc]/rec[3]),aa)
    check(flux,ref,'independent Q167 passive broadband matched flux sum',atol=1e-9)
    opt.append(dict(case=name,time=t,cell=cc,largeBins=int(np.count_nonzero((If[cc]>0)&(rad>100))),maxR=float(rad.max())))
  check(s1[:,1]-s[:,1],led['surfaceHeat']+led['condensate_energy']+led['vapour_energy'],'ground finite H+KE and heat',atol=2e-6)
  replays.append(pp.name)
 f=data[name];ss=source['pre_q' if name=='zero' else 'q'];sg=source['pre_s' if name=='zero' else 's'];check(f['q0'],ss,'actual starting q');check(f['s0'],sg,'actual starting ground')
 if r.get('prefix'):
  for k in ('I','N','U','Ng'):check(f[k+'0'],source[k],'exact durable prefix to continuation '+k)
 else:
  oldN=np.zeros((*ss.shape[:2],3)) if name=='zero' else source['N'];check(f['I0'].sum(axis=2),K.Q.constituent(ss)[:,:,2],'conditional split exact total mantle',atol=1e-14);check(f['N0'].sum(axis=2),oldN[:,:,2],'conditional split exact active N',rtol=2e-15);check(f['U0'].sum(axis=2),oldN[:,:,:2],'conditional split exact free/inactive origin N',rtol=2e-15)
 stats=f['stats'];assert np.max(stats[:,8:13])<2e-10
 o0=origins(f['N0'],f['U0'],f['Ng0'],bins);o1=origins(f['N'],f['U'],f['Ng'],bins);originRel=np.asarray(abs(o1-o0)/np.maximum(1.,abs(o0)),float);assert np.max(originRel)<2e-12;orig_res[name]=originRel.tolist();b0=sphere_book(f['q0'],f['s0']);b1=sphere_book(f['q'],f['s']);bb=b1-b0
 if r.get('computationalPrefix'):
  # Only stock endpoint independently verifiable without actual integrated external forcing.
  rr0=np.asarray(abs(bb[:2])/np.maximum(1.,abs(b0[:2])),float);assert np.max(rr0)<2e-10
  assert hashlib.sha256(b''.join(np.asarray(f[k],dtype='<f8').tobytes()for k in ('q','s','I','N','U','Ng'))).hexdigest()==r['endpointDigest']
 else:
  bb-=np.array([0.,0.,r['toa'],r['terrain']],np.longdouble);rr0=np.asarray(abs(bb)/np.maximum(1.,abs(b0)),float);assert np.max(rr0)<2e-10
 if r['failure']:
  args=[f[k].copy()for k in ('q','s','I','N','U','Ng')];old=[x.copy() for x in args]
  try:K.run_step(*args,z,m,r['failure']['record'],K.C.OMEGA,var=var,bins=bins,alpha=alpha,broad=broad,reverse=bool((r['steps']+r.get('offset',0))%2))
  except (ValueError,RuntimeError,ArithmeticError) as e:assert str(e)==r['failure']['message'] and type(e).__name__==r['failure']['type'];assert all(np.array_equal(a,b) for a,b in zip(args,old));guards.append(name)
  else:raise AssertionError('guard unexpectedly accepted')
 summary[name]=dict(accepted=r['accepted'],elapsed=r['accepted']-r['start'],steps=r['steps'],final=r['final'],maxGlobalResidual=stats[:,8:13].max(axis=0).tolist(),independentEndpointResidual=rr0.tolist(),failure=r['failure']);print('verified',name,'steps',r['steps'],flush=True)
if resume_only:
 report=dict(checks=checks,replays=replays,guards=guards,summary=summary,originCountResidual=orig_res,maxAbsoluteErrors=maxerr)
 (P/'verification-resume.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print('PASS resume',checks,len(replays),flush=True);raise SystemExit(0)
# Matched actual Q162 transparent branch starts with a >100 um cohort.
# Reproduce the old guard on opening immutable state, then compare actual
# broad/transparent new stage from identical state, never retrofit history.
import importlib.util,sys
sp=importlib.util.spec_from_file_location('q168_old_q162',D/'Q-162/cohorts.py');old=importlib.util.module_from_spec(sp);sys.modules[sp.name]=old;sp.loader.exec_module(old)
f=data['tailbroad'];g=data['tailclear']
for k in ('q0','s0','I0','N0','U0','Ng0'):check(f[k],g[k],'tail exact same-start '+k)
rr=K.radius(f['I0'],f['N0']);assert np.any((f['I0']>0)&(rr>100e-6))
try:old.validate(f['q0'],f['I0'],f['N0'],z,True)
except ValueError as e:assert 'Q144 independent optical guard' in str(e);oldGuard=str(e)
else:raise AssertionError('old guard should reject actual >100um archived state')
G=K.validate(f['q0'],f['I0'],f['N0'],z,True);assert np.all(G['r']<=250e-6);newOpening=dict(maxR=float(rr.max()),largeBins=int(np.count_nonzero((rr>100e-6)&(f['I0']>0))),iceKg=float(A@np.where(rr>100e-6,f['I0'],0.).sum(axis=(1,2))),oldGuard=oldGuard)
assert any(x.get('case')=='tailbroad' and x.get('largeBins',0)>0 for x in opt)
same=[]
for a,b in [('broad','clear'),('tailbroad','tailclear')]:
 sf=data[a]['stats'];sc=data[b]['stats'];t=min(sf[-1,0],sc[-1,0]);v=sf[np.flatnonzero(sf[:,0]==t)[0]];w=sc[np.flatnonzero(sc[:,0]==t)[0]];same.append(dict(broad=a,clear=b,time=float(t),broadIce=float(v[2]+v[3]),clearIce=float(w[2]+w[3]),broadSettle=float(v[14]),clearSettle=float(w[14]),broadR=float(v[5]),clearR=float(w[5])))
report=dict(checks=checks,replays=replays,guards=guards,summary=summary,originCountResidual=orig_res,independentOpticalRows=opt,maxAbsoluteErrors=maxerr,matched=same,actualTailOpening=newOpening,sourceSHA={str(f.relative_to(D)):sha(f) for f in [P/'cohorts.py',P/'run.py',P/'verify.py',D/'Q-162/cohorts.py',D/'Q-167/model.py',D/'Q-144/model.py',D/'Q-155/model.py']})
(P/'verification.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print('PASS',checks,len(replays),guards,flush=True)
