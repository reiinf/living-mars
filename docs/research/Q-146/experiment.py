from bridge import *
import json,hashlib,io,zipfile
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
prior=json.loads((D/'Q-133/results.json').read_text());m=B.q109.m;W=m.area.astype(np.longdouble)
def save(name,vals):
 f=P/name
 with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
  for k,v in sorted(vals.items()):
   v=np.asarray(v,dtype='<f8');assert np.all(np.isfinite(v));b=io.BytesIO();np.save(b,v,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
 assert f.stat().st_size<=800000
 return dict(name=name,bytes=f.stat().st_size,sha256=sha(f))
def actual_open(idx,seed):
 x=np.load(D/'Q-133'/f'case-{idx}.npz');opts=prior['cases'][idx];q,C,s,z,bank=[x[k].copy() for k in ('initial_q','initial_C','initial_s','z','bank')]
 Rs,Cps=np.array(opts['Rs']),np.array(opts['Cps']);opts=dict(opts,Rs=Rs,Cps=Cps)
 if seed:
  # Build a dry atmosphere from exact actual IX species stocks at archived
  # cold temperatures, with finite archived separate Q101 ground bank.
  # Prescribed initial thermal redistribution is an explicit experiment,
  # not a claim that IX atmospheric water was initially present.
  T=x['initial_T'];u=q[:,:,1:4]/q[:,:,0,None];q[:,:,:]=0;d=C.sum(-1);q[:,:,0]=d;q[:,:,1:4]=d[:,:,None]*u;q[:,:,4]=(C@Cps)*T+.5*d*np.sum(u*u,axis=2)
  Ts=np.load(D/'Q-133/case-3.npz')['initial_s'];s=Ts.copy()
  assert np.array_equal(s[:,0],bank)
  qdry=q.copy();sdry=s.copy();_,a=geom(q,C,z,Rs,Cps);eligible=np.flatnonzero((bank>0)&(T[:,1]>=189)&(T[:,1]<=215));assert len(eligible)>0
  # finite source test above or below critical supersaturation, same water/energy.
  for j in eligible:
   Pa=a['Pi'][j];ratio=seed;es=M.psat(T[j,1])*ratio;v=es*a['r'][j,1]/(p.Rv*(Pa-es));assert 0<v<bank[j]
   q[j,1,0]+=v;q[j,1,5]=v;q[j,1,6]=v;q[j,1,1:4]+=v*u[j,1];q[j,1,4]+=v*(M.hv(T[j,1])+.5*np.dot(u[j,1],u[j,1]));s[j,0]-=v
  _,b=geom(q,C,z,Rs,Cps);s[:,1]-=(b['E']-a['E']).sum(1)+G*z*(s[:,0]-sdry[:,0]);s[:,3]-=B.q84.Jdensity(m,b['s'],b['u'],opts['omega']).sum(1)-B.q84.Jdensity(m,a['s'],a['u'],opts['omega']).sum(1)+opts['omega']*m.radius**2*np.sum(m.xyz[:,:2]**2,axis=1)*(s[:,0]-sdry[:,0])
  ground.surface_decode(s,p,A.CS,A.CD)
  assert np.max(abs(s[:,0]+q[:,:,5].sum(1)-bank))<1e-12
  _,_,b0,*_=book(qdry,C,sdry,z,m,opts['omega'],Rs,Cps);_,_,b1,*_=book(q,C,s,z,m,opts['omega'],Rs,Cps);assert np.max(abs(b0-b1))<.1
 return q,C,s,z,bank,opts,x['records']
def run(name,idx,n,seed=0,legacy=False,alpha=1.):
 if legacy:
  x=np.load(D/'Q-138/peri0-step0.npz');q=x['q0'].copy();s=x['s0'].copy();z=np.load(D/'Q-132/peri-cumulative.npz')['z'];bank=np.load(D/'Q-132/peri-cumulative.npz')['bank'];c=prior['cases'][0];Rs=np.asarray(c['Rs']);Cps=np.asarray(c['Cps']);xx=np.load(D/'Q-133/case-0.npz')['initial_C'];frac=xx/xx.sum(-1)[...,None];C=(q[:,:,0]-q[:,:,5])[...,None]*frac;opts=dict(Rs=Rs,Cps=Cps,omega=B.OMEGA,K=1000.,r=3e-6,k=3e-7,fall=True,settle=True);records=[x['record']];N=x['N0'].copy();Ng=x['Ng0'].copy()
 else:
  q,C,s,z,bank,opts,records=actual_open(idx,seed);Rs,Cps=opts['Rs'],opts['Cps'];N,Ng=initn(q,C,z,n,Rs,Cps)
 opts['alpha']=alpha
 B0=W@book(q,C,s,z,m,opts['omega'],Rs,Cps)[2].astype(np.longdouble);N0=W@(N.sum((1,2))+Ng).astype(np.longdouble);TOA=0;torque=0;stats=[];files=[];qstart=q.copy();Cstart=C.copy();sstart=s.copy()
 for j,rec in enumerate(records):
  qq,C0,ss,nn,gg=[a.copy() for a in (q,C,s,N,Ng)]
  q,C,s,N,Ng,L=step(q,C,s,N,Ng,z,m,rec,opts)
  TOA+=W@(L['ASR']-L['OLR']);torque+=np.sum(rec[0]*L['St'],dtype=np.longdouble)
  b1=W@book(q,C,s,z,m,opts['omega'],Rs,Cps)[2].astype(np.longdouble);delta=b1-B0;delta[-2]-=TOA;delta[-1]-=torque;den=np.maximum(abs(B0),1);den[-1]=max(1,B0[:6].sum()*m.radius*400);err=np.asarray(abs(delta)/den,float);nerr=float(abs(W@(N.sum((1,2))+Ng)-N0)/max(1,N0));assert np.max(err)<2e-11 and nerr<1e-13
  _,a=geom(q,C,z,Rs,Cps);S=np.array([[saturation(a['T'][i,k],a['Pb'][i] if k==0 else a['Pi'][i],a['r'][i,k],q[i,k,6]) for k in range(2)] for i in range(len(q))])
  st=dict(step=j,maxS=float(S.max()),globalIce=float(W@ice(q).sum(1)),active=float(W@N[:,:,2].sum(1)),groundN=float(W@Ng),numberError=nerr,residual=err.tolist(),events=len(L['events']))
  if n==0:assert not np.any(ice(q)>1e-12)
  stats.append(st);files.append(save(f'{name}-{j}.npz',dict(**L,q0=qq,C0=C0,s0=ss,N0=nn,Ng0=gg,q=q,C=C,s=s,N=N,Ng=Ng,z=z,area=m.area,edges=np.column_stack((m.l,m.r)),record=rec,Rs=Rs,Cps=Cps)))
  print(name,st,flush=True)
 parity=None
 if legacy:parity=[float(np.max(abs(q-x['q']))),float(np.max(abs(s-x['s']))),float(np.max(abs(N-x['N'])))]
 return dict(name=name,source='Q-138/peri0-step0.npz' if legacy else f'Q-133/case-{idx}.npz',n=n,seedS=seed,alpha=alpha,stats=stats,files=files,legacyParity=parity,bankKg=float(W@bank),initialDryKg=np.asarray(W@Cstart.sum(1),float).tolist(),initialNumber=float(N0))
if __name__=='__main__':
 out=[]
 for args in [('legacy',0,0,0,True),('dry',2,0),('warm',3,.2),('below',5,.2,1.05),('above_zero',5,0,2.),('above',5,.2,2.),('held',8,.2,2.,False,.05)]:
  try:r=run(*args);out.append(r)
  except (ValueError,ArithmeticError,AssertionError) as e:
   print(args[0],'BLOCKER',type(e).__name__,str(e),flush=True);out.append(dict(name=args[0],failure=str(e),type=type(e).__name__))
  (P/'results.json').write_text(json.dumps(dict(cases=out,bridgeSHA=sha(P/'bridge.py')),indent=2,allow_nan=False)+'\n')
