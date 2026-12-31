from model import *
import json,hashlib,io,zipfile
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
prior=json.loads((D/'Q-146/results.json').read_text());q133=json.loads((D/'Q-133/results.json').read_text());m=B.q109.m;W=m.area.astype(np.longdouble)
def save(name,vals):
 f=P/name
 with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
  for k,v in sorted(vals.items()):
   v=np.asarray(v,dtype='<f8');assert np.all(np.isfinite(v));b=io.BytesIO();np.save(b,v,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
 assert f.stat().st_size<=800000
 return dict(name=name,bytes=f.stat().st_size,sha256=sha(f))
def run(name,source,mode,seconds=500.):
 meta=next(x for x in prior['cases'] if x['name']==source);ref=[np.load(D/'Q-146'/x['name']) for x in meta['files']];x=ref[0];q,C,s,N,Ng,z,Rs,Cps=[x[k].copy() for k in ('q0','C0','s0','N0','Ng0','z','Rs','Cps')]
 opts=dict(q133['cases'][int(meta['source'].split('-')[-1].split('.')[0])],Rs=Rs,Cps=Cps,alpha=meta['alpha']);records=A.q83.forcing(seconds,100.,opts['age']);assert all(np.array_equal(records[j],ref[j]['record']) for j in range(len(ref)))
 B0=W@K.book(q,C,s,z,m,opts['omega'],Rs,Cps)[2].astype(np.longdouble);N0=W@(N.sum((1,2))+Ng).astype(np.longdouble);TOA=0;terrain=0;stats=[];files=[];last=None;failure=None;physical=[]
 for j,rec in enumerate(records):
  qq,C0,ss,nn,gg=[a.copy() for a in (q,C,s,N,Ng)]
  try:qn,cn,sn,nn1,gn,Ld=step(q,C,s,N,Ng,z,m,rec,opts,mode)
  except RadiusGuard as e:
   assert all(np.array_equal(a,b) for a,b in zip((qq,C0,ss,nn,gg),(q,C,s,N,Ng)));failure=dict(**e.detail,attemptedStep=j,record=list(rec),inputUnchanged=True);break
  q,C,s,N,Ng=qn,cn,sn,nn1,gn;TOA+=W@(Ld['ASR']-Ld['OLR']);terrain+=np.sum(rec[0]*Ld['St'],dtype=np.longdouble)
  b1=W@K.book(q,C,s,z,m,opts['omega'],Rs,Cps)[2].astype(np.longdouble);delta=b1-B0;delta[-2]-=TOA;delta[-1]-=terrain;den=np.maximum(abs(B0),1);den[-1]=max(1,B0[:6].sum()*m.radius*400);err=np.asarray(abs(delta)/den,float);nerr=float(abs(W@(N.sum((1,2))+Ng)-N0)/max(1,N0));assert np.max(err)<2e-11 and nerr<1e-13
  if meta['n']==0:assert np.max(K.ice(q))==0 and not np.any(N) and not np.any(Ng)
  Rr=Ld['end_radius'];ij=np.unravel_index(Rr.argmax(),Rr.shape)
  st=dict(step=j,elapsed=float(sum(a[0] for a in records[:j+1])),globalIce=float(W@K.ice(q).sum(1)),active=float(W@N[:,:,2].sum(1)),groundN=float(W@Ng),fallKg=float(W@Ld['fall']),settleKg=float(W@Ld['settle']),fallNumber=float(W@Ld['fallN']),settleNumber=float(W@Ld['settleN']),radiusMax=float(Rr.max()),maxRadiusCell=int(ij[0]),maxRadiusLayer=int(ij[1]),maxRadiusT=float(Ld['end_T'][ij]),maxRadiusP=float(Ld['end_pressure'][ij]),maxRe=float(Ld['end_Re'].max()),numberError=nerr,residual=err.tolist(),events=len(Ld['events']))
  if mode=='finiteRe':
   st.update(maxKnD=float(Ld['end_KnD'].max()),maxMach=float(Ld['end_Mach'].max()),maxTau=float(Ld['end_tau'].max()),maxForceResidual=float(abs(Ld['end_force']).max()),RgRange=[float(Ld['end_Rgas'].min()),float(Ld['end_Rgas'].max())])
   if source=='above' and j==1:
    # Compact actual formerly rejected candidate, state and terminal
    # diagnostic only; full stage reproducible by the exact record.
    files.append(save('cross35.npz',dict(q=q,C=C,s=s,N=N,Ng=Ng,z=z,record=rec,Rs=Rs,Cps=Cps,**{k:v for k,v in Ld.items() if k.startswith('end_')})))
  stats.append(st);print(name,st,flush=True)
  last=dict(**Ld,q0=qq,C0=C0,s0=ss,N0=nn,Ng0=gg,q=q,C=C,s=s,N=N,Ng=Ng,z=z,area=m.area,edges=np.column_stack((m.l,m.r)),record=rec,Rs=Rs,Cps=Cps)
  physical.append(hashlib.sha256(b''.join(np.asarray(a,dtype='<f8').tobytes() for a in (q,C,s,N,Ng))).hexdigest())
 if last:files.append(save(f'{name}-last.npz',last))
 if failure:print(name,'GUARD',failure,flush=True)
 return dict(name=name,source=source,mode=mode,records=records,requestedSteps=len(records),acceptedSteps=len(stats),stats=stats,guard=failure,files=files,physicalDigest=physical,sourceFiles=[dict(path='Q-146/'+a['name'],sha256=a['sha256']) for a in meta['files']],omega=opts['omega'],alpha=opts['alpha'],initialNumber=float(N0))
if __name__=='__main__':
 out=[]
 for args in [('finite','above','finiteRe'),('fixed','above','fixed'),('legacy','above','legacyDynamic',200.),('zero','above_zero','finiteRe'),('zero_fixed','above_zero','fixed')]:
  r=run(*args);out.append(r);(P/'results.json').write_text(json.dumps(dict(cases=out,modelSHA=sha(P/'model.py')),indent=2,allow_nan=False)+'\n')
