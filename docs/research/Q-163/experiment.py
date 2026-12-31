from model import *
import json,hashlib,io,zipfile
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
prior=json.loads((D/'Q-146/results.json').read_text());q133=json.loads((D/'Q-133/results.json').read_text());q157=json.loads((D/'Q-157/results.json').read_text());m=B.q109.m;W=m.area.astype(np.longdouble)
def save(name,vals):
 f=P/name
 with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
  for k,v in sorted(vals.items()):
   v=np.asarray(v,dtype='<f8');assert np.all(np.isfinite(v));b=io.BytesIO();np.save(b,v,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
 assert f.stat().st_size<=800000
 return dict(name=name,bytes=f.stat().st_size,sha256=sha(f))
def digest(arr):return hashlib.sha256(b''.join(np.asarray(a,dtype='<f8').tobytes() for a in arr)).hexdigest()
def run(name,source,mode,seconds):
 meta=next(x for x in prior['cases'] if x['name']==source);ref=[np.load(D/'Q-146'/x['name']) for x in meta['files']];x=ref[0];initial=[x[k].copy() for k in ('q0','C0','s0','N0','Ng0')];q,C,s,N,Ng=[a.copy() for a in initial];N=pack(N);z,Rs,Cps=[x[k].copy() for k in ('z','Rs','Cps')]
 opts=dict(q133['cases'][int(meta['source'].split('-')[-1].split('.')[0])],Rs=Rs,Cps=Cps,alpha=meta['alpha']);records=A.q83.forcing(seconds,100.,opts['age']) if source!='held' else [a['record'].tolist() for a in ref]
 B0=W@K.book(q,C,s,z,m,opts['omega'],Rs,Cps)[2].astype(np.longdouble);N0=W@(N.sum((1,2))+Ng).astype(np.longdouble);TOA=0;terrain=0;stats=[];files=[];last=None;physical=[];old=[a.copy() for a in initial]
 oldref=next((x for x in q157['cases'] if x['name']==('finite' if source=='above' else 'zero' if source=='above_zero' else '')),None)
 for j,rec in enumerate(records):
  qq,C0,ss,nn,gg=[a.copy() for a in (q,C,s,N,Ng)];q,C,s,N,Ng,Ld=step(q,C,s,N,Ng,z,m,rec,opts,mode)
  oldout=Q.step(*old,z,m,rec,opts,mode);old=list(oldout[:5]);oldL=oldout[5]
  if oldref is not None:assert digest(old)==oldref['physicalDigest'][j]
  exact_support(q,N,'accepted');TOA+=W@(Ld['ASR']-Ld['OLR']);terrain+=np.sum(rec[0]*Ld['St'],dtype=np.longdouble)
  b1=W@K.book(q,C,s,z,m,opts['omega'],Rs,Cps)[2].astype(np.longdouble);delta=b1-B0;delta[-2]-=TOA;delta[-1]-=terrain;den=np.maximum(abs(B0),1);den[-1]=max(1,B0[:6].sum()*m.radius*400);err=np.asarray(abs(delta)/den,float);nerr=float(abs(W@(N.sum((1,2))+Ng)-N0)/max(1,N0));assert np.max(err)<2e-11 and nerr<1e-13
  oi=K.ice(old[0]);orphan=np.where((oi>0)&(old[3][:,:,2]==0),oi,0.);led=Ld['mantleLedger'];complete=led[led[:,7]==1];support=(K.ice(q)>0)&(N[:,:,2]>0);oldSupport=(oi>0)&(old[3][:,:,2]>0);resolved=support&oldSupport&(K.ice(q)>1e-9)&(oi>1e-9)
  resolvedI=float(np.max(abs(K.ice(q)[resolved]-oi[resolved]),initial=0));resolvedR=float(np.max(abs(Ld['end_radius'][resolved]-oldL['end_radius'][resolved]),initial=0))
  st=dict(step=j,elapsed=float(sum(a[0] for a in records[:j+1])),globalIce=float(W@K.ice(q).sum(1)),oldGlobalIce=float(W@oi.sum(1)),oldOrphanRows=int(np.count_nonzero(orphan)),oldMaxOrphanKgM2=float(orphan.max()),oldGlobalOrphanKg=float(W@orphan.sum(1)),newOrphanRows=0,completeEvents=len(complete),completeIceKg=float(sum(W[int(r[0])]*r[2] for r in complete)),releasedCount=float(sum(W[int(r[0])]*r[5] for r in complete)),minRepresentedActive=float(N[:,:,2][support].min(initial=np.inf)) if support.any() else 0.,radiusMax=float(Ld['end_radius'].max()),maxIcePacketError=float(Ld['icePacketError'].max()),wellResolvedRows=int(resolved.sum()),wellResolvedIceAbsErrorKgM2=resolvedI,wellResolvedRadiusAbsErrorM=resolvedR,stateMaxDiff=[float(np.max(abs(a-b))) for a,b in zip((q,C,s,N[:,:,:3],Ng),old)],compensatedEligibleNumber=float(W@N[:,:,3].sum(1)),maxCompensatedResidual=float(abs(led[:,20]).max(initial=0)),numberError=nerr,residual=err.tolist(),oldDigest=digest(old))
  if meta['n']==0:assert digest([q,C,s,N[:,:,:3],Ng])==digest(old) and not np.any(N[:,:,3])
  stats.append(st);print(name,st,flush=True)
  last=dict(**Ld,q0=qq,C0=C0,s0=ss,N0=nn,Ng0=gg,q=q,C=C,s=s,N=N,Ng=Ng,z=z,area=m.area,edges=np.column_stack((m.l,m.r)),record=rec,Rs=Rs,Cps=Cps,oldOrphan=orphan,oldIce=oi,oldN=old[3])
  physical.append(digest([q,C,s,N,Ng]))
 files.append(save(f'{name}-last.npz',last))
 return dict(name=name,source=source,mode=mode,records=records,acceptedSteps=len(stats),stats=stats,files=files,physicalDigest=physical,sourceFiles=[dict(path='Q-146/'+a['name'],sha256=a['sha256']) for a in meta['files']],omega=opts['omega'],alpha=opts['alpha'],initialNumber=float(N0))
def trace():
 src=D/'Q-156/rejected-candidates.txt';x=json.loads(src.read_text())['heldfastresume']['opticalCandidates'][0];i=x['iceKgM2'];n=x['activeNPerM2'];r=M.radius(i,n,RD);area=m.area[x['cell']];drag=Q.D155.drag(x['temperatureK'],x['pressurePa'],r);assert r>100e-6 and 0<n*area<1 and i>0
 # Candidate contains no full q/W/H/composition; do not reconstruct an
 # atmosphere or claim a kinetic update. It passes scalar positive support,
 # but retains original optical guard. No count/ice rounding.
 return dict(source=str(src.relative_to(D)),sourceSHA=sha(src),actual=x,derivedRadiusM=r,cellAreaM2=float(area),representedNumber=float(n*area),iceKg=float(i*area),scalarSupport=True,opticalDomainAccepted=False,pureCO2DragDiagnostic={k:float(drag[k]) for k in ('v','Re','KnD','Mach')})
if __name__=='__main__':
 out=[]
 for args in [('above','above','finiteRe',500.),('zero','above_zero','finiteRe',500.),('held','held','fixed',173.)]:
  r=run(*args);out.append(r);(P/'results.json').write_text(json.dumps(dict(cases=out,trace=trace(),modelSHA=sha(P/'model.py')),indent=2,allow_nan=False)+'\n')
