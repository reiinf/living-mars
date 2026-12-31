from model import *
import json,hashlib,io,zipfile
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
prior=json.loads((D/'Q-146/results.json').read_text());q133=json.loads((D/'Q-133/results.json').read_text());q169=json.loads((D/'Q-169/results.json').read_text());m=B.q109.m;W=m.area.astype(np.longdouble)
def save(name,vals):
 f=P/name
 with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
  for k,v in sorted(vals.items()):
   v=np.asarray(v,dtype='<f8');assert np.all(np.isfinite(v));b=io.BytesIO();np.save(b,v,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
 assert f.stat().st_size<=800000,(name,f.stat().st_size)
 return dict(name=name,bytes=f.stat().st_size,sha256=sha(f))
def dg(arr):return hashlib.sha256(b''.join(np.asarray(a,dtype='<f8').tobytes() for a in arr)).hexdigest()
def book(q,C,s,N,Ng,V,vl,I,z,opts,Sl=None):
 Sl=np.zeros(len(q)) if Sl is None else Sl;_,a=geom(q,C,z,opts['Rs'],opts['Cps'],V,vl,I)
 J=B.q84.Jdensity(m,a['s'],a['u'],opts['omega']).sum(1)+opts['omega']*m.radius**2*np.sum(m.xyz[:,:2]**2,axis=1)*s[:,0]+s[:,3]
 E=a['E'].sum(1)+s[:,1]+s[:,2]+G*z*s[:,0]
 dry=W@C.sum(1).astype(np.longdouble);water=W@(V.sum(1,dtype=np.longdouble)+vl.sum(1,dtype=np.longdouble)+I.sum(1,dtype=np.longdouble)+s[:,0]+Sl);num=W@(N.sum((1,2),dtype=np.longdouble)+Ng);return np.r_[dry,water,W@E,W@J,num]
def seedtrace(q,C,s,N,Ng,V,vl,I,z,opts):
 x=json.load(open(D/'Q-156/rejected-candidates.txt'))['heldfastresume']['opticalCandidates'][0];i,j=257,1;old=book(q,C,s,N,Ng,V,vl,I,z,opts);ice=x['iceKgM2'];n=x['activeNPerM2'];assert V[i,j]>ice and N[i,j,0]>n
 V[i,j],vl[i,j],verr=exact_add(V[i,j],vl[i,j],-ice);I[i,j]=ice;N[i,j,0],N[i,j,3],nerr=exact_add(N[i,j,0],N[i,j,3],-n);N[i,j,2]=n;q=view(q,V,vl,I);check(q,C,V,vl,I,N)
 assert q[i,j,5]==q[i,j,6] and I[i,j]>0
 new=book(q,C,s,N,Ng,V,vl,I,z,opts);assert np.max(abs(new-old)/np.maximum(1,abs(old)))<1e-14
 r=radius(q,C,V,vl,I,N,z,opts['Rs'],opts['Cps']);return q,dict(source=x,conditionalCell=i,layer=j,initialV=float(V[i,j]),initialVlo=float(vl[i,j]),initialI=float(I[i,j]),q8Ice=float(K.ice(q)[i,j]),initialActive=float(N[i,j,2]),nucleusLow=float(N[i,j,3]),vapourResidual=verr,nucleusResidual=nerr,actualT=float(r['T'][i,j]),actualP=float(r['pressure'][i,j]),actualRadius=float(r['radius'][i,j]),actualRe=float(r['Re'][i,j]),actualKnD=float(r['KnD'][i,j]),actualMach=float(r['Mach'][i,j]))
def run(name,source,mode,seconds,trace=False):
 meta=next(x for x in prior['cases'] if x['name']==source);ref=[np.load(D/'Q-146'/x['name']) for x in meta['files']];x=ref[0];q,C,s,N,Ng,z,Rs,Cps=[x[k].copy() for k in ('q0','C0','s0','N0','Ng0','z','Rs','Cps')];N=F.pack(N);V=q[:,:,6].copy();vl=np.zeros_like(V);I=K.ice(q)
 opts=dict(q133['cases'][int(meta['source'].split('-')[-1].split('.')[0])],Rs=Rs,Cps=Cps,alpha=meta['alpha']);records=A.q83.forcing(seconds,100.,opts['age']);seed=None
 if trace:q,seed=seedtrace(q,C,s,N,Ng,V,vl,I,z,opts)
 Sl=np.zeros(len(q));B0=book(q,C,s,N,Ng,V,vl,I,z,opts,Sl);TOA=0;terrain=0;stats=[];files=[];last=None;physical=[];old=[a.copy() for a in (q,C,s,N,Ng,I)] if not trace else None
 for j,rec in enumerate(records):
  qq,C0,ss,nn,gg,v0,l0,i0=[a.copy() for a in (q,C,s,N,Ng,V,vl,I)];q,C,s,N,Ng,V,vl,I,Ld=step(q,C,s,N,Ng,V,vl,I,z,m,rec,opts,mode,Sl);Sl=Ld['surfaceLow1'];TOA+=W@(Ld['ASR']-Ld['OLR']);terrain+=np.sum(rec[0]*Ld['St'],dtype=np.longdouble)
  b1=book(q,C,s,N,Ng,V,vl,I,z,opts,Sl);delta=b1-B0;delta[-3]-=TOA;delta[-2]-=terrain;den=np.maximum(abs(B0),1);den[-2]=max(1,B0[:6].sum()*m.radius*400);err=np.asarray(abs(delta)/den,float);assert np.max(err)<2e-11,err
  parity=None
  if old is not None:
   oldout=O.step(*old,z,m,rec,opts,mode);old=list(oldout[:6]);parity=[float(np.max(abs(a-b))) for a,b in zip((q,C,s,N,Ng,I),old)]
  st=dict(step=j,elapsed=float(sum(a[0] for a in records[:j+1])),globalIce=float(W@I.sum(1)),globalVlow=float(W@vl.sum(1)),globalSurfaceLow=float(W@Sl),subUlpIceRows=int(np.sum((I>0)&(K.ice(q)==0))),maxRepresentationError=float(abs(I-K.ice(q)).max()),groundN=float(W@Ng),fallKg=float(W@Ld['fall']),settleKg=float(W@Ld['settle']),radiusMax=float(Ld['end_radius'].max()),opticalRows=len(Ld['opt_rowIds']),swTauMax=float(Ld['opt_rows'][:,0,0].max(initial=0)),maxTau=float(Ld['opt_rows'][...,0].max(initial=0)),ASR=float(W@Ld['ASR']),OLR=float(W@Ld['OLR']),residual=err.tolist(),mantleComplete=int(np.sum(Ld['events'][:,10])),parityQ169=parity)
  stats.append(st);print(name,st,flush=True)
  last=dict(**Ld,q0=qq,C0=C0,s0=ss,N0=nn,Ng0=gg,V0=v0,vl0=l0,I0=i0,q=q,C=C,s=s,N=N,Ng=Ng,V=V,vl=vl,I=I,z=z,area=m.area,edges=np.column_stack((m.l,m.r)),record=rec,Rs=Rs,Cps=Cps)
  physical.append(dg((q,C,s,N,Ng,V,vl,I,Sl)))
 if last:
  files.append(save(f'{name}-last.npz',{k:v for k,v in last.items() if not k.startswith('opt_')}));files.append(save(f'{name}-opt.npz',{k:v for k,v in last.items() if k.startswith('opt_')}))
 return dict(name=name,source=source,mode=mode,records=records,acceptedSteps=len(stats),stats=stats,files=files,physicalDigest=physical,sourceFiles=[dict(path='Q-146/'+a['name'],sha256=a['sha256']) for a in meta['files']],omega=opts['omega'],alpha=opts['alpha'],seed=seed)
if __name__=='__main__':
 out=[]
 for args in [('clear','above','clear',300.),('zero','above_zero','cloud',300.),('cloud','above','cloud',300.),('trace','above','clear',100.,True),('trace_cloud','above','cloud',100.,True)]:
  r=run(*args);out.append(r);(P/'results.json').write_text(json.dumps(dict(cases=out,modelSHA=sha(P/'model.py')),indent=2,allow_nan=False)+'\n')
