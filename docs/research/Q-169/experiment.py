from model import *
import json,hashlib,io,zipfile
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
prior=json.loads((D/'Q-146/results.json').read_text());q133=json.loads((D/'Q-133/results.json').read_text());q163=json.loads((D/'Q-163/results.json').read_text());m=B.q109.m;W=m.area.astype(np.longdouble)
def save(name,vals):
 f=P/name
 with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
  for k,v in sorted(vals.items()):
   v=np.asarray(v,dtype='<f8');assert np.all(np.isfinite(v));b=io.BytesIO();np.save(b,v,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
 assert f.stat().st_size<=800000,(name,f.stat().st_size)
 return dict(name=name,bytes=f.stat().st_size,sha256=sha(f))
def dg(arr):return hashlib.sha256(b''.join(np.asarray(a,dtype='<f8').tobytes() for a in arr)).hexdigest()
def run(name,source,mode,seconds):
 meta=next(x for x in prior['cases'] if x['name']==source);ref=[np.load(D/'Q-146'/x['name']) for x in meta['files']];x=ref[0];q,C,s,N,Ng,z,Rs,Cps=[x[k].copy() for k in ('q0','C0','s0','N0','Ng0','z','Rs','Cps')];N=F.pack(N);I=K.ice(q)
 opts=dict(q133['cases'][int(meta['source'].split('-')[-1].split('.')[0])],Rs=Rs,Cps=Cps,alpha=meta['alpha']);records=A.q83.forcing(seconds,100.,opts['age']);B0=W@K.book(q,C,s,z,m,opts['omega'],Rs,Cps)[2].astype(np.longdouble);N0=W@(N.sum((1,2))+Ng).astype(np.longdouble);TOA=0;terrain=0;stats=[];files=[];last=None;physical=[]
 oldref=next(c for c in q163['cases'] if c['name']==('above' if source=='above' else 'zero'))
 for j,rec in enumerate(records):
  qq,C0,ss,nn,gg,ii=[a.copy() for a in (q,C,s,N,Ng,I)]
  q,C,s,N,Ng,I,Ld=step(q,C,s,N,Ng,I,z,m,rec,opts,mode);TOA+=W@(Ld['ASR']-Ld['OLR']);terrain+=np.sum(rec[0]*Ld['St'],dtype=np.longdouble)
  b1=W@K.book(q,C,s,z,m,opts['omega'],Rs,Cps)[2].astype(np.longdouble);delta=b1-B0;delta[-2]-=TOA;delta[-1]-=terrain;den=np.maximum(abs(B0),1);den[-1]=max(1,B0[:6].sum()*m.radius*400);err=np.asarray(abs(delta)/den,float);nerr=float(abs(W@(N.sum((1,2))+Ng)-N0)/max(1,N0));assert np.max(err)<2e-11 and nerr<1e-13
  parity=dg((q,C,s,N,Ng))==oldref['physicalDigest'][j] if j<len(oldref['physicalDigest']) else None
  if mode=='clear' or source=='above_zero':assert parity
  st=dict(step=j,elapsed=float(sum(a[0] for a in records[:j+1])),globalIce=float(W@I.sum(1)),representedIce=float(W@K.ice(q).sum(1)),maxRepresentationError=float(abs(I-K.ice(q)).max()),groundN=float(W@Ng),fallKg=float(W@Ld['fall']),settleKg=float(W@Ld['settle']),radiusMax=float(Ld['end_radius'].max()),opticalRows=len(Ld['opt_rowIds']),opticalRadiusMax=float(Ld['opt_radius'].max()),swTauMax=float(Ld['opt_rows'][:,0,0].max(initial=0)),maxTau=float(Ld['opt_rows'][...,0].max(initial=0)),scopeMatches=int(Ld['opt_scopeMatches']),ASR=float(W@Ld['ASR']),OLR=float(W@Ld['OLR']),numberError=nerr,residual=err.tolist(),mantleComplete=int(np.sum(Ld['mantleLedger'][:,7])),parityQ163=parity)
  stats.append(st);print(name,st,flush=True)
  last=dict(**Ld,q0=qq,C0=C0,s0=ss,N0=nn,Ng0=gg,I0=ii,q=q,C=C,s=s,N=N,Ng=Ng,I=I,z=z,area=m.area,edges=np.column_stack((m.l,m.r)),record=rec,Rs=Rs,Cps=Cps)
  physical.append(dg((q,C,s,N,Ng,I)))
 # separate compact full physical archive and optical moments only if needed
 if last:
  # split full stage record into physical and optical, each <=800k.
  files.append(save(f'{name}-last.npz',{k:v for k,v in last.items() if not k.startswith('opt_')}))
  files.append(save(f'{name}-opt.npz',{k:v for k,v in last.items() if k.startswith('opt_')}))
 return dict(name=name,source=source,mode=mode,records=records,acceptedSteps=len(stats),stats=stats,files=files,physicalDigest=physical,sourceFiles=[dict(path='Q-146/'+a['name'],sha256=a['sha256']) for a in meta['files']],omega=opts['omega'],alpha=opts['alpha'],initialNumber=float(N0))
def trace():
 # Actual fixed Q156 trace optical moments; apply to unchanged actual
 # variable-gas Q163 column purely as sensitivity, not a reconstruction.
 t=json.load(open(D/'Q-167/results.json'))['trace'];mom=np.load(D/'Q-167/cohorts.npz')['Q156trace_base'];x=np.load(D/'Q-163/above-last.npz');q,C,s,z,Rs,Cps=[x[k] for k in ('q','C','s','z','Rs','Cps')];_,a=K.geom(q,C,z,Rs,Cps);Ts,_,_=K.ground.surface_decode(s,p,A.CS,A.CD);i=t['cell'];gt,op=Q133.gas_tau(q,C,a,Ts);gt=gt[i:i+1];M=np.zeros((1,2,37,3));M[0,1]=t['area']*mom;S=np.array([100.]);mu=np.array([.4]);alb=np.array([.23]);T=a['T'][i:i+1];Ts=Ts[i:i+1]
 x0=full_flux(Ts,T,gt,0*M,S,mu,alb);x1=full_flux(Ts,T,gt,M,S,mu,alb)
 fields=lambda xx:np.concatenate([v.ravel() for v in xx]);diff=fields(x1)-fields(x0)
 ar=save('trace.npz',dict(gt=gt,M=M,T=T,Ts=Ts,S=S,mu=mu,alb=alb,clear=fields(x0),trace=fields(x1),diff=diff,co2N=op['N'][i],pr=op['pr'][i],actualTraceI=t['iceKgM2'],actualTraceN=t['activeNPerM2']))
 return dict(source='Q-167/cohorts.npz',trace=t,variableColumnSource='Q-163/above-last.npz',column=i,actualT=T.tolist(),actualCO2Column=op['N'][i].tolist(),pressureMid=op['pr'][i].tolist(),maxFluxDifferenceWm2=float(abs(diff).max()),maxTraceTau=float(M[...,0].max()),file=ar,scope='optical-only fixed trace moment applied to actual distinct variable gas rank column; no added physical mass, no reconstruction')
if __name__=='__main__':
 out=[]
 for args in [('clear','above','clear',300.),('zero','above_zero','cloud',300.),('cloud','above','cloud',300.)]:
  r=run(*args);out.append(r);(P/'results.json').write_text(json.dumps(dict(cases=out,trace=trace(),modelSHA=sha(P/'model.py')),indent=2,allow_nan=False)+'\n')
