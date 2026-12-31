from model import *
import json,hashlib,io,zipfile
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
prior=json.loads((D/'Q-175/results.json').read_text());q133=json.loads((D/'Q-133/results.json').read_text());m=B.q109.m;W=m.area.astype(np.longdouble)
def save(name,vals):
 f=P/name
 with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
  for k,v in sorted(vals.items()):
   v=np.asarray(v,dtype='<f8');assert np.all(np.isfinite(v));b=io.BytesIO();np.save(b,v,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
 assert f.stat().st_size<=800000,(name,f.stat().st_size)
 return dict(name=name,bytes=f.stat().st_size,sha256=sha(f))
def dg(arr):return hashlib.sha256(b''.join(np.asarray(a,dtype='<f8').tobytes() for a in arr)).hexdigest()
def book(q,C,s,N,Ng,V,vl,I,Sl,z,opts):
 _,a=X.geom(q,C,z,opts['Rs'],opts['Cps'],V,vl,I);J=B.q84.Jdensity(m,a['s'],a['u'],opts['omega']).sum(1)+opts['omega']*m.radius**2*np.sum(m.xyz[:,:2]**2,axis=1)*s[:,0]+s[:,3];E=a['E'].sum(1)+s[:,1]+s[:,2]+G*z*s[:,0]
 dry=W@C.sum(1).astype(np.longdouble);water=W@(V.sum(1,dtype=np.longdouble)+vl.sum(1,dtype=np.longdouble)+I.sum(1,dtype=np.longdouble)+s[:,0]+Sl);num=W@(N.sum((1,2),dtype=np.longdouble)+Ng);return np.r_[dry,water,W@E,W@J,num]
def snapshot(q,C,s,N,Ng,V,vl,I,Sl):return [a.copy() for a in (q,C,s,N,Ng,V,vl,I,Sl)]
def run(name,seconds=800.):
 source=D/'Q-175'/f'{name}-last.npz';x=np.load(source);q,C,s,N,Ng,V,vl,I,Sl,z,Rs,cp=[x[k].copy() for k in ('q','C','s','N','Ng','V','vl','I','surfaceLow1','z','Rs','Cps')]
 opts=dict(q133['cases'][5],Rs=Rs,Cps=cp,alpha=1.);records=A.q83.forcing(seconds,100.,opts['age']);base=next(a for a in prior['cases'] if a['name']==name);prefix=len(base['records']);start=float(100*prefix);mode='clear' if name=='clear' else 'cloud';assert np.array_equal(records[:prefix],base['records']);records=records[prefix:]
 assert dg((q,C,s,N,Ng,V,vl,I,Sl))==base['physicalDigest'][-1]
 B0=book(q,C,s,N,Ng,V,vl,I,Sl,z,opts);ori=np.load(D/'Q-146/above-0.npz');q0,c0,s0,n0,g0=[ori[k].copy()for k in ('q0','C0','s0','N0','Ng0')];v0=q0[:,:,6].copy();zero=np.zeros_like(v0);orig=book(q0,c0,s0,F.pack(n0),g0,v0,zero,K.ice(q0),np.zeros(len(q0)),z,opts)
 oldToa=np.sum([np.longdouble(a['ASR'])-a['OLR'] for a in base['stats']],dtype=np.longdouble);TOA=0;terrain=0;stats=[];files=[];last=None;physical=[];failure=None
 for j,rec in enumerate(records):
  pre=snapshot(q,C,s,N,Ng,V,vl,I,Sl)
  try:qn,cn,sn,nn,gn,vn,ln,In,Ld=step(q,C,s,N,Ng,V,vl,I,z,m,rec,opts,mode,Sl)
  except (ValueError,ArithmeticError) as e:
   assert all(np.array_equal(a,b) for a,b in zip(pre,(q,C,s,N,Ng,V,vl,I,Sl)));failure=dict(type=type(e).__name__,reason=str(e),attemptedStep=j,record=rec,inputUnchanged=True);break
  q,C,s,N,Ng,V,vl,I,Sl=qn,cn,sn,nn,gn,vn,ln,In,Ld['surfaceLow1'];TOA+=W@(Ld['ASR']-Ld['OLR']);terrain+=np.sum(rec[0]*Ld['St'],dtype=np.longdouble)
  b1=book(q,C,s,N,Ng,V,vl,I,Sl,z,opts);delta=b1-B0;delta[-3]-=TOA;delta[-2]-=terrain;den=np.maximum(abs(B0),1);den[-2]=max(1,B0[:6].sum()*m.radius*400);err=np.asarray(abs(delta)/den,float);cum=b1-orig;cum[-3]-=oldToa+TOA;cumErr=np.asarray(abs(cum[np.r_[0:8,9]])/np.maximum(abs(orig[np.r_[0:8,9]]),1),float);assert np.max(err)<2e-11 and np.max(cumErr)<2e-11,(err,cumErr)
  dec=Ld['opt_decisions'];counts=np.bincount(dec[:,4].astype(int),minlength=3) if len(dec) else np.zeros(3,int);_,a=X.geom(q,C,z,Rs,cp,V,vl,I);sub=(I>0)&(K.ice(q)==0)
  st=dict(step=j,elapsed=float(start+sum(a[0]for a in records[:j+1])),globalIce=float(W@I.sum(1)),globalVlow=float(W@vl.sum(1)),globalSurfaceLow=float(W@Sl),subUlpIceRows=int(sub.sum()),subUlpIceKg=float(W@np.where(sub,I,0).sum(1)),maxRepresentationError=float(abs(I-K.ice(q)).max()),groundN=float(W@Ng),fallKg=float(W@Ld['fall']),settleKg=float(W@Ld['settle']),radiusMax=float(Ld['end_radius'].max()),Tmin=float(a['T'].min()),Tmax=float(a['T'].max()),PbMin=float(a['Pb'].min()),PbMax=float(a['Pb'].max()),PiMin=float(a['Pi'].min()),PiMax=float(a['Pi'].max()),maxRe=float(Ld['end_Re'].max()),maxMach=float(Ld['end_Mach'].max()),maxKnD=float(Ld['end_KnD'].max()),extensionRows=int(Ld['end_extension'].sum()),opticalRows=len(Ld['opt_rowIds']),optExact=int(counts[0]),optGlobal=int(counts[1]),optQuadrature=int(counts[2]),optBudgetMax=float(Ld['opt_budgetUsed'].max()),swTauMax=float(Ld['opt_rows'][:,0,0].max(initial=0)),maxTau=float(Ld['opt_rows'][...,0].max(initial=0)),ASR=float(W@Ld['ASR']),OLR=float(W@Ld['OLR']),residual=err.tolist(),cumulativeResidual=cumErr.tolist(),mantleComplete=int(np.sum(Ld['events'][:,10])))
  stats.append(st);print(name,st,flush=True)
  last=dict(**Ld,**{k:v for k,v in zip(('q0','C0','s0','N0','Ng0','V0','vl0','I0','Sl0'),pre)},q=q,C=C,s=s,N=N,Ng=Ng,V=V,vl=vl,I=I,Sl=Sl,z=z,area=m.area,edges=np.column_stack((m.l,m.r)),record=rec,Rs=Rs,Cps=cp)
  physical.append(dg((q,C,s,N,Ng,V,vl,I,Sl)))
 if last:
  files.append(save(f'{name}-last.npz',{k:v for k,v in last.items() if not k.startswith('opt_')}));files.append(save(f'{name}-opt.npz',{k:v for k,v in last.items() if k.startswith('opt_')}))
 if failure:print(name,'GUARD',failure,flush=True)
 return dict(name=name,mode=mode,start=start,source=str(source.relative_to(D)),sourceSHA=sha(source),openingDigest=base['physicalDigest'][-1],records=records,acceptedSteps=len(stats),failure=failure,stats=stats,files=files,physicalDigest=physical,omega=opts['omega'],alpha=opts['alpha'],openingBook=np.asarray(B0,float).tolist(),originalBook=np.asarray(orig,float).tolist(),cumulativeTOA=float(oldToa+TOA),continuationTerrain=float(terrain))
if __name__=='__main__':
 out=[]
 for args in [('clear',800.),('cloud',800.),('trace_cloud',400.)]:
  r=run(*args);out.append(r);(P/'results.json').write_text(json.dumps(dict(cases=out,modelSHA=sha(P/'model.py')),indent=2,allow_nan=False)+'\n')
