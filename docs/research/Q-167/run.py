from model import *
import time
Q=load('q167_q161',D/'Q-161/model.py')
res=json.load(open(D/'Q-161/results.json'));rec=[];ar={}
# All actual Q161 rejected endpoints, complete all cohorts, preserve accepted intact layers exactly.
for c in res['cases']:
 key=c['key'];a=np.load(D/'Q-161'/(c['name']+'.npz'))
 for ix,tag in [(0,'0'),(-1,'1')]:
  current=a[key+'_op'+tag];bad=np.any(current<0,axis=(1,2))
  if not bad.any():continue
  q=a[key+'_q'][ix];s=a[key+'_s'][ix];I=a[key+'_I'][ix];N=a[key+'_N'][ix];r=Q.radius(I,N)*1e6;T=a[key+'_hist'][ix,1:3]
  full=current.copy();large=np.zeros_like(current);mom=np.zeros((2,I.shape[1],37,3)); status=[];q155=[]
  for j in np.flatnonzero(bad):
   full[j]=0
   for k in np.flatnonzero(I[j]>0):
    rr=float(r[j,k]);tt=float(T[j]);x=allmom(tt,rr);m=x*N[j,k]*math.pi*(rr*1e-6)**2;mom[j,k]=m;full[j]+=m
    if rr>100:large[j]+=m
  for j,k in zip(*np.where(I>0)):
   try:d=Q.Q155.drag(float(T[j]),float(a[key+'_hist'][ix,3+j]),float(r[j,k]*1e-6));q155.append([j,k,d['Re'],d['KnD'],d['Ma'] if 'Ma' in d else d['Mach']])
   except (ValueError,ArithmeticError) as e:status.append([int(j),int(k),str(e)])
  # Matched controlled S=100, mu=.4, albedo=.23. No claim time-dependent coupling.
  C=O.q125();Ts=float(C.q114.ground.surface_decode(s[None],Q.p,C.q114.CS,C.q114.CD)[0][0]);S=100.;mu=.4;alb=.23
  f=flux_moments(Ts,T,q,full,S,mu,alb);omit=flux_moments(Ts,T,q,full-large,S,mu,alb);clear=flux_moments(Ts,T,q,np.zeros_like(full),S,mu,alb)
  name=key+'_'+tag;ar[name+'_full']=full;ar[name+'_large']=large;ar[name+'_mom']=mom;ar[name+'_flux']=f;ar[name+'_omit']=omit;ar[name+'_clear']=clear;ar[name+'_q']=q;ar[name+'_T']=T;ar[name+'_r']=r;ar[name+'_I']=I;ar[name+'_N']=N
  rec.append(dict(key=key,index=ix,source=c['name']+'.npz',sourceHash=O.sha(D/'Q-161'/(c['name']+'.npz')),bad=bad.tolist(),T=T.tolist(),Ts=Ts,S=S,mu=mu,alb=alb,maxR=float(r[I>0].max()),Ilarge=float(I[r>100].sum()),Nlarge=float(N[r>100].sum()),SWtau=full[:,0,0].tolist(),largeSWtau=large[:,0,0].tolist(),flux=f.tolist(),omitDelta=(f-omit).tolist(),clearDelta=(f-clear).tolist(),dragGuard=status))
  print(name,rec[-1],flush=True);np.savez_compressed(P/'cohorts.npz',**ar);(P/'partial.json').write_text(json.dumps(rec,indent=2))
# Exact archived Q156 failed trace diagnostics; no invention of full q candidate.
trace=json.load(open(D/'Q-156/rejected-candidates.txt'))['heldfastresume']['opticalCandidates'][0];r=trace['radiusM']*1e6;T=trace['temperatureK'];N=trace['activeNPerM2'];area=math.pi*trace['radiusM']**2*N
tests=[('Q156trace',T,r),('upperLimit',160.,250.),('largeQ161',195.,245.99205219504685)]
for name,T,r in tests:
 t=time.time();a=allmom(T,r);b=allmom(T,r,refine=2,fine=2);ar[name+'_base']=a;ar[name+'_fine']=b;print(name,np.max(abs(a-b),axis=0),time.time()-t,flush=True)
 if name=='Q156trace':
  trace.update(area=area,swTau=float(area*a[0,0]),maxTau=float(area*a[:,0].max()),thermalTailTau=float(area*a[-1,0]),planckTailFraction=O.planck_fraction(2000,1e5,T))
np.savez_compressed(P/'cohorts.npz',**ar)
out=dict(cases=rec,trace=trace,tests=tests,sourceHashes={str(f.relative_to(D)):O.sha(f) for f in [D/'Q-156/rejected-candidates.txt',D/'Q-161/results.json',D/'Q-144/model.py',D/'Q-14/ice/mie.cpp',P/'bridge.cpp',P/'model.py']},cacheHash=O.sha(O.CACHE/'iy11.npz'))
(P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False));(P/'partial.json').unlink(missing_ok=True)
