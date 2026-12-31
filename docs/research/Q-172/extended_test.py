"""Independent Q167 archived genuine large cohorts + trace, no new coupled path."""
from pathlib import Path
import table as t,numpy as np,json,time,statistics,math
P=t.P;D=t.D;E=t.E;TAB=t.Table()
R=json.loads((D/'Q-167/results.json').read_text());archive=D/'Q-167/cohorts.npz'
rep=dict(scope='Actual Q167 rejected-layer archival optical-only comparisons; unmodified exact fallback reference from archive for all cases; measured direct fallback runtime on selected actual queries. No drag extension or physical state advance.',sourceSHA=t.sha(archive),cases=[],trials=[],trace={})
with np.load(archive,allow_pickle=False)as f:
 for c in R['cases']:
  tag='0'if c['index']==0 else'1';name=c['key']+'_'+tag;I=f[name+'_I'];N=f[name+'_N'];r=f[name+'_r'];T=f[name+'_T'];q=f[name+'_q'];full=f[name+'_full'].copy();mom=f[name+'_mom'];bad=np.array(c['bad'],bool);base=f[name+'_flux'];ref=E.flux_moments(c['Ts'],T,q,full,c['S'],c['mu'],c['alb']);assert np.array_equal(ref,base)
  new=full.copy();kinds={};remaining=t.BUDGET;viol=[];errs=[];largeErrors=[];record=[]
  for j in np.flatnonzero(bad):
   new[j]=0
   for k in np.flatnonzero(I[j]>0):
    rr=float(r[j,k]);tt=float(T[j]);area=float(N[j,k]*math.pi*(rr*1e-6)**2)
    a,kind,cost,cell=TAB.lookup(tt,rr,area,remaining,'hybrid')
    if a is None:
     # archived exact per-bin contribution is unchanged reference, not a
     # measured runtime fallback; no cache or table speed claim for it.
     M=mom[j,k].copy();kind='exact-'+kind
    else:
     M=a*N[j,k]*math.pi*(rr*1e-6)**2;remaining-=cost
     er=float(np.max(abs(M-mom[j,k])));errs.append(er)
     if rr>100:largeErrors.append(er)
     if er>cost+1e-20:viol.append(dict(layer=int(j),bin=int(k),r=rr,error=er,bound=cost,kind=kind))
    new[j]+=M;kinds[kind]=kinds.get(kind,0)+1;record.append(dict(j=int(j),k=int(k),T=tt,r=rr,area=area,kind=kind,cost=cost,error=float(np.max(abs(M-mom[j,k])))))
  flux=E.flux_moments(c['Ts'],T,q,new,c['S'],c['mu'],c['alb']);diff=flux-base
  rep['cases'].append(dict(name=name,source=c['source'],sourceSHA=c['sourceHash'],dragGuard=c['dragGuard'],kinds=kinds,maxR=c['maxR'],maxOpticalMomentError=float(np.max(abs(new-full))),maxAcceptedBinTauError=max(errs,default=0),maxLargeAcceptedBinTauError=max(largeErrors,default=0),remaining=remaining,violations=viol,maxFluxErrorWm2=float(np.max(abs(diff))),fluxError=diff.tolist(),nativeFlux=base.tolist(),approxFlux=flux.tolist(),queries=record))
  print(name,kinds,'flux',np.max(abs(diff)), 'viol',len(viol),flush=True)
 # Real Q156 trace optical coordinate Q167 already restored, true direct
 # runtime and actual lookup (3 paired calls). No reconstructed missing q8.
 c=R['trace'];T=c['temperatureK'];r=c['radiusM']*1e6;area=c['area'];ref=f['Q156trace_base'];times={k:[]for k in('direct','table')}
 for order in (('direct','table'),('table','direct'),('direct','table')):
  for method in order:
   E.properties.cache_clear();s=time.process_time();w=time.perf_counter()
   if method=='direct':x=E.allmom(T,r);kind='direct';cost=0.;assert np.array_equal(x,ref)
   else:x,kind,cost,_=TAB.lookup(T,r,area,t.BUDGET,'hybrid');assert x is not None and kind=='finite-bound'
   cpu=time.process_time()-s;wall=time.perf_counter()-w;diff=float(np.max(abs(x-ref))*area);assert diff<=cost+1e-20 or method=='direct'
   times[method].append(dict(cpu=cpu,wall=wall,absTauError=diff,kind=kind,cost=cost))
 rep['trace']=dict(T=T,r=r,area=area,times=times,medians={k:{v:statistics.median(x[v]for x in a)for v in ('cpu','wall')}for k,a in times.items()})
 # True exact-fallback execution on one actual genuine >100 radius outside
 # the rectangular patch (actual Q167 199–200um layer; no extrapolation).
 c=next(x for x in rep['cases']if x['name']=='q126_sol_cooled_n02_1_0')
 qv=next(x for x in c['queries']if x['r']>150)
 T=qv['T'];r=qv['r'];area=qv['area'];m,kind,cost,_=TAB.lookup(T,r,area,t.BUDGET);assert m is None and kind=='outside'
 E.properties.cache_clear();s=time.process_time();w=time.perf_counter();v=E.allmom(T,r);cpu=time.process_time()-s;wall=time.perf_counter()-w;expected=f[c['name']+'_mom'][qv['j'],qv['k']];N=f[c['name']+'_N'][qv['j'],qv['k']];actual=v*N*math.pi*(r*1e-6)**2;assert np.array_equal(actual,expected)
 rep['trials'].append(dict(T=T,r=r,area=area,kind='exact-outside',CPU=cpu,wall=wall,exactArchivedBin=True))
(P/'extended-results.json').write_text(json.dumps(rep,indent=2,allow_nan=False)+'\n');print('TRACE',rep['trace']['medians'],'EXTENDED',rep['trials'],flush=True)
