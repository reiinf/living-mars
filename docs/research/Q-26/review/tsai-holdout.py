"""Independent cumulative-infiltration inversion (cm, s), using SciPy Brent root
and bounded scalar optimizer. Training only h=10 cm; held-out h=20/40 each whole
curve. Marker positions approx replicate-average plot, not raw independent samples.
Usage python tsai-holdout.py observations.json [solver-results.json]
"""
import numpy as np,math,json,sys,hashlib
from scipy.optimize import brentq,minimize_scalar

def arrival(F,K,A):
 if F==0:return 0.
 # Direct cumulative form, distinct from z-based kernel. Use a high-order Taylor sum
 # around x<0.0001 for stable subtraction (not needed in measured marker domain).
 x=F/A
 if x<1e-4:return A/K*sum((-1)**n*x**(n+1)/(n+1) for n in range(1,9))
 return (F-A*math.log1p(x))/K

def fitdata(raw,cut):
 data=json.loads(raw);T={(r[0],r[2]):r for r in data['table1_rows']};F={(r['soil'],r['head_cm']):np.array(r['points'],dtype=float) for r in data['fig3_series']};assert len(T)==len(F)==12
 soils=['B35','B60','B150','B320'];out={'fits':[],'validation':[],'aggregate':{}}
 for id in soils:
  row=T[(id,10)];theta,L,Ktrain=row[7],row[11],row[9]*.01; Fcap=L*theta
  def pts(h):
   x=F[(id,h)];return x[x[:,0]>=cut*{'B35':80,'B60':250,'B150':1000,'B320':2500}[id]]
  def pred(t,h,psi,K):
   A=(psi+h)*theta;tm=arrival(Fcap,K,A)
   if t<=0:return 0.
   if t>=tm:return Fcap
   return brentq(lambda y:arrival(y,K,A)-t,0,Fcap,xtol=1e-12,rtol=1e-14)
  def score(x,h,psi,K):
   if not len(x):return None
   err=np.array([pred(t,h,psi,K)-v for t,v in x]);return dict(n=len(x),rmseCm=float(np.sqrt(np.mean(err*err))),maeCm=float(np.mean(abs(err))),biasCm=float(np.mean(err)),maxAbsCm=float(max(abs(err))))
  train=pts(10);obj=lambda psi:score(train,10,psi,Ktrain)['rmseCm']**2
  z=minimize_scalar(obj,bounds=(0,1000),method='bounded',options={'xatol':1e-9});psi=min([0,1000,z.x],key=obj)
  out['fits'].append(dict(soil=id,psiCm=psi,theta=theta,KtrainCmS=Ktrain,FcapCm=Fcap,n=len(train),train=score(train,10,psi,Ktrain),null=score(train,10,0,Ktrain)))
  for h in [20,40]:
   Knew=T[(id,h)][9]*.01; x=pts(h)
   methods={'strict':(psi,Ktrain),'strictNoSuction':(0,Ktrain),'conditioned':(psi,Knew),'conditionedNoSuction':(0,Knew)}
   times={name:arrival(Fcap,K,(pc+h)*theta) for name,(pc,K) in methods.items()};stop=min(times.values());pre=x[x[:,0]<=stop]
   out['validation'].append(dict(soil=id,h=h,aboveCapN=int((x[:,1]>Fcap).sum()),breakthroughSec=times,commonCutoffSec=stop,all={name:score(x,h,pc,K) for name,(pc,K) in methods.items()},commonPre={name:score(pre,h,pc,K) for name,(pc,K) in methods.items()}))
 for scope in ['all','commonPre']:
  out['aggregate'][scope]={}
  for method in ['strict','strictNoSuction','conditioned','conditionedNoSuction']:
   rows=[v[scope][method] for v in out['validation'] if v[scope][method] is not None];n=sum(v['n'] for v in rows);out['aggregate'][scope][method]={'curves':len(rows),'points':n,'meanCurveRmseCm':float(np.mean([v['rmseCm'] for v in rows])),'pooledRmseCm':math.sqrt(sum(v['rmseCm']**2*v['n'] for v in rows)/n)}
 return out

def check(a,b):
 # Independent optimizer need not reproduce exact last digits under flat objective. Score directly.
 lab=b.get('laboratory',b);e=0.;n=0
 # keys expected from solver's laboratory output
 for x,y in zip(a['fits'],lab['fit']):
  assert x['soil']==y['soil'];assert abs(x['psiCm']-100*y['psiM'])<1e-4,(x,y)
 for x,y in zip(a['validation'],lab['validation']):
  assert x['soil']==y['soil'] and x['h']==y['headCm'];assert x['aboveCapN']==y['observationsAboveTrainCapacity']
  for k in ['all','commonPre']:
   for name,i in x[k].items():
    z=y[k][name];assert i['n']==z['n'];
    for key in ['rmseCm','maeCm','biasCm','maxAbsCm']:e=max(e,abs(i[key]-z[key]));assert abs(i[key]-z[key])<1e-5;n+=1
 return dict(n=n,maxAbsCm=e)

if __name__=='__main__':
 raw=open(sys.argv[1],'rb').read();a=fitdata(raw,0);b=fitdata(raw,.001);out={'sourceSHA256':hashlib.sha256(raw).hexdigest(),'solverConventionAllNonnegativeMarkerTimes':a,'sensitivityExcludeFirst0p1PercentPanelTime':b};
 if len(sys.argv)>2:out['solverComparison']=check(a,json.load(open(sys.argv[2])))
 print(json.dumps(out,indent=2))
