"""Direct causal diagnostic on one actual Q207/Q201 shared macro1 bank.
Trace the paired h3.125 / h1.5625 local phase/fall sequencing.
No alternate external material or interpreted physical trajectory.
"""
from pathlib import Path
import json, types
import numpy as np
import run as q
P=q.P;old=q.old;v=q.v
f,glob,z,opts,op=old.read('cloud');i=257;keys=('q','C','s','N','Ng','V','vl','I','Sl')
with np.load(P/'local-macro1-opening.npz') as x:
 j=list(x['cells']).index(i);a0=tuple(x[k][j:j+1].copy() for k in keys);z=x['z'][j:j+1];w=x['area'][j]
m=types.SimpleNamespace(n=1,xyz=old.m.xyz[i:i+1],radius=old.m.radius,area=np.array([w]))
results=[]
for h in (6.25,3.125,1.5625,.78125,.390625,.1953125):
 a=tuple(x.copy() for x in a0);trace=[];n0=v.count;arrival=0.;release=0.
 for j in range(int(100/h)):
  pre=a;a,L1=old.settle(*a,z,m,h/2,opts);mid=a
  qq,C,s,N,Ng,V,vl,I,Sl=a;qq,V,vl,I,N,events=old.E.micro_event(qq,C,V,vl,I,N,z,h,opts['Rs'],opts['Cps'],opts.get('alpha',1.));phase=(qq,C,s,N,Ng,V,vl,I,Sl);a,L2=old.settle(*phase,z,m,h/2,opts)
  v.half(pre,mid,L1,z,opts);v.phase(mid,phase,events,z,opts,h);v.half(phase,a,L2,z,opts)
  f1=L1['ground']['ice_settled'][0];f2=L2['ground']['ice_settled'][0];arrival+=f1+f2
  rel=[dict(layer=int(e[1]),ice=float(e[2]),beforeN=float(e[8]),phaseEventTime=float(e[17])) for e in events if e[10]>0];release+=sum(e['beforeN'] for e in rel)
  trace.append(dict(step=j+1,operatorTime=(j+1)*h,arrival1Kg=float(f1*w),arrival2Kg=float(f2*w),fall1Kg=float(L1['fall'][0]*w),fall2Kg=float(L2['fall'][0]*w),preIce=pre[7][0].tolist(),preMantledN=pre[3][0,:,2].tolist(),postIce=a[7][0].tolist(),postMantledN=a[3][0,:,2].tolist(),release=rel))
 # actual global reference for first macro where available; exact or tolerance on accumulation rounding
 if h in (6.25,3.125,1.5625):
  p=q.D/'Q-201'/f"cloud100h{str(h).replace('.','p')}-step1.npz" if h!=1.5625 else P/'cloud100h1p5625-step1.npz'
  with np.load(p) as x:
   for k,v0 in zip(keys,a):v.ck(x[k][i:i+1]==v0)
   v.close(arrival,x['arrival'][i],tol=2e-14,scale=1e-22);v.close(release,x['released'][i].sum(),tol=2e-14,scale=1e-20)
 rr=dict(h=h,arrivalKg=float(arrival*w),releasePerM2=release,assertions=v.count-n0,trace=trace)
 # Save each h separately to keep per-file archive bounded.
 path=P/f'cell257-h{h:g}.json';path.write_text(json.dumps(rr,separators=(',',':'),allow_nan=False)+'\n');assert path.stat().st_size<800000
 r=dict(h=h,arrivalKg=rr['arrivalKg'],releasePerM2=release,assertions=rr['assertions'],maxSingleSubcycleKg=max(t['arrival1Kg']+t['arrival2Kg'] for t in trace),maxSubcycleEnd=next(t['operatorTime'] for t in trace if t['arrival1Kg']+t['arrival2Kg']==max(x['arrival1Kg']+x['arrival2Kg'] for x in trace)),completeLowerEvents=sum(e['layer']==0 for t in trace for e in t['release']),completeUpperEvents=sum(e['layer']==1 for t in trace for e in t['release']),firstCompleteLowerEnd=next((t['operatorTime'] for t in trace if any(e['layer']==0 for e in t['release'])),None),firstThreeSteps=[{k:t[k] for k in ('operatorTime','arrival1Kg','arrival2Kg','release')} for t in trace[:3]])
 results.append(r);print(r,flush=True)
(P/'cell257-summary.json').write_text(json.dumps(dict(cell=i,macro=1,scope='Actual same postadv bank, pooled radius/count operator only; event-time is operator coordinate, not physical continuous falling trajectory',results=results),indent=2,allow_nan=False)+'\n')
