"""Fresh direct heldouts from actual frozen preheat; independent stock/flux and finite policy checks."""
import math,json,time,statistics,sys
from pathlib import Path
import numpy as np
import accelerator as A
from scan import K,preheat
P=A.P;D=A.D
def main():
 policy=A.Policy();checks=0;report={}
 for name in ('tailbroad','broad'):
  a=preheat(name);I,N=a['I'],a['N'];r=K.radius(I,N)*1e6;area=N*np.pi*(r*1e-6)**2;groups={};sizes={};rows=[]
  for c in range(len(I)):
   rem=A.BUDGET
   for j,k in np.argwhere(I[c]>0):
    T=float(a['T'][c,j]);rr=float(r[c,j,k]);ar=float(area[c,j,k]);M,kind,cost=policy.lookup(T,rr,ar,rem,'hybrid');rem-=cost
    assert rem>=-1e-18 and (M is None or A.old.passive(M));assert M is None or cost>0;checks+=3
    if rr>150:assert M is None
    if 'empirical'==kind:
     cell,u,v=policy.table.locate(T,rr);assert cell['empiricalAccepted'] and cost==ar*cell['envelope'];checks+=2
    if 'quadrature' in kind:
     b=A.ext_bound(T,rr);assert np.all(b>0) and cost==ar*np.max(b+np.max(abs(M),axis=1));checks+=2
    groups.setdefault(kind,[]).append((c,int(j),int(k),T,rr,ar,cost,M))
   assert rem>=-1e-18;checks+=1
  # Independent deterministic actual query challenges: prioritize budget spent,
  # also low T, highest radius and area then every quantile; not table nodes.
  sample=[]
  for kind,g in groups.items():
   sizes[kind]=len(g)
   if kind=='exact':
    take=[max(g,key=lambda x:x[4])] # significant large actual row if present
   else:
    v=sorted(g,key=lambda x:x[6]);take=[v[int(p*(len(v)-1))]for p in (0.,.5,.9,1.)]+[min(g,key=lambda x:x[3]),max(g,key=lambda x:x[4])]
   seen=set()
   for x in take:
    key=x[:3]
    if key in seen:continue
    seen.add(key);sample.append((kind,x))
  t0=time.process_time();maxutil=0.;viol=[];samples=[];refs=[];apps=[]
  for kind,x in sample:
   c,j,k,T,rr,ar,cost,M=x
   # Direct ORIGINAL Q144/Q167 not Q160 batch.
   direct=np.vstack(K.O.properties(T,rr,'compiled')if rr<=100 else K.L.properties(T,rr,'compiled'));assert A.old.passive(direct);checks+=1
   if M is None:M=direct
   err=float(np.max(abs(M-direct))*ar);util=err/max(cost,1e-300)if kind!='exact'else 0.
   if kind!='exact' and err>cost+1e-18:viol.append([c,j,k,kind,err,cost])
   maxutil=max(maxutil,util)
   if rr<=100:
    b=A.ext_bound(T,rr);assert np.all(np.max(abs(direct),axis=1)<=b);checks+=37
   else:assert np.max(abs(direct))<=A.old.UPPER;checks+=1
   samples.append(dict(cell=c,layer=j,cohort=k,T=T,r=rr,area=ar,kind=kind,cost=cost,error=err,utilization=util));refs.append(direct);apps.append(M)
  assert not viol,viol
  np.savez_compressed(P/f'{name}-heldouts.npz',ref=np.asarray(refs),app=np.asarray(apps))
  report[name]=dict(counts=sizes,samples=samples,maxUtil=maxutil,sampleCPU=time.process_time()-t0,violations=viol)
  print(name,sizes,len(samples),'max util',maxutil,flush=True)
  (P/'verification.json').write_text(json.dumps(dict(status='partial',checks=checks,cases=report),indent=2,allow_nan=False)+'\n')
 # Guard cases, including no table extension >150.
 for T,r,aa,bu in ((159,20,1,1),(200,251,1,1),(200,.7,1,1),(float('nan'),20,1,1),(200,20,-1,1),(200,20,1,float('nan'))):
  try:policy.lookup(T,r,aa,bu)
  except ValueError:checks+=1
  else:raise AssertionError('guard')
 for r in (151.,250.):
  assert policy.lookup(200.,r,1e-100,A.BUDGET)[0]is None;checks+=1
 (P/'verification.json').write_text(json.dumps(dict(status='pass',checks=checks,cases=report),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
