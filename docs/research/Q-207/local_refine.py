"""Actual post-advection bank local dyadic refinement; no feedback into next macro.
Q193 inner suboperator contains no lateral exchange. All global radiative/horizontal
operators stay exact, refreshed only on original macro boundaries. Local boundary
input uses the accepted full-grid Q207 trajectory, never a counterfactual continuation.
"""
from pathlib import Path
import inspect, json, math, sys, time, types, hashlib
import numpy as np
import run as q
P=q.P;D=q.D;old=q.old;v=q.v
# Extract just immutable actual macro prefix before the first local operator, no fake forcing.
source=inspect.getsource(old.step)
needle=' for _ in range(int(dt/inner)):'
assert source.count(needle)==1
pref=source.split(needle)[0].replace('def step(','def prefix(')+' return adv,hd,mixed,heated,fd\n'
ns=dict(old.step.__globals__);exec(compile(pref,'<Q193 exact prefix>','exec'),ns);prefix=ns['prefix']
CELLS=np.array([114,120,163,257]); keys=('q','C','s','N','Ng','V','vl','I','Sl')

def local(a,z,opts,inner):
 m=types.SimpleNamespace(n=len(CELLS),radius=old.m.radius,xyz=old.m.xyz[CELLS],area=old.m.area[CELLS]); a=tuple(x.copy() for x in a);a0=tuple(x.copy() for x in a)
 s0=a[2][:,0].astype(np.longdouble)+a[8]; A=np.zeros(len(CELLS),np.longdouble);ev=A.copy();dep=A.copy();fall=A.copy();settledN=A.copy();release=np.zeros((len(CELLS),2),np.longdouble);lo=A.copy();hi=A.copy();mixed=A.copy();steps=int(100/inner);assert steps*inner==100;events=0;worst=0.;start=time.process_time();audit0=v.count;timeline=[]
 for ii in range(steps):
  pre=a;a,L1=old.settle(*a,z,m,inner/2,opts);mid=a
  qq,C,s,N,Ng,V,vl,I,Sl=a;qq,V,vl,I,N,rows=old.E.micro_event(qq,C,V,vl,I,N,z,inner,opts['Rs'],opts['Cps'],opts.get('alpha',1.));a=(qq,C,s,N,Ng,V,vl,I,Sl);phase=a
  a,L2=old.settle(*a,z,m,inner/2,opts)
  v.half(pre,mid,L1,z,opts);v.phase(mid,phase,rows,z,opts,inner);v.half(phase,a,L2,z,opts)
  for L,post in ((L1,mid),(L2,a)):
   gd=L['ground'];f=gd['ice_settled'].astype(np.longdouble);d=gd['deposited'].astype(np.longdouble);e=gd['evaporated'].astype(np.longdouble);A+=f;dep+=d;ev+=e;fall+=L['fall'];settledN+=L['settleN'];lo+=f;hi+=f;mixed+=f
   afterArrival=L['mid'][2][:,0].astype(np.longdouble)+L['mid'][8]+f
   # Actual ground receives ice first and then one signed vapour exchange. Bound provenance
   # when evaporation allocation is unknown, and separately report a well-mixed sensitivity.
   stock=post[2][:,0].astype(np.longdouble)+post[8]
   v.close(afterArrival+d-e,stock,scale=1.,tol=2e-14)
   lo=np.maximum(0,lo-e);hi=np.minimum(hi,stock);mixed*=1-np.divide(e,afterArrival,out=np.zeros_like(e),where=afterArrival>0)
   v.ck(lo<=hi+1e-14);v.ck(lo<=mixed+1e-14);v.ck(mixed<=hi+1e-14)
  for row in rows:
   i,j=map(int,row[:2]);
   if row[10]: release[i,j]+=row[8];events+=1
   v.ck(row[11]==0)
  if ii+1 in (steps//4,steps//2,steps*3//4,steps):timeline.append(dict(t=(ii+1)*inner,arrival=[float(x) for x in A],release=np.asarray(release,float).tolist()))
 v.local(a0,a,z,opts);v.ck(a[1]==a0[1]);
 return a,dict(h=inner,innerSteps=steps,cpu=time.process_time()-start,assertions=v.count-audit0,arrival=np.asarray(A,float).tolist(),fall=np.asarray(fall,float).tolist(),settledN=np.asarray(settledN,float).tolist(),release=np.asarray(release,float).tolist(),releaseEvents=events,evaporation=np.asarray(ev,float).tolist(),deposition=np.asarray(dep,float).tolist(),lineageLower=np.asarray(lo,float).tolist(),lineageUpper=np.asarray(hi,float).tolist(),mixedSensitivity=np.asarray(mixed,float).tolist(),lineageScope='possible survival in finite surface water pool, not solid snow and no recapture after evaporating',timeline=timeline)

def macro(j):
 f,global0,z,opts,digest=old.read('cloud');rec=old.A.q83.forcing(1000.,100.,opts['age'])[8+j]
 if j:
  with np.load(P/f'cloud100h1p5625-step{j}.npz') as x:global0=tuple(x[k].copy() for k in keys)
 adv,H,_,_,_=prefix(*global0[:8],z,old.m,rec,opts,'cloud',global0[8],inner=1.5625)
 # Macro1 identical to the already archived Q201 heat; macro2 actual Q207 if saved.
 op=(D/'Q-201'/'cloud100h3p125-opt1.npz') if j==0 else P/f'cloud100h1p5625-opt{j+1}.npz'
 if op.exists():
  with np.load(op) as x:
   for k,x0 in H.items():v.ck(x[k]==x0)
 local0=tuple(x[CELLS].copy() for x in adv);out=[];files=[]
 files.append(old.save(f'local-macro{j+1}-opening.npz',dict(zip(keys,local0),z=z[CELLS],area=old.m.area[CELLS],Rs=opts['Rs'],Cps=opts['Cps'],cells=CELLS,record=rec)))
 for h in (1.5625,.78125,.390625,.1953125):
  a,r=local(local0,z[CELLS],opts,h);out.append(r);print(j,h,r['arrival'],r['release'],r['cpu'],flush=True)
  files.append(old.save(f'local-macro{j+1}-h{h:g}.npz',dict(zip(keys,a),cells=CELLS)))
  report=dict(macro=j+1,sourceOpening=old.dg(global0),sourceAdv=old.dg(adv),cells=CELLS.tolist(),area=old.m.area[CELLS].tolist(),scope='Actual same postadv bank, selected independent columns within each macro; no adaptive global replay',results=out,files=files)
  (P/f'local-macro{j+1}.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':macro(int(sys.argv[1])-1)
