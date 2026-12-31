from model import *
import concurrent.futures,os
mesh,z,*_=C.q101.inputs();R=json.load(open(D/'Q-155/results.json'))
# Short, actual-calendar, two sequential 100-s steps, transparent and mono controls.
# Different finite openings intentionally not combined.
jobs=[]
for name,day,t0,variants in [
 ('heldfast',171.745,10800,[(0.,1,100,True),(.1,5,100,True),(.2,5,100,True),(.1,5,100,False),(0.,1,100,False),(.1,5,50,True)]),
 ('heldslow',171.745,13400,[(0.,1,100,True),(.1,5,100,True),(.2,5,100,True)]),
 ('q126_sol_cooled_n02',300.,88775+4800,[(0.,1,100,True),(.1,5,100,True),(.2,5,100,True),(.1,5,50,True)]),
 ('case6_dynamic',300.,88775+4800,[(0.,1,100,True),(.1,5,100,True),(.2,5,100,True)])]:
 for k,v in enumerate(variants):jobs.append((name,day,t0,k,v))
def worker(job):
 name,day,t0,k,var=job;variance,bins,dt,cloud=var
 a=np.load(D/'Q-161'/(name+'.npz'));c=next(j for j in R['cases'] if j['name']==name);cell=c['cell'];q=a[name+'_opening'];s=a[name+'_groundOpening'];N=a[name+'_NOpening'];U=a[name+'_UOpening'];Ng0=c['initialNg'];alpha=c['alpha'];records=forcing(200,dt,day,t0)
 A,reason=run(q,s,N,U,Ng0,z[cell],mesh.xyz[cell],mesh.radius,alpha,records,variance,bins,cloud);key=name+'_'+str(k);F=A['flow'];n=A['I'].shape[-1]
 result=dict(key=key,name=name,cell=cell,variance=variance,bins=bins,dt=dt,cloud=cloud,alpha=alpha,initialNg=Ng0,day=day,t0=t0,accepted=float(A['hist'][-1,0]),reason=reason,initialI=A['I'][0].sum(axis=1).tolist(),finalI=A['I'][-1].sum(axis=1).tolist(),initialT=A['hist'][0,1:3].tolist(),finalT=A['hist'][-1,1:3].tolist(),initialTs=float(A['hist'][0,5]),finalTs=float(A['hist'][-1,5]),maxR=float(B.radius(A['I'][-1],A['N'][-1]).max()),groundIce=float(F[:,1+8*n:1+9*n].sum()) if len(F) else 0.,groundVap=float(F[:,-2].sum()) if len(F) else 0.,phaseChange=float((F[:,1:1+4*n]).sum()) if len(F) else 0.,groundNAdded=float(A['Ng'][-1].sum()),maxRes=np.max(abs(A['res']),axis=0).tolist(),external=float(A['hist'][-1,-1]),solar=A['forcing'][:,0].tolist() if len(F) else [],SWtau=A['M'][:,:,0,0].tolist() if len(F) else [],OLR=A['flux'][:,3].tolist() if len(F) else [])
 return key,A,result
if __name__=='__main__':
 # Process-level parallelism; each process independently loads same pinned cache.
 arr={};results=[]
 with concurrent.futures.ProcessPoolExecutor(max_workers=2) as pool:
  for f in concurrent.futures.as_completed([pool.submit(worker,j) for j in jobs]):
   key,A,r=f.result();arr[key]=A;results.append(r);print(key,r,flush=True)
   (P/'partial.json').write_text(json.dumps(results,indent=2))
   np.savez_compressed(P/(key+'.npz'),**A)
 # Consolidate each source group (size verified); don't publish provisional files.
 packs=[]
 for name in sorted(set(j[0] for j in jobs)):
  keys=[k for k in arr if k.startswith(name+'_')];path=P/(name+'.npz');np.savez_compressed(path,**{k+'_'+v:x for k in keys for v,x in arr[k].items()});assert path.stat().st_size<800000;packs.append(dict(path=path.name,bytes=path.stat().st_size,sha=O.O.sha(path)))
  for k in keys:(P/(k+'.npz')).unlink()
 out=dict(scope='finite local two-layer column optical/sensible/conductive heat feedback, no horizontal weather',cases=sorted(results,key=lambda r:r['key']),packs=packs,sourceSHA={str(f.relative_to(D)):O.O.sha(f) for f in [D/'Q-161/model.py',D/'Q-167/model.py',D/'Q-114/model.py',D/'Q-45/warm-column/model.py',D/'Q-137/model.py',D/'Q-155/model.py',D/'Q-161/heldfast.npz',D/'Q-161/heldslow.npz',D/'Q-161/q126_sol_cooled_n02.npz',D/'Q-161/case6_dynamic.npz',P/'model.py']})
 (P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False));(P/'partial.json').unlink()
