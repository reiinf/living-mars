from model import *
import concurrent.futures
source=np.load(D/'Q-161/q126_sol_cooled_n02.npz');name='q126_sol_cooled_n02';initial=[source[name+'_'+s] for s in ('opening','groundOpening','NOpening','UOpening')];mesh,z,*_=C.q101.inputs();cell=284;rec=K.forcing(200,100,300.,93575.);prior=dict(np.load(D/'Q-179/heat_q126_sol_cooled_n02_1.npz'))
def work(job):
 method,mode,dt=job;key=method+'_'+mode+'_'+str(dt).replace('.','p');q,s,N,U=initial;A,reason=run(q,s,N,U,0.,z[cell],mesh.xyz[cell],mesh.radius,1.,rec,dt,.1,5,method,mode,prior)
 F=A['flow'];n=A['I'].shape[-1];E=A['events'];result=dict(key=key,method=method,mode=mode,dt=dt,accepted=float(A['hist'][-1,0]),reason=reason,groundIce=float(F[:,1+8*n:1+9*n].sum()) if len(F) else 0.,groundByBin=F[:,1+8*n:1+9*n].sum(axis=0).tolist() if len(F) else [],groundVap=float(F[:,-2].sum()) if len(F) else 0.,groundNAdded=float(A['Ng'][-1].sum()),finalI=A['I'][-1].sum(axis=1).tolist(),finalT=A['hist'][-1,1:3].tolist(),finalTs=float(A['hist'][-1,5]),external=float(A['hist'][-1,-1]),events=int(np.sum(E>=0)),maxResidual=np.max(abs(A['res']),axis=0).tolist())
 if len(E):
  events=[]
  for t,a,j,k in zip(*np.where(E>=0)):
   et=float(A['hist'][t,0]+(0. if a==0 else .5*F[t,0])+E[t,a,j,k]);events.append([et,int(j),int(k),float(E[t,a,j,k]),float(F[t,0])])
  result['eventRows']=events
 return key,A,result
if __name__=='__main__':
 # Frozen actual archived heat across every comparison isolates transport time integration.
 jobs=[(m,'held',dt) for m in ['implicit','event'] for dt in [100.,50.,25.,12.5,6.25,3.125,1.5625]]
 # Actual refreshed heat on each independent state, all bins, exact large-tail optics.
 jobs += [('event','refresh',dt) for dt in [12.5,6.25]]
 R=[]
 with concurrent.futures.ProcessPoolExecutor(max_workers=3) as pool:
  for f in concurrent.futures.as_completed([pool.submit(work,j) for j in jobs]):
   key,a,r=f.result();R.append(r);print(key,r,flush=True);path=P/(key+'.npz');np.savez_compressed(path,**a);assert path.stat().st_size<800000;(P/'partial.json').write_text(json.dumps(R,indent=2))
 out=dict(scope='event-aware finite subcycling, fixed archived radiation diagnostic and actual macro feedback',cases=sorted(R,key=lambda c:(c['mode'],c['method'],-c['dt'])),packs=[dict(path=x.name,bytes=x.stat().st_size,sha=K.O.O.sha(x)) for x in sorted(P.glob('*.npz'))],sourceSHA={str(f.relative_to(D)):K.O.O.sha(f) for f in [D/'Q-161/q126_sol_cooled_n02.npz',D/'Q-179/heat_q126_sol_cooled_n02_1.npz',D/'Q-179/model.py',D/'Q-173/model.py',D/'Q-161/model.py',D/'Q-137/model.py',P/'model.py']})
 (P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False));(P/'partial.json').unlink()
