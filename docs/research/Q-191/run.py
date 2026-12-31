from model import *
import concurrent.futures
source=np.load(D/'Q-161/q126_sol_cooled_n02.npz');name='q126_sol_cooled_n02';initial=[source[name+'_'+s] for s in ('opening','groundOpening','NOpening','UOpening')];mesh,z,*_=C.q101.inputs();cell=284
prior={v:dict(np.load(D/'Q-179'/('heat_q126_sol_cooled_n02_'+str(k)+'.npz'))) for v,k in [(.1,1),(.2,2)]}
def work(job):
 var,dt,mode,macro=job;key='v'+str(var).replace('.','p')+'_'+mode+'_'+str(macro)+'_dt'+str(dt).replace('.','p');q,s,N,U=initial;rec=K.forcing(200,macro,300.,93575.);a,reason=run(q,s,N,U,0.,z[cell],mesh.xyz[cell],mesh.radius,1.,rec,dt,var,5,mode,prior.get(var));F=a['flow'];n=a['I'].shape[-1];l=a['lineage'][-1];res=dict(key=key,var=var,dt=dt,mode=mode,macro=macro,accepted=float(a['hist'][-1,0]),reason=reason,arrival=float(l[0]),minSurviving=float(l[1]),maxSurviving=float(l[2]),wellMixedSurviving=float(l[3]),evap=float(l[4]),mixedReevap=float(l[0]-l[3]),finalGround=float(a['s'][-1,0]),finalSurfaceLiquid=float(a['hist'][-1,7]),finalTs=float(a['hist'][-1,5]),finalI=a['I'][-1].sum(axis=1).tolist(),groundNAdded=float(a['Ng'][-1].sum()),external=float(a['hist'][-1,-1]),events=int(np.sum(a['events']>=0)),maxResidual=np.max(abs(a['res']),axis=0).tolist())
 return key,a,res
if __name__=='__main__':
 # Two distributions, further symmetric grid convergence; real refreshed source at 50/100 cadence.
 jobs=[(v,d,'held',100) for v in [.1,.2] for d in [3.125,1.5625,.78125,.390625]]
 jobs += [(.1,3.125,'refresh',100),(.1,3.125,'refresh',50),(.2,3.125,'refresh',100),(.2,3.125,'refresh',50)]
 result=[]
 with concurrent.futures.ProcessPoolExecutor(max_workers=3) as pool:
  for f in concurrent.futures.as_completed([pool.submit(work,j) for j in jobs]):
   key,a,res=f.result();result.append(res);print(key,res,flush=True);path=P/(key+'.npz');np.savez_compressed(path,**a);assert path.stat().st_size<800000;(P/'partial.json').write_text(json.dumps(result,indent=2))
 out=dict(scope='symmetric finite local phase/fall, exact root and bounded surface lineage',cases=sorted(result,key=lambda c:(c['var'],c['mode'],c['macro'],-c['dt'])),packs=[dict(path=x.name,bytes=x.stat().st_size,sha=K.O.O.sha(x)) for x in sorted(P.glob('*.npz'))],sourceSHA={str(f.relative_to(D)):K.O.O.sha(f) for f in [D/'Q-161/q126_sol_cooled_n02.npz',D/'Q-179/heat_q126_sol_cooled_n02_1.npz',D/'Q-179/heat_q126_sol_cooled_n02_2.npz',D/'Q-185/model.py',D/'Q-179/model.py',D/'Q-173/model.py',P/'model.py']})
 (P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False));(P/'partial.json').unlink()
