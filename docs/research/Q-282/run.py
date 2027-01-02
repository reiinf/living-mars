from pathlib import Path
import model as x
import numpy as np,json,math,sys,argparse,time
P=x.P

def run(case,records,micros,hashes,n):
  name,index,f,tau,enabled=case
  domain,orig,source,weights,domains,states,sources=x.opening(index,f,enabled); B0=x.book(states,domains,sources,weights);initial=x.parts(states,domains,sources,weights);opening=[tuple(v.copy()for v in st) for st in states]
  # Check area/stock remap against exact original extensive Q214 stock.
  old=[a.copy() for a in orig];src=source.copy()
  if not enabled: old[-1]=np.zeros(0);src['cap']=np.zeros(0)
  b_ref=x.q.total(*old[:2],old[3],old[4],src,domain)
  assert max(abs(B0-b_ref)/np.maximum(1.,abs(b_ref)))<3e-15
  sumT0=float(source['cap']@orig[-1])if enabled else 0.
  assert abs(float(initial[0])-sumT0)<1e-6
  t=0.; cumulative=np.longdouble(0.);resmax=np.zeros(4);rows=[];failure=None
  for j,(r,micro) in enumerate(zip(records[:n],micros[:n])):
    oldstates=[[a.copy()for a in st]for st in states]
    try: new,metas,toa,pack,mixMass,donorMass,res=x.step(states,domains,sources,weights,r,micro,tau)
    except (ValueError,ArithmeticError,RuntimeError) as ex:
      assert all(np.array_equal(a,b)for st,old in zip(states,oldstates)for a,b in zip(st,old));failure=dict(step=j,elapsed=t,error=str(ex),unchanged=True,record=r.tolist());break
    states=new;t+=float(r[0]);cumulative+=np.longdouble(toa)
    res2=x.book(states,domains,sources,weights)-B0;res2[2]-=cumulative
    resmax=np.maximum(resmax,np.abs(res2.astype(float)))
    assert max(abs(res2)/np.maximum(1.,abs(B0)))<6e-11
    row=dict(t=t,toa=toa,cumTOA=float(cumulative),mixPacket=pack,mixMass=mixMass,donorMass=donorMass,resLocal=res,resCum=res2.astype(float),parts=x.parts(states,domains,sources,weights).astype(float),diag=np.array([x.diagnostics(st,xx)for st,xx in zip(states,domains)]),tileToa=np.array([m['toa']for m in metas]),sourceOut=np.array([sum(m['sourceFlux'][:1])for m in metas]),poreHeat=np.array([m['totals'][0]for m in metas]))
    for i,st in enumerate(states):row.update({f'{k}{i}':a.copy() for k,a in zip(x.KEYS,st)})
    rows.append(row)
    if (j+1)%25==0:print(name,j+1,t/x.SOL,'drymax',float(row['diag'][:,8:13].max()),'poremax',float(row['diag'][:,3].max()),flush=True)
  if not rows: raise ArithmeticError('unexpected no acceptance')
  stored={k:np.array([r[k]for r in rows])for k in rows[0]}
  for i,st in enumerate(opening):stored.update({f'initial{k}{i}':v for k,v in zip(x.KEYS,st)})
  stored.update(initialParts=initial.astype(float),initialBook=B0.astype(float),record=records[:len(rows)],micro=micros[:len(rows)],weights=weights,diagnosticKeys=np.array(x.DIAG))
  file=P/f'{name}.npz';np.savez_compressed(file,**stored)
  d=stored['diag'];result=dict(name=name,index=index,f=f,tau_s='none' if tau==math.inf else tau,source=enabled,steps=len(rows),seconds=t,requested=float(records[:n,0].sum()),failure=failure,openingReferenceMaxRel=float(max(abs(B0-b_ref)/np.maximum(1.,abs(b_ref)))),initialParts=initial.astype(float).tolist(),initialBook=B0.astype(float).tolist(),maxResidual=resmax.tolist(),lastParts=rows[-1]['parts'].tolist(),lastTOA=rows[-1]['cumTOA'],maxTs=d[:,:,0].max(axis=0).tolist(),maxTp=d[:,:,3].max(axis=0).tolist(),maxDry=d[:,:,8:13].max(axis=(0,2)).tolist(),maxSurfaceLiquid=d[:,:,2].max(axis=0).tolist(),maxPoreLiquid=d[:,:,4].max(axis=0).tolist(),finalTs=d[-1,:,0].tolist(),finalTp=d[-1,:,3].tolist(),finalAir=d[-1,:,6:8].tolist(),sourceDelivered=float(initial[0]-rows[-1]['parts'][0]),mixNetEnergyIntoCool=float(stored['mixPacket'][:,:,:,4].sum()),file=file.name,sha=x.sha(file),archivePins=hashes)
  (P/f'{name}.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
  print('FINISH',name,len(rows),t/x.SOL,failure,'Tp',result['maxTp'],'source',result['sourceDelivered'],flush=True)

_initial_q=np.load(x.D/'Q-188/large_hot.npz')['Q'][0,0];_area=float(np.load(x.D/'Q-170/fast_day.npz')['A'][0]);CROSSING=2*math.sqrt(_area/math.pi)/float(np.linalg.norm(_initial_q[1:4]/_initial_q[0]))
CASES=[('quarter-shallow-crossing',0,.25,CROSSING,True),('full-shallow',0,1.,math.inf,True),('full-deep',4,1.,math.inf,True),('full-none',0,1.,math.inf,False),('half-shallow-closed',0,.5,math.inf,True),('half-shallow-mixed',0,.5,0.,True),('quarter-shallow-closed',0,.25,math.inf,True),('quarter-shallow-mixed',0,.25,0.,True),('contact-shallow-closed',0,.1,math.inf,True),('contact-shallow-mixed',0,.1,0.,True),('quarter-deep-closed',4,.25,math.inf,True),('quarter-deep-mixed',4,.25,0.,True),('half-deep-closed',4,.5,math.inf,True),('half-deep-mixed',4,.5,0.,True),('quarter-shallow-sol',0,.25,88775.,True),('split-none',0,.1,0.,False)]
if __name__=='__main__':
  ap=argparse.ArgumentParser();ap.add_argument('case',choices=[c[0]for c in CASES]);ap.add_argument('--steps',type=int,default=74);k=ap.parse_args()
  rr,nn,records,micros,scopes,hashes=x.e.chain();run(next(c for c in CASES if c[0]==k.case),records,micros,hashes,k.steps)
