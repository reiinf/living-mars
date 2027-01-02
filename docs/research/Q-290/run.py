"""Re-evaluate actual Q282 rejected checkpoints and full genesis mesh probes."""
from pathlib import Path
import model as x
import numpy as np,json,math,sys,argparse
P=x.P

def run_case(name,base,source,w,domains,states,sources,records,micros,mode,tau,origin):
 B=x.b.book(states,domains,sources,w);initial=x.b.parts(states,domains,sources,w);initialStates=[[a.copy()for a in st]for st in states];initialDi=np.array([x.diagnostics(st,xx,src)for st,xx,src in zip(states,domains,sources)])
 t=0.;rows=[];failure=None;cum=np.longdouble(0.);resmax=np.zeros(4)
 for j,(rec,micro) in enumerate(zip(records,micros)):
  old=[[a.copy()for a in st]for st in states]
  try:new,meta,toa,pack,mass,donors,res=x.pair(states,domains,sources,w,rec,micro,tau,mode)
  except (ValueError,RuntimeError,ArithmeticError) as err:
   assert all(np.array_equal(a,b)for u,v in zip(old,states)for a,b in zip(u,v));failure=dict(step=j,elapsed=t,error=str(err),atomic=True,record=rec.tolist(),probe=getattr(err,'probe',None));break
  states=new;t+=float(rec[0]);cum+=np.longdouble(toa);cc=x.b.book(states,domains,sources,w)-B;cc[2]-=cum;resmax=np.maximum(resmax,abs(cc.astype(float)));assert max(abs(cc)/np.maximum(1.,abs(B)))<5e-11
  row=dict(t=t,toa=toa,cumTOA=float(cum),tileTOA=np.array([u['toa']for u in meta]),mixPacket=pack,mixMass=mass,donorMass=donors,diag=np.array([x.diagnostics(st,xx,src)for st,xx,src in zip(states,domains,sources)]),parts=x.b.parts(states,domains,sources,w).astype(float),resLocal=res,resCum=cc.astype(float),sourceOut=np.array([sum(m['sourceFlux'][:1])for m in meta]),poreHeat=np.array([m['totals'][0]for m in meta]))
  for i,st in enumerate(states):row.update({f'{k}{i}':a.copy()for k,a in zip(x.KEYS,st)})
  if mode=='joint':
   for i,mt in enumerate(meta):
    u=mt['thermal'];row.update({k+str(i):u[k] for k in ('H','surfaceT','soilFlux','sourceFlux','maxNodeResidual','netNodeDelta','expectedNodeDelta','iterations')});row['preSurfaceH'+str(i)]=float(old[i][1][0,1]+mt['stage']['ext'][0]);row['preSurfaceW'+str(i)]=float(old[i][1][0,0]);row['ASR'+str(i)]=float(mt['stage']['rad_ASR'][0]);row['OLR'+str(i)]=float(mt['stage']['rad_OLR'][0])
  rows.append(row)
  if (j+1)%10==0:print(name,j+1,'hot dry',row['diag'][0,4],flush=True)
 stored={k:np.array([r[k]for r in rows])for k in rows[0]} if rows else {}
 for i,st in enumerate(initialStates):stored.update({f'initial{k}{i}':a for k,a in zip(x.KEYS,st)})
 for i,xx in enumerate(domains):stored.update({f'Cdeep{i}':xx['Cdeep'],f'K{i}':xx['K'][0],f'cap{i}':sources[i]['cap']})
 stored.update(initialParts=initial.astype(float),initialBook=B.astype(float),initialDiag=initialDi,records=np.array(records),micro=np.array(micros),weights=w,diagnosticKeys=np.array(x.DIAG))
 file=P/f'{name}.npz';np.savez_compressed(file,**stored);fDi=stored['diag'][-1] if rows else initialDi;lastParts=stored['parts'][-1]if rows else initial.astype(float)
 rr=dict(name=name,mode=mode,tau_s='none' if tau==math.inf else tau,origin=origin,steps=len(rows),seconds=t,requestedSeconds=float(sum(r[0]for r in records)),failure=failure,weights=w.tolist(),initialParts=initial.astype(float).tolist(),lastParts=lastParts.tolist(),lastTOA=float(cum),maxResidual=resmax.tolist(),maxDry=float(stored['diag'][:,:,4].max())if rows else float(initialDi[:,4].max()),finalHotDiag=fDi[0].tolist(),maxLiquid=float(stored['diag'][:,:,2:4].max())if rows else float(initialDi[:,2:4].max()),sourceDelivered=float(initial[0]-lastParts[0]),netMixEnergy=float(stored['mixPacket'][:,:,:,4].sum())if rows else 0.,sources=[{k:(v.tolist()if isinstance(v,np.ndarray)else v)for k,v in ss.items()}for ss in sources],file=file.name,sha=x.sha(file))
 (P/f'{name}.json').write_text(json.dumps(rr,indent=2,allow_nan=False)+'\n');print('FINISH',name,len(rows),t,rr['maxDry'],failure['error']if failure else None,flush=True)

def checkpoint(name,mode,dt):
 r=json.loads((x.D/'Q-282'/f'{name}.json').read_text());assert r['failure'];file=x.D/'Q-282'/r['file'];assert x.sha(file)==r['sha'];z=np.load(file);idx,frac=r['index'],r['f'];base,orig,source,w,domains,states,sources=x.geometry(idx,frac,r['source'],1)
 n=r['steps'];states=[[z[k+str(i)][n-1].copy()for k in x.KEYS]for i in range(len(w))];assert np.array_equal(w,z['weights']);tau=math.inf if r['tau_s']=='none' else r['tau_s'];rec=np.asarray(r['failure']['record']);micro=10.
 # Actual orbital forcing: no interpolation or extrapolation of archived flux.
 t0=float(rec[1]-rec[0]/2);exact=np.asarray(x.q164.forcing(float(rec[0]),float(rec[0]),base['day'],t0));assert np.array_equal(exact[0],rec),(exact[0],rec)
 records=np.asarray(x.q164.forcing(float(rec[0]),dt,base['day'],t0));micros=np.full(len(records),micro)
 origin=dict(kind='actual Q282 last accepted checkpoint; method-only local diagnostic',parent=name,parentSHA=r['sha'],parentSteps=n,parentElapsed=r['seconds'],parentPriorGuard=r['failure']['error'],index=idx,f=frac,refine=1,start=t0)
 run_case(f'checkpoint-{name}-{mode}-{dt}',base,source,w,domains,states,sources,records,micros,mode,tau,origin)

def genesis(name,idx,f,enabled,refinement,mode,steps):
 base,orig,source,w,domains,states,sources=x.geometry(idx,f,enabled,refinement);_,_,records,micro,scope,hashes=x.e.chain();rec=records[:steps];mi=micro[:steps];origin=dict(kind='same native archived genesis; no remade heat, area, stock',index=idx,f=f,refine=refinement,source=enabled,archivePins=hashes,start=base['tstart'])
 run_case(name,base,source,w,domains,states,sources,rec,mi,mode,math.inf,origin)

GUARDS=['contact-shallow-closed','contact-shallow-mixed','quarter-deep-closed','quarter-deep-mixed','quarter-shallow-sol','half-deep-closed','half-deep-mixed']
GEN=[('no-source-joint',4,1.,False,1,'joint',6),('deep-quarter-joint-dz1',4,.25,True,1,'joint',32),('deep-quarter-joint-dz2',4,.25,True,2,'joint',32),('deep-quarter-joint-dz4',4,.25,True,4,'joint',32),('deep-half-joint-dz1',4,.5,True,1,'joint',74),('deep-half-joint-dz2',4,.5,True,2,'joint',74),('deep-half-joint-dz4',4,.5,True,4,'joint',74)]
if __name__=='__main__':
 ap=argparse.ArgumentParser();sub=ap.add_subparsers(dest='task',required=True);c=sub.add_parser('checkpoint');c.add_argument('name',choices=GUARDS);c.add_argument('mode',choices=['joint','split']);c.add_argument('dt',type=int,choices=[1200,600,300]);g=sub.add_parser('genesis');g.add_argument('name',choices=[r[0]for r in GEN]);k=ap.parse_args()
 if k.task=='checkpoint':checkpoint(k.name,k.mode,k.dt)
 else:genesis(*next(r for r in GEN if r[0]==k.name))
