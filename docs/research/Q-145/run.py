from pathlib import Path
import sys,json,time,numpy as np,importlib.util
import dynamic as K
P=Path(__file__).resolve().parent;D=P.parent
from experiment import write_npz,sha

def main():
 name=sys.argv[1];case=sys.argv[2];n=float(sys.argv[3]);seconds=float(sys.argv[4]);alpha=float(sys.argv[5]);fall=bool(int(sys.argv[6]));dt=float(sys.argv[7]) if len(sys.argv)>7 else 200.;src=D/'Q-132'/(case+'-stage1.npz');f=np.load(src);q=f['pre_q'].copy();s=f['pre_s'].copy();t=float(f['record'][1]-.5*f['record'][0]);day=json.load(open(D/'Q-132'/(case+'.json')))['case']['day'];m,z,*_=K.C.q101.inputs();q0=q.copy();s0=s.copy();N,Ng=K.K.init_n(q,z,n);N0=N.copy();G0=Ng.copy();A=m.area
 sp=importlib.util.spec_from_file_location('q145q132drive',D/'Q-132/experiment.py');drive=importlib.util.module_from_spec(sp);sp.loader.exec_module(drive);records=drive.forcing_at(seconds,dt,day,t)
 def book(a,b):
  with K.scoped():return K.C.book(a,b,z,m,K.C.OMEGA)[2]
 def globe(c):return A.astype(np.longdouble)@c.astype(np.longdouble)
 B=globe(book(q,s));totalN=float(globe(N.sum(axis=(1,2))+Ng));toa=np.longdouble(0.);terrain=np.longdouble(0.);steps=[];events=[];archive=[];failure=None;flow={};last=None;maxr=0.
 def stats(q,s,N,Ng,record,led,ev):
  _,g=K.K.geom(q,z);pb=np.column_stack((g['Pb'],g['Pi']));v=q[:,:,6];pv=pb*K.p.Rv*v/(K.p.R*(q[:,:,0]-q[:,:,5])+K.p.Rv*v);T=g['T'];es=np.empty_like(T)
  for kind,mask in [('ice',T<=K.K.th.TM),('liquid',T>K.K.th.TM)]:
   if np.any(mask):es[mask]=K.K.th.psat(T[mask],kind)
  R=pv/es;I=K.Q.constituent(q)[:,:,2];mx=np.unravel_index(R.argmax(),R.shape);active=N[:,:,2];rr=led['end_radius'];b=globe(book(q,s));error=b-B;error[2]-=toa;error[3]-=terrain;den=np.maximum(1.,abs(B));res=np.asarray(abs(error)/den,float);nerr=abs(float(globe(N.sum(axis=(1,2))+Ng))-totalN)/max(1.,totalN)
  return [record[1]+.5*record[0],float(R.max()),*map(float,mx),float(T[mx]),float(I.max()),float(globe(I[:,0])),float(globe(I[:,1])),float(globe(active.sum(axis=1))),float(rr.max()),float(globe(s[:,0])),*res,float(nerr),float(globe(flow['fallMass'])),float(globe(flow['ice_settled'])),float(globe(flow['N_fall'])),float(globe(Ng)),float(globe(flow['evaporated'])),float(globe(flow['deposited'])),float(globe(flow['N_release'].sum(axis=(0,2)))),float(len(ev))]
 for j,rec in enumerate(records):
  qq,ss,nn,gg=q.copy(),s.copy(),N.copy(),Ng.copy()
  try:r,u,V,W,led,ev,fr=K.run_step(q,s,N,Ng,z,m,rec,K.C.OMEGA,alpha=alpha,fall=fall)
  except (ValueError,RuntimeError,ArithmeticError) as e:
   assert all(np.array_equal(a,b) for a,b in [(qq,q),(ss,s),(nn,N),(gg,Ng)]);failure=dict(record=rec,message=str(e),type=type(e).__name__,inputUnchanged=True);break
  toa+=globe(led['ASR']-led['OLR']);terrain+=rec[0]*np.sum(led['h_St'],dtype=np.longdouble);q,s,N,Ng=r,u,V,W
  for key in ('fallMass','ice_settled','N_fall','N_settle','evaporated','deposited','N_release','condensate_energy','vapour_energy','groundAngular','groundMomentum','phaseDq'):
   flow[key]=flow.get(key,0)+np.asarray(led[key],np.longdouble)
  row=stats(q,s,N,Ng,rec,led,ev);steps.append(row);assert max(row[11:16])<2e-10
  assert np.max(abs(led['h_phase_delta']))<1e-12;assert np.array_equal(fr[:,:,:6],q[:,:,:6]);assert np.array_equal(fr[:,:,7],q[:,:,7]);
  if n==0:assert not np.any(K.Q.constituent(q)[:,:,2]) and not np.any(N) and not np.any(Ng)
  if len(ev):events.extend([list([j,*v]) for v in ev.tolist()])
  print(name,j,row[:11], 'res',row[11:16], 'fall/settle',row[16:18],flush=True)
  last=dict(record=np.asarray(rec),q0=qq,s0=ss,N0=nn,Ng0=gg,q=q,s=s,N=N,Ng=Ng,frozen=fr,events=ev,**led)
  # First, first activation, first positive settle/fall, snapshots every 1800s, last.
  choose=(j==0 or (len(ev) and not any('birth' in a['name'] for a in archive)) or (row[17]>0 and not any('settle' in a['name'] for a in archive)) or (row[16]>0 and not any('fall' in a['name'] for a in archive)) or (j+1)%max(1,round(1800/dt))==0)
  if choose:
   tags=[]
   if len(ev) and not any('birth' in a['name'] for a in archive):tags.append('birth')
   if row[17]>0 and not any('settle' in a['name'] for a in archive):tags.append('settle')
   if row[16]>0 and not any('fall' in a['name'] for a in archive):tags.append('fall')
   archive.append(write_npz(P/(name+f'-step{j}'+('-'+'-'.join(tags) if tags else '')+'.npz'),last))
  if j%9==8 or j==0:write_npz(P/(name+'-checkpoint.npz'),dict(q=q,s=s,N=N,Ng=Ng,stats=np.array(steps)))
 assert steps
 if not any(f'-step{len(steps)-1}'==x['name'].removeprefix(name).split('.npz')[0] for x in archive):archive.append(write_npz(P/(name+f'-last.npz'),last))
 ar=write_npz(P/(name+'-summary.npz'),dict(q0=q0,s0=s0,N0=N0,Ng0=G0,q=q,s=s,N=N,Ng=Ng,stats=np.array(steps),events=np.array(events).reshape(-1,11),**{'I_'+k:np.asarray(v,float) for k,v in flow.items()}))
 (P/(name+'-checkpoint.npz')).unlink(missing_ok=True);out=dict(name=name,case=case,n=n,alpha=alpha,fall=fall,dt=dt,transparentRadiation=True,source=str(src.relative_to(D)),sourceSHA=sha(src),start=t,requested=t+seconds,accepted=steps[-1][0],steps=len(steps),failure=failure,archives=[ar,*archive],totalN=totalN,toa=float(toa),terrain=float(terrain),final=steps[-1],cols=['time','peakS','maxSCell','maxSLayer','maxST','maxI','lowerIce','upperIce','globalActiveN','maxRadius','groundW','dryRes','waterRes','energyRes','axialRes','numberRes','fallKg','settleKg','fallN','groundN','evaporationKg','depositionKg','releaseN','phaseEvents'],events=events)
 (P/(name+'.json')).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print('FINISHED',name,out['accepted'],failure,flush=True)
if __name__=='__main__':main()
