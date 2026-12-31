from pathlib import Path
import sys,json,time,numpy as np,importlib.util,hashlib
import coupled as K
P=Path(__file__).resolve().parent;D=P.parent
from experiment import write_npz,sha

def main():
 name=sys.argv[1];case=sys.argv[2];seconds=float(sys.argv[3]);alpha=float(sys.argv[4]);dt=200.;src=next((D/'Q-145').glob(case+'-step*-birth.npz'));f=np.load(src);q=f['q'].copy();s=f['s'].copy();N=f['N'].copy();Ng=f['Ng'].copy();t=float(f['record'][1]+.5*f['record'][0]);ref=json.load(open(D/'Q-145'/(case+'.json')));season=ref['case'];day=json.load(open(D/'Q-132'/(season+'.json')))['case']['day'];m,z,*_=K.C.q101.inputs();q0=q.copy();s0=s.copy();N0=N.copy();G0=Ng.copy();A=m.area
 sp=importlib.util.spec_from_file_location('q150q132drive',D/'Q-132/experiment.py');drive=importlib.util.module_from_spec(sp);sp.loader.exec_module(drive);records=drive.forcing_at(seconds,dt,day,t)
 def book(a,b):
  with K.K.scoped():return K.C.book(a,b,z,m,K.C.OMEGA)[2]
 def globe(c):return A.astype(np.longdouble)@c.astype(np.longdouble)
 B=globe(book(q,s));totalN=float(globe(N.sum(axis=(1,2))+Ng));toa=np.longdouble(0.);terrain=np.longdouble(0.);steps=[];events=[];archive=[];failure=None;flow={};last=None;digest=[]
 refstats=np.load(D/'Q-145'/(case+'-summary.npz'))['stats'];refcols=ref['cols']
 def stats(q,s,N,Ng,record,led,ev):
  _,g=K.K.K.geom(q,z);pb=np.column_stack((g['Pb'],g['Pi']));v=q[:,:,6];pv=pb*K.p.Rv*v/(K.p.R*(q[:,:,0]-q[:,:,5])+K.p.Rv*v);T=g['T'];es=np.empty_like(T)
  for kind,mask in [('ice',T<=K.K.K.th.TM),('liquid',T>K.K.K.th.TM)]:
   if np.any(mask):es[mask]=K.K.K.th.psat(T[mask],kind)
  R=pv/es;I=K.Q.constituent(q)[:,:,2];mx=np.unravel_index(R.argmax(),R.shape);active=N[:,:,2];rr=led['end_radius'];b=globe(book(q,s));error=b-B;error[2]-=toa;error[3]-=terrain;den=np.maximum(1.,abs(B));res=np.asarray(abs(error)/den,float);nerr=abs(float(globe(N.sum(axis=(1,2))+Ng))-totalN)/max(1.,totalN)
  return [record[1]+.5*record[0],float(R.max()),*map(float,mx),float(T[mx]),float(I.max()),float(globe(I[:,0])),float(globe(I[:,1])),float(globe(active.sum(axis=1))),float(rr.max()),float(globe(s[:,0])),*res,float(nerr),float(globe(flow['fallMass'])),float(globe(flow['ice_settled'])),float(globe(flow['N_fall'])),float(globe(Ng)),float(globe(flow['evaporated'])),float(globe(flow['deposited'])),float(globe(flow['N_release'].sum(axis=(0,2)))),float(len(ev)),float(led['optActive'].sum()),float(led['optTau'].sum(axis=1).max()),*map(float,globe(flow['optDelta']))]
 for j,rec in enumerate(records):
  qq,ss,nn,gg=q.copy(),s.copy(),N.copy(),Ng.copy();start=time.perf_counter()
  try:r,u,V,W,led,ev,fr=K.run_step(q,s,N,Ng,z,m,rec,K.C.OMEGA,alpha=alpha,fall=True,broadband=True)
  except (ValueError,RuntimeError,ArithmeticError) as e:
   assert all(np.array_equal(a,b) for a,b in [(qq,q),(ss,s),(nn,N),(gg,Ng)]);failure=dict(record=rec,message=str(e),type=type(e).__name__,inputUnchanged=True);break
  toa+=globe(led['ASR']-led['OLR']);terrain+=rec[0]*np.sum(led['h_St'],dtype=np.longdouble);q,s,N,Ng=r,u,V,W
  for key in ('fallMass','ice_settled','N_fall','N_settle','evaporated','deposited','N_release','condensate_energy','vapour_energy','groundAngular','groundMomentum','phaseDq','optDelta','optActual','optBase'):
   flow[key]=flow.get(key,0)+np.asarray(led[key],np.longdouble)
  row=stats(q,s,N,Ng,rec,led,ev);steps.append(row);assert max(row[11:16])<2e-10;assert np.max(abs(led['h_phase_delta']))<1e-12;assert np.array_equal(fr[:,:,:6],q[:,:,:6]);assert np.array_equal(fr[:,:,7],q[:,:,7]);
  if len(ev):events.extend([list([j,*v]) for v in ev.tolist()])
  digest.append(hashlib.sha256(b''.join(np.asarray(x,dtype='<f8').tobytes() for x in (q,s,N,Ng))).hexdigest());print(name,j,row[:11], 'cloud',row[24:26], 'wall',time.perf_counter()-start,flush=True)
  last=dict(record=np.asarray(rec),q0=qq,s0=ss,N0=nn,Ng0=gg,q=q,s=s,N=N,Ng=Ng,frozen=fr,events=ev,**led)
  # Three full sampled actual stage packs max. Remaining trajectory: exact
  # q/s/N/Ng digest and cumulative diagnostics, not all intermediate spheres.
  if j in (0,5):archive.append(write_npz(P/(name+f'-step{j}.npz'),last))
  if j%5==0:write_npz(P/(name+'-checkpoint.npz'),dict(q=q,s=s,N=N,Ng=Ng,stats=np.array(steps)))
 assert steps
 if len(steps)-1 not in (0,5):archive.append(write_npz(P/(name+'-last.npz'),last))
 ar=write_npz(P/(name+'-summary.npz'),dict(q0=q0,s0=s0,N0=N0,Ng0=G0,q=q,s=s,N=N,Ng=Ng,stats=np.array(steps),events=np.array(events).reshape(-1,11),**{'I_'+k:np.asarray(v,float) for k,v in flow.items()}))
 (P/(name+'-checkpoint.npz')).unlink(missing_ok=True);times=np.array(steps)[:,0];ix=np.flatnonzero(np.isin(times,refstats[:,0]));pairs=[]
 for i in ix:
  j=np.flatnonzero(refstats[:,0]==times[i])[0];pairs.append([float(times[i]),*map(float,[steps[i][6],steps[i][7],steps[i][9],steps[i][16],steps[i][17],refstats[j,6],refstats[j,7],refstats[j,9],refstats[j,16],refstats[j,17]])])
 out=dict(name=name,case=case,alpha=alpha,dt=dt,transparentRadiation=False,source=str(src.relative_to(D)),sourceSHA=sha(src),transparentReference=str((D/'Q-145'/(case+'-summary.npz')).relative_to(D)),transparentReferenceSHA=sha(D/'Q-145'/(case+'-summary.npz')),start=t,requested=t+seconds,accepted=steps[-1][0],steps=len(steps),failure=failure,archives=[ar,*archive],totalN=totalN,toa=float(toa),terrain=float(terrain),final=steps[-1],cols=['time','peakS','maxSCell','maxSLayer','maxST','maxI','lowerIce','upperIce','globalActiveN','maxRadius','groundW','dryRes','waterRes','energyRes','axialRes','numberRes','fallKg','settleKg','fallN','groundN','evaporationKg','depositionKg','releaseN','phaseEvents','cloudCells','maxTau','dGroundLW','dLowerLW','dUpperLW','dOLR','dGroundSW','dLowerSW','dUpperSW','dReflected'],matchedCols=['time','broadbandLowerIce','broadbandUpperIce','broadbandRadius','broadbandFall','broadbandGround','transparentLowerIce','transparentUpperIce','transparentRadius','transparentFall','transparentGround'],matched=pairs,digests=digest)
 (P/(name+'.json')).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print('FINISHED',name,out['accepted'],failure,flush=True)
if __name__=='__main__':main()
