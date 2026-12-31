from pathlib import Path
import sys,json,time,numpy as np,importlib.util,hashlib
import cohorts as K
P=Path(__file__).resolve().parent;D=P.parent
from experiment import write_npz,sha
KEEP=set('record q0 s0 I0 N0 U0 Ng0 q s I N U Ng frozen mix_dq fall_dq rad_dq ground_dq localQ h_F h_phase_delta optActive optTau optDelta representationErrors endR endRe endKnD endMa'.split())
def sample(path,data):
 meta=write_npz(path,{k:v for k,v in data.items() if k in KEEP});meta['omitted']={k:dict(shape=list(np.shape(v)),sha256=hashlib.sha256(np.asarray(v,dtype='<f8').tobytes()).hexdigest()) for k,v in data.items() if k not in KEEP};return meta

def main():
 name=sys.argv[1];case=sys.argv[2];seconds=float(sys.argv[3]);var=float(sys.argv[4]);bins=int(sys.argv[5]);alpha=float(sys.argv[6]);broad=bool(int(sys.argv[7]));prefix=bool(int(sys.argv[8])) if len(sys.argv)>8 else False;dt=200.;zero=case=='zero';src=(P/'clear-summary.npz' if name=='clearresume' else D/'Q-162/cohortclear-summary.npz' if name.startswith('tail') else D/'Q-162/cohortfastresume-summary.npz') if prefix else D/'Q-132/held-stage1.npz';f=np.load(src);q=f['pre_q' if zero else 'q'].copy();s=f['pre_s' if zero else 's'].copy();t=float(f['stats'][-1,0]) if prefix else float(f['record'][1]+(-.5 if zero else .5)*f['record'][0]);m,z,*_=K.C.q101.inputs();offset=(69 if name=='clearresume' else 54 if name.startswith('tail') else 18) if prefix else 0
 if prefix:
  Ng0=f['NgBase'].copy();I,N,U,Ng=[f[k].copy()for k in ('I','N','U','Ng')]
 else:
  n0=np.zeros((*q.shape[:2],3)) if zero else f['N'].copy();Ng0=np.zeros(len(q)) if zero else f['Ng'].copy();I,N,U,Ng=K.init(q,n0,var,bins)
 q0,s0,I0,N0,U0,G0=[a.copy() for a in (q,s,I,N,U,Ng)];A=m.area
 season='held' if zero else json.load(open(D/'Q-145'/(case+'.json')))['case'];day=json.load(open(D/'Q-132'/(season+'.json')))['case']['day'];sp=importlib.util.spec_from_file_location('q162q132drive',D/'Q-132/experiment.py');drive=importlib.util.module_from_spec(sp);sp.loader.exec_module(drive);records=drive.forcing_at(seconds,dt,day,t)
 def book(a,b):
  with K.X.K.K.scoped():return K.C.book(a,b,z,m,K.C.OMEGA)[2]
 def globe(c):return A.astype(np.longdouble)@c.astype(np.longdouble)
 B=globe(book(q,s));totalN=float(globe(N.sum(axis=(1,2))+U.sum(axis=(1,2,3))+Ng.sum(axis=1)+Ng0));toa=np.longdouble(0.);terrain=np.longdouble(0.);steps=[];archive=[];failure=None;flow={};last=None;digest=[]
 def stats(q,s,I,N,U,Ng,record,led):
  _,g=K.K138.geom(q,z);pb=np.column_stack((g['Pb'],g['Pi']));v=q[:,:,6];pv=pb*K.p.Rv*v/(K.p.R*(q[:,:,0]-q[:,:,5])+K.p.Rv*v);T=g['T'];es=np.empty_like(T)
  for kind,mask in [('ice',T<=K.K138.th.TM),('liquid',T>K.K138.th.TM)]:
   if np.any(mask):es[mask]=K.K138.th.psat(T[mask],kind)
  R=pv/es;b=globe(book(q,s));error=b-B;error[2]-=toa;error[3]-=terrain;den=np.maximum(1.,abs(B));res=np.asarray(abs(error)/den,float);nerr=abs(float(globe(N.sum(axis=(1,2))+U.sum(axis=(1,2,3))+Ng.sum(axis=1)+Ng0))-totalN)/max(1.,totalN);pos=I>0;rr=led['endR'];tr=(N*m.area[:,None,None]<1)&pos;return [record[1]+.5*record[0],float(R.max()),float(globe(I[:,0].sum(axis=1))),float(globe(I[:,1].sum(axis=1))),float(globe(N.sum(axis=(1,2)))),float(rr[pos].max()) if np.any(pos) else 0.,float(rr[pos].min()) if np.any(pos) else 0.,float(globe(s[:,0])),*res,float(nerr),float(globe(flow['fallCohortI'].sum(axis=1))),float(globe(flow['groundCohortI'].sum(axis=1))),float(globe(Ng.sum(axis=1))),float(globe(flow['phaseRelease'].sum(axis=(1,2)))),float(globe(flow['phaseBorn'].sum(axis=(1,2)))),float(globe(flow['phaseGrowth'].sum(axis=(1,2)))),float(globe(flow['phaseSublim'].sum(axis=(1,2)))),float(led['optActive'].sum()),float(led['optTau'].sum(axis=1).max()),float(led['endRe'].max()),float(led['endMa'].max()),float(led['endKnD'].max()),float(abs(led['representationErrors']).max()),float(np.count_nonzero(tr)),float(globe(np.where(tr,I,0.).sum(axis=(1,2)))),float(rr[tr].max()) if np.any(tr) else 0.]
 for j,rec in enumerate(records):
  old=[a.copy() for a in (q,s,I,N,U,Ng)];start=time.perf_counter()
  try:q1,s1,I1,N1,U1,G1,led,fr=K.run_step(q,s,I,N,U,Ng,z,m,rec,K.C.OMEGA,var=var,bins=bins,alpha=alpha,broad=broad,reverse=bool((j+offset)%2))
  except (ValueError,RuntimeError,ArithmeticError) as e:
   assert all(np.array_equal(a,b) for a,b in zip(old,(q,s,I,N,U,Ng)));failure=dict(record=rec,message=str(e),type=type(e).__name__,inputUnchanged=True);break
  toa+=globe(led['ASR']-led['OLR']);terrain+=rec[0]*np.sum(led['h_St'],dtype=np.longdouble);q,s,I,N,U,Ng=q1,s1,I1,N1,U1,G1
  for key in ('fallCohortI','fallCohortN','groundCohortI','groundCohortN','phaseRelease','phaseBorn','phaseChange','optDelta','condensate_energy','vapour_energy','groundAngular','groundMomentum'):
   flow[key]=flow.get(key,0)+np.asarray(led[key],np.longdouble)
  flow['phaseGrowth']=flow.get('phaseGrowth',0)+np.maximum(led['phaseChange'],0).astype(np.longdouble);flow['phaseSublim']=flow.get('phaseSublim',0)+np.maximum(-led['phaseChange'],0).astype(np.longdouble)
  row=stats(q,s,I,N,U,Ng,rec,led);steps.append(row);assert max(row[8:13])<2e-10
  if zero:assert not np.any(I) and not np.any(N) and not np.any(U) and not np.any(Ng)
  digest.append(hashlib.sha256(b''.join(np.asarray(x,dtype='<f8').tobytes() for x in (q,s,I,N,U,Ng))).hexdigest());print(name,j,row[:8], 'cloud/range',row[20:29], 'wall',time.perf_counter()-start,flush=True)
  last=dict(record=np.asarray(rec),q0=old[0],s0=old[1],I0=old[2],N0=old[3],U0=old[4],Ng0=old[5],q=q,s=s,I=I,N=N,U=U,Ng=Ng,frozen=fr,**led)
  if j==0:archive.append(sample(P/(name+'-first.npz'),last))
  if j%5==0:
   write_npz(P/(name+'-checkpoint.npz'),dict(q=q,s=s,I=I,N=N,U=U,Ng=Ng,stats=np.array(steps)))
 assert steps
 if len(steps)>1:archive.append(sample(P/(name+'-last.npz'),last))
 ar=write_npz(P/(name+'-summary.npz'),dict(q0=q0,s0=s0,I0=I0,N0=N0,U0=U0,Ng0=G0,NgBase=Ng0,q=q,s=s,I=I,N=N,U=U,Ng=Ng,stats=np.array(steps),**{'I_'+k:np.asarray(v,float) for k,v in flow.items()}))
 (P/(name+'-checkpoint.npz')).unlink(missing_ok=True);out=dict(name=name,case=case,var=var,bins=bins,alpha=alpha,dt=dt,broadband=broad,prefix=prefix,offset=offset,source=str(src.relative_to(D)),sourceSHA=sha(src),start=t,requested=t+seconds,accepted=steps[-1][0],steps=len(steps),failure=failure,archives=[ar,*archive],totalN=totalN,toa=float(toa),terrain=float(terrain),final=steps[-1],cols=['time','peakS','lowerIce','upperIce','activeCount','maxR','minR','groundW','dryRes','waterRes','energyRes','axialRes','numberRes','fallKg','settleKg','addedGroundN','releasedCount','activatedCount','growthKg','sublimKg','cloudCells','maxTau','maxRe','maxMach','maxKnD','q8RepresentationError','traceCohortsBelowOneCount','traceIceKg','traceMaxR'],digests=digest)
 (P/(name+'.json')).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print('FINISHED',name,out['accepted'],failure,flush=True)
if __name__=='__main__':main()
