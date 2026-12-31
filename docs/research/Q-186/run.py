"""Actual Q174 checkpoint continuation, Q178 optics and Q179 drag."""
from pathlib import Path
import sys,json,time,numpy as np,importlib.util,hashlib,os
import provider as V
K=V.K;P=V.P;D=V.D;keys=V.KEYS
from experiment import write_npz,sha
KEEP=set('record q0 s0 I0 N0 U0 Ng0 q s I N U Ng frozen mix_dq fall_dq rad_dq ground_dq localQ h_F h_phase_delta optActive optTau optDelta representationErrors endR endRe endKnD endMa ASR OLR h_St phaseEventTime phaseEventEval phaseSublimGross phaseGrowGross phaseEqStop phaseChange phaseRelease phaseBorn'.split())
def h(a):a=np.ascontiguousarray(a);return hashlib.sha256(a.tobytes()).hexdigest()
def save(path,data):
 tmp=path.with_suffix('.tmp.npz');np.savez_compressed(tmp,**data);assert tmp.stat().st_size<=800000,(path,tmp.stat().st_size);os.replace(tmp,path)
 return dict(file=path.name,bytes=path.stat().st_size,sha256=sha(path),arrays={k:dict(shape=list(np.shape(v)),sha256=h(v))for k,v in data.items()})
def sample(path,data):
 a=save(path,{k:v for k,v in data.items()if k in KEEP});a['omitted']={k:dict(shape=list(np.shape(v)),sha256=h(v))for k,v in data.items()if k not in KEEP};return a
def write(path,obj):
 tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n');os.replace(tmp,path)
def main():
 mode=sys.argv[1];stepsTarget=int(sys.argv[2]);dt=200.;src=D/'Q-180/hybrid-state-05.npz';f=np.load(src);args=[f[k].copy()for k in keys];oldfirst=np.load(D/'Q-180/hybrid-last.npz');assert all(np.array_equal(a,oldfirst[k])for a,k in zip(args,keys));t=float(oldfirst['record'][1]+oldfirst['record'][0]/2);assert t==24200.;offset=67;m,z,*_=K.C.q101.inputs();A=m.area.astype(np.longdouble);bank=np.load(D/'Q-168/tailbroad-summary.npz')['NgBase'].copy();table=V.Policy()
 day=json.load(open(D/'Q-132/held.json'))['case']['day'];sp=importlib.util.spec_from_file_location('q174forcing',D/'Q-132/experiment.py');drive=importlib.util.module_from_spec(sp);sp.loader.exec_module(drive);records=drive.forcing_at(stepsTarget*dt,dt,day,t)
 def book(q,s):
  with K.X.K.K.scoped():return A@K.C.book(q,s,z,m,K.C.OMEGA)[2].astype(np.longdouble)
 def orig(a):
  n,u,g=a[3:];return A@(n.reshape(m.n,2,2,3).sum(axis=(1,3))+u.sum(axis=(1,3))+g.reshape(m.n,2,3).sum(axis=2)).astype(np.longdouble)
 B0=book(*args[:2]);N0=orig(args);toa=np.longdouble(0.);terrain=np.longdouble(0.);cumulativeSettled=np.longdouble(0.);cumulativeFall=np.longdouble(0.);R=dict(mode=mode,source=str(src.relative_to(D)),sourceSHA=sha(src),oldFirstSHA=sha(D/'Q-180/hybrid-last.npz'),offset=offset,start=t,requested=t+stepsTarget*dt,steps=[],failure=None,tableSHA=sha(D/'Q-172/table.npz'),budget=V.tab.BUDGET,cache=V.tab.CACHE)
 for j,rec in enumerate(records):
  old=[a.copy()for a in args]
  try:out,Q,T=V.run(args,z,m,rec,bool((offset+j)%2),mode,table)
  except (ValueError,RuntimeError,ArithmeticError) as e:
   assert all(np.array_equal(a,b)for a,b in zip(args,old));R['failure']=dict(record=rec,message=str(e),type=type(e).__name__,inputUnchanged=True);break
  args=list(out[:6]);q,s,I,N,U,Ng=args;led,fr=out[6:];toa+=A@(led['ASR']-led['OLR']).astype(np.longdouble);terrain+=rec[0]*np.sum(led['h_St'],dtype=np.longdouble);cumulativeSettled+=A@led['groundCohortI'].sum(axis=1).astype(np.longdouble);cumulativeFall+=A@led['fallCohortI'].sum(axis=1).astype(np.longdouble)
  bb=book(q,s)-B0-np.array([0,0,toa,terrain],np.longdouble);br=np.asarray(abs(bb)/np.maximum(1,abs(B0)),float);nr=np.asarray(abs(orig(args)-N0)/np.maximum(1,abs(N0)),float);assert max(br)<2e-10 and max(nr)<2e-12
  qmeta,info=V.compact_records(Q);assert info['positiveCohorts']==len(qmeta['coords']);assert info['maxBudget']<=V.tab.BUDGET+1e-18
  query=save(P/(mode+'-queries-%02d.npz'%j),qmeta);state=save(P/(mode+'-state-%02d.npz'%j),dict(zip(keys,args)));pos=I>0;rr=led['endR'];tr=(N*m.area[:,None,None]<1)&pos
  row=dict(index=j,time=float(rec[1]+rec[0]/2),record=rec,reverse=bool((j+offset)%2),timing=T,query=query,state=state,info=info,bookResidual=br.tolist(),originResidual=nr.tolist(),toa=float(toa),terrain=float(terrain),airIce=float(A@I.sum(axis=(1,2)).astype(np.longdouble)),groundWater=float(A@s[:,0].astype(np.longdouble)),settled=float(cumulativeSettled),fall=float(cumulativeFall),maxRadius=float(rr.max()),traceCount=int(np.count_nonzero(tr)),traceIce=float(A@np.where(tr,I,0.).sum(axis=(1,2)).astype(np.longdouble)),maxRe=float(led['endRe'].max()),maxMa=float(led['endMa'].max()),maxKnD=float(led['endKnD'].max()),maxTau=float(led['optTau'].sum(axis=1).max()),digests={k:h(v)for k,v in zip(keys,args)})
  if mode=='event':
   ev=led['phaseEventTime'];row['phaseEvents']=dict(events=int(np.count_nonzero(ev>=0)),releasedCount=float(A@led['phaseRelease'].sum(axis=(1,2)).astype(np.longdouble)),grossSublim=float(A@led['phaseSublimGross'].sum(axis=(1,2)).astype(np.longdouble)),grossGrowth=float(A@led['phaseGrowGross'].sum(axis=(1,2)).astype(np.longdouble)),evals=int(led['phaseEventEval'].sum()),equilibriumStops=int(led['phaseEqStop'].sum()),minEvent=float(ev[ev>=0].min()) if np.any(ev>=0) else None,maxEvent=float(ev.max()) if np.any(ev>=0) else None)
  last=dict(record=np.asarray(rec),**{k+'0':a for k,a in zip(keys,old)},**dict(zip(keys,args)),frozen=fr,**led)
  # Durable latest sample is atomically replaced, and first stage retained.
  if j==0:
   row['sample']=sample(P/(mode+'-first.npz'),last)
   if mode=='exact':
    for mm in ('finite','hybrid'):
     dat,ii=V.reference_audit(Q,table,mm);row['reference_'+mm]=dict(meta=ii,archive=save(P/('exact-reference-'+mm+'.npz'),dat))
  R['latestSample']=sample(P/(mode+'-last.npz'),last);R['steps'].append(row);R['status']='running';write(P/(mode+'.json'),R)
  print(mode,j,row['time'],info['kinds'],'large',len(info['large']),'wall',T['wall'],'r',row['maxRadius'],'res',max(br),flush=True)
  if (P/(mode+'.stop')).exists():R['stopReason']='explicit wall-clock checkpoint';break
 R['status']='complete';R['accepted']=R['steps'][-1]['time'] if R['steps']else t;write(P/(mode+'.json'),R);print('FINISHED',mode,R['accepted'],R['failure'],flush=True)
if __name__=='__main__':main()
