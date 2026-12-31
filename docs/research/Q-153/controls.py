"""Five actual Q147 rejected sensible inputs and conditional full-step replays;
prior accepted parity, material/rate rejection, nontrace physical test."""
from pathlib import Path
import json,numpy as np
import bridge as y
P=Path(__file__).parent;q=y.q;q129=y.q129;r=y.r
def main():
 b=json.loads((P.parent/'Q-147/blocker.json').read_text());archive=np.load(P.parent/'Q-147/blocker.npz',allow_pickle=False);origin=archive['origin'];out={};rows=[]
 for i,a in enumerate(b):
  v=archive['traces'+str(i)][-1];A=v[:8].reshape(2,4);U,M,C,dt,K=v[8:]
  try:y.OLD(A,U,M,C,dt,K);raise AssertionError('missing Q147 failure')
  except ValueError as ex:assert str(ex)=='sensible finite endpoint domain'
  B,V,s=y.equilibrium_sensible(A,U,M,C,dt,K);out['phase'+str(i)]=np.stack((v,np.r_[s['equilibrium'].ravel(),U,M,C,dt,K],np.r_[B.ravel(),V,M,C,dt,K]))
  try:y.step(*q129.unpack(origin),a['h'],q129.SOL[a['forcingIndex']],conditional=False);raise AssertionError('default strict finite branch must reject')
  except ValueError as ex:assert str(ex)==a['reason']
  status='pass';reason=None
  try:AA,UU,MM,st,stage,events,calls,fixes,phase=y.step(*q129.unpack(origin),a['h'],q129.SOL[a['forcingIndex']],strict=True,conditional=True);assert phase;out['full'+str(i)]=q129.pack(AA,UU,MM);out['stage'+str(i)]=stage
  except ValueError as ex:status='fail closed';reason=str(ex)
  rows.append(dict(id=i,h=a['h'],fullStatus=status,fullReason=reason,finiteTau600Completion=False,**{k:v for k,v in s.items()if k!='equilibrium'}));print(a['h'],s['convertedKg'],s['heat'],s['S'],status,reason,flush=True)
 # Prior accepted Q117 cases at first and last actual successful raw steps.
 src=P.parent/'Q-117';meta=json.loads((src/'results.json').read_text());configs={a[0]:a for a in meta['configs']};count=0;archive117Err=0.
 for a in meta['cases']:
  if a['status']!='pass':continue
  ar=np.load(src/f"case-{a['case']}.npz");states=ar[a['config']+'_states'];config,tau,rad,dt,cloud,couple,both=configs[a['config']]
  for k in sorted(set([0,len(states)-2])):
   v=states[k];A=v[:8].reshape(2,4);U,M=v[8:];C=a['Csoil'];orig=q.sensible;q.sensible=y.conditional_sensible;y.EVENTS.clear()
   try:B,V,Z,s=y.phase_step(A,U,M,C,dt,tau,rad,cloud=cloud,couple=couple,both=both);assert not y.EVENTS
   finally:q.sensible=orig
   B0,V0,Z0,s0=y.OLDSTEP(A,U,M,C,dt,tau,rad,cloud=cloud,couple=couple,both=both);assert np.array_equal(q.vec(B,V,Z),q.vec(B0,V0,Z0));assert np.max(abs(q.vec(B,V,Z)-states[k+1]))<2e-6,(a['case'],a['config'],k,np.max(abs(q.vec(B,V,Z)-states[k+1])));archive117Err=max(archive117Err,float(np.max(abs(q.vec(B,V,Z)-states[k+1]))));count+=1
  ar.close()
 # Q135 cases first and last stored step samples, Q147 prior accepted exact steps.
 checks={};archiveErr={}
 for group,names in [('Q-135',['north337','north270','south90']),('Q-147',['continue'])]:
  n=0
  for name in names:
   if group=='Q-135':
    p=P.parent/group;d=json.loads((p/f'{name}.json').read_text());lst=[(p/d['archive'],d['sampledStages'])]
   else:
    p=P.parent/group;d=json.loads((p/'continue-index.json').read_text());lst=[(p/c['file'],None)for c in d['chunks']]
   for f,idx in lst:
    ar=np.load(f);idx=ar['sampleIdx'] if idx is None else idx
    for k in sorted(set([int(idx[0]),int(idx[-1])])):
     v=ar['states'][k];h=ar['records'][k,1];ii=int(ar['records'][k,2]);A,U,M=q129.unpack(v);B,V,Z,s,stage,keys,calls,fix,phase=y.step(A,U,M,h,q129.SOL[ii],strict=True,conditional=True);BB,VV,ZZ,ss,stg,keys0,calls0,fix0=r.step(A,U,M,h,q129.SOL[ii],strict=True);assert np.array_equal(q129.pack(B,V,Z),q129.pack(BB,VV,ZZ));assert np.array_equal(stage,stg);err=float(max(np.max(abs(q129.pack(B,V,Z)-ar['states'][k+1])),np.max(abs(stage-ar['stage_'+str(k)]))));assert err<2e-6,(group,name,k,err);archiveErr[group]=max(archiveErr.get(group,0.),err);assert not phase;n+=1
  checks[group]=n
 # Nontrace test, same warm sensible mechanism. The physical complete stock
 # is 1e-4kg/m2, not trace; original phase must be undersaturated at endpoint.
 a=archive['traces0'][-1].copy();A=a[:8].reshape(2,4).copy();A[0,2]=1e-4;A[0,3]=q.H(199.999,A[0,:2].sum(),A[0,2]);U,M,C,dt,K=a[8:];B,V,s=y.equilibrium_sensible(A,U,M,C,dt,K);assert abs(B[0,0]-A[0,0]-1e-4)<1e-12
 out['nontrace']=np.stack((np.r_[A.ravel(),U,M,C,dt,K],np.r_[s['equilibrium'].ravel(),U,M,C,dt,K],np.r_[B.ravel(),V,M,C,dt,K]));nontrace={k:v for k,v in s.items()if k!='equilibrium'}
 # Cold/large ice equilibrium unsupported even if sensible warm bound fails.
 A[0,2]=100.;A[0,3]=q.H(199.999,A[0,:2].sum(),A[0,2])
 try:y.equilibrium_sensible(A,U,M,C,dt,K);raise AssertionError('missing failclosed')
 except ValueError as ex:reason=str(ex)
 # Explicit finite tau law can only convert fraction of finite donor; compare
 # Q117 exponential factor on all failed halfsteps.
 negative={}
 for f in [.5,.8,100.]:
  A[0,2]=f;A[0,3]=q.H(199.999,A[0,:2].sum(),f)
  try:y.equilibrium_sensible(A,U,M,C,dt,K);raise AssertionError('missing negative branch')
  except ValueError as ex:negative[str(f)]=str(ex)
  out['negative'+str(f)]=np.r_[A.ravel(),U,M,C,dt,K]
 assert negative['0.8']=='complete sublimation not equilibrium justified'
 for a in rows:a['finiteFractionTau600']=-np.expm1(-(a['h']/2)/600.);assert a['finiteFractionTau600']<1.
 np.savez_compressed(P/'controls.npz',**out);(P/'controls.json').write_text(json.dumps(dict(trials=rows,Q117Parity=count,Q117ArchiveError=archive117Err,negative=negative,priorParity=checks,archiveErr=archiveErr,nontrace=nontrace,negativeReason=reason),indent=2,allow_nan=False));print('parity',count,checks,'nontrace',nontrace,'negative',reason,flush=True)
if __name__=='__main__':main()
