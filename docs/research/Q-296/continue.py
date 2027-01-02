"""Continuous actual Q135/Q129 integration; no state reset at seasonal boundaries."""
import sys,importlib.util,math,json,time
from pathlib import Path
import numpy as np
P=Path(__file__).parent.resolve()
sys.path.insert(0,str(P.parent/'Q-165'))
sys.path.insert(0,str(P.parent/'Q-135'))
import cached as cached
from pathway import capture,routefile
import extend as ext
import bridge as bridge
import repair as repair
import model as x
from run import SCALARS,RAW_EVENTS,FKEYS,MODES
q=x.q129;W=x.W;N=x.N;DT=q.DT;SOLSEC=88775.244;H=1200.
def save(p,doc):
 tmp=p.with_suffix('.tmp');tmp.write_text(json.dumps(doc,indent=2,allow_nan=False));tmp.replace(p)
def metrics(v):return q.metrics(*q.unpack(v))
def execute(target=22,prefix='continue'):
 prior=json.loads((P.parent/'Q-289/continue-index.json').read_text());last=prior['chunks'][-1];assert prior['status']=='complete';f=P.parent/'Q-289'/last['file'];assert x.sha(f)==last['sha']=='892335fd9ce4a44deb02bbaab06c69aacafa03e64dc4c250587d58cc8f2ded95'
 with np.load(f,allow_pickle=False) as raw:initial=raw['states'][-1].copy()
 A,U,M=q.unpack(initial);j0=prior['sourceIndex'];ii=last['calendarIndex'];rem=last['remainingMacro'];elapsed=prior['elapsed'];t0=elapsed;k=prior['steps'];k0=k;net=0.;b0=q.books(A,U,M);comparisons=[];chunks=[];status='running';reason=None;begin=time.process_time();calendar0=[ii,rem]
 checkpoint=P/f'{prefix}-index.json';firstSol=1
 if checkpoint.exists():
  old=json.loads(checkpoint.read_text());assert old['status']=='running' and old['sourceIndex']==j0 and old['dt']==H and old['solSec']==SOLSEC
  chunks=old['chunks'];last=chunks[-1];fp=P/last['file'];assert x.sha(fp)==last['sha']
  with np.load(fp,allow_pickle=False) as f:A,U,M=q.unpack(f['states'][-1])
  elapsed=old['elapsed'];ii=last['calendarIndex'];rem=last['remainingMacro'];net=old['net'];k=old['steps'];comparisons=old['comparisons'];firstSol=last['sol']+1
  assert abs(elapsed-t0-last['sol']*SOLSEC)<1e-7
  begin=time.process_time()-old['CPU']
 for sol in range(firstSol,target+1):
  start=elapsed;states=[q.pack(A,U,M)];stats=[];rec=[];trials=[];routes=[];samples={};rows=[];before=[];after=[];proof=[];repaired=[];repairmeta=[];phasefix=[];phasemeta=[];extensions=[];extensionmeta=[];cachedstats=np.zeros((3,2),dtype=np.int64);last=None;totals=np.zeros((len(MODES),4));oldidx=ii
  targetSeconds=t0+sol*SOLSEC
  while elapsed<targetSeconds-1e-7:
   if ii>=len(q.END):status='fail closed';reason='source calendar end';break
   h=min(H,rem,targetSeconds-elapsed)
   while True:
    try:B,V,Z,s,stage,events,calls,fixes,phase,extra,cache,route=capture(A,U,M,h,q.SOL[ii]);break
    except (ValueError,FloatingPointError) as e:
     trials.append([elapsed,ii,h,str(e)]);h*=.5
     if h<60:
      status='fail closed';reason=str(e)
      bad=[dict(t=tt,forcingIndex=int(ind),h=hh,reason=rr)for tt,ind,hh,rr in trials if tt==elapsed]
      np.savez_compressed(P/'blocker.npz',origin=q.pack(A,U,M));save(P/'blocker.json',bad)
      break
   if status!='running':break
   assert events==RAW_EVENTS
   routes.append(route)
   for pos,key in enumerate(['geom','decode','soil']):cachedstats[pos]+=[cache[key]['hits'],cache[key]['misses']]
   l=len(stats);records=[elapsed,h,ii,rem,k];rec.append(records);stats.append([s[key]for key in SCALARS]+s['contacts']);net+=s['net']
   for aa,ee,bb,uu,vv,mm,cc,info in extra:
    extensions.append(np.stack((np.r_[aa.ravel(),uu,mm,cc],np.r_[ee.ravel(),uu,mm,cc],np.r_[bb.ravel(),vv,mm,cc])));extensionmeta.append(dict(step=l,**info))
   for phaseidx,aa,bb,uu,vv,mm,cc,dt,kk,info in phase:
    E=info['equilibrium'];phasefix.append(np.stack((np.r_[aa.ravel(),uu,mm,cc,dt,kk],np.r_[E.ravel(),uu,mm,cc,dt,kk],np.r_[bb.ravel(),vv,mm,cc,dt,kk])));phasemeta.append(dict(step=l,phaseCall=phaseidx,**{k:v for k,v in info.items()if k!='equilibrium'}))
   for contactidx,band,aa,bb,uu,mm,cc,info in fixes:
    repaired.append(np.stack((np.r_[aa.ravel(),uu,mm,cc],np.r_[bb.ravel(),uu,mm,cc])));repairmeta.append(dict(step=l,stage=contactidx,band=band,**info))
   for j,call in enumerate(calls):
    for b,a in enumerate(call):
     mode=MODES.index(a['mode']);totals[mode]+=[1,W[b]*abs(a['proposed']),W[b]*abs(a['actual']),W[b]*a['entropy0']]
   if l==0 or l%48==0 or elapsed+h>=targetSeconds-1e-7:
    samples[str(l)]=stage;dd=dict(zip(events,stage));before.append([dd['H1'],dd['C3']]);after.append([dd['V1_raw'],dd['V2_raw']])
    for j,call in enumerate(calls):
     for b,a in enumerate(call):
      rows.append([l,j,b,MODES.index(a['mode']),*[0 if a[f]is None else a[f]for f in FKEYS],*a['packet']]);proof.extend([[l,j,b,*v]for v in a['proof']])
   A,U,M=B,V,Z;k+=1;elapsed+=h;rem-=h;states.append(q.pack(A,U,M))
   if rem<=1e-7:
    comparisons.append(dict(t=elapsed,sourceIndex=ii,Ls=float(q.END[ii]),corrected=metrics(states[-1]),old=metrics(q.pack(*q.initial(ii)))));ii+=1;rem=DT
  fname=f'{prefix}-sol{sol:02}.npz';p=P/fname;tmp=p.with_suffix('.tmp.npz')
  np.savez_compressed(tmp,states=np.array(states),stats=np.array(stats).reshape(-1,len(SCALARS)+3),records=np.array(rec).reshape(-1,5),before=np.array(before),after=np.array(after),rows=np.array(rows).reshape(-1,4+len(FKEYS)+4),proof=np.array(proof).reshape(-1,6),sampleIdx=np.array(list(map(int,samples)),dtype=int),repaired=np.array(repaired).reshape(-1,2,11),phasefix=np.array(phasefix).reshape(-1,3,13),extensions=np.array(extensions).reshape(-1,3,11),**{'stage_'+i:v for i,v in samples.items()})
  assert tmp.stat().st_size<800000;tmp.replace(p)
  chunk=dict(sol=sol,start=start,end=elapsed,steps=len(stats),file=fname,bytes=p.stat().st_size,sha=x.sha(p),totals=totals.tolist(),trialFailures=trials,calendarIndex=ii,remainingMacro=rem,ledger=(q.books(A,U,M)-b0-np.array([0,0,net])).tolist(),metrics=metrics(states[-1]))
  chunk['route']=routefile(sol,routes);chunk['repaired']=repairmeta;chunk['phasefix']=phasemeta;chunk['extensions']=extensionmeta;chunk['cacheHitsMisses']=cachedstats.tolist();chunks.append(chunk)
  if elapsed>=t0+target*SOLSEC-1e-7:status='complete'
  doc=dict(status=status,reason=reason,targetSols=target,conditionalPhaseEquilibrium=True,extendedPhaseEquilibrium=True,exactCache=True,solSec=SOLSEC,sourceIndex=j0,sourceLs=float(q.END[j0]),elapsed=elapsed,steps=k,sourceElapsed=t0,sourceSteps=k0,sourceCalendar=calendar0,sourceCheckpoint=prior['chunks'][-1]['file'],dt=H,net=net,initial=metrics(initial),chunks=chunks,comparisons=comparisons,keys=list(SCALARS)+['Q105Contact','mixedHeatContact','mixedPacketContact'],stageKeys=RAW_EVENTS,modes=MODES,FKEYS=FKEYS,CPU=time.process_time()-begin)
  save(P/f'{prefix}-index.json',doc)
  print(prefix,'sol',sol,'elapsed',elapsed,'steps',k,'status',status,'Ls',q.END[ii-1],'P',chunk['metrics']['P'],'caps',chunk['metrics']['caps'],'cloud',chunk['metrics']['cloudGlobalKg'],'retries',len(trials),'CPU',doc['CPU'],flush=True)
  if status!='running':break
if __name__=='__main__':execute(int(sys.argv[1])if len(sys.argv)>1 else 22,sys.argv[2]if len(sys.argv)>2 else 'continue')
