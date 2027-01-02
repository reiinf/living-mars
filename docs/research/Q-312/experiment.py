"""Finite conditional convergence experiment on exact archived Q303 forcing brackets.
The acceptance rule depends only on symmetric normalized raw state discrepancy,
never pressure sign, contact occurrence or a target value. Reject trial states
without mutating the accepted path. No replacement of Q303 or IX."""
from pathlib import Path
import sys,json,time,hashlib,math
import numpy as np
P=Path(__file__).parent.resolve()
sys.path.insert(0,str(P.parent/'Q-135'));sys.path.insert(0,str(P.parent/'Q-165'))
import cached as cache
import extend as ext
from run import SCALARS,RAW_EVENTS
q=cache.q129;W=q.W;G=q.q.G
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def js(p,d):tmp=p.with_suffix('.tmp');tmp.write_text(json.dumps(d,indent=2,allow_nan=False));tmp.replace(p)
def pressure(s):return float(G*(W@s[:,[0,1,2,4,5,6]].sum(1)))
def book(s):return np.array([W@s[:,[0,2,4,6,9]].sum(1),W@s[:,[1,5]].sum(1),W@s[:,[3,7,8]].sum(1)])
def partial(s):
 c,i=s[:,0],s[:,1]
 return G*s[:,[0,1,2,4,5,6]].sum(1)*c/(c+q.g*i)
def metric(coarse,fine,floors):
 a=np.abs(coarse-fine)/(floors+np.maximum(abs(coarse),abs(fine)))
 i,j=np.unravel_index(np.argmax(a),a.shape)
 return float(a[i,j]),[int(i),int(j)]
class Failure(Exception):pass
class Case:
 def __init__(self,origin,solar,forcing,cfg,name,mode,parameter):
  self.origin=origin.copy();self.solar=solar;self.forcing=forcing;self.cfg=cfg;self.name=name;self.mode=mode;self.parameter=parameter;self.states=[origin.copy()];self.meta=[];self.net=0.;self.maxMass=0.;self.maxER=0.;self.maxCumulative=0.;self.memo={};self.trials=[];self.opens=[];self.full=[];self.half=[];self.fine=[];self.ok=[];self.calc=0;self.uncached=[]
 def eval(self,start,h,uncached=False):
  key=(start.tobytes(),float(h),uncached)
  if key in self.memo:return self.memo[key]
  if self.mode=='adaptive' and self.calc>=self.cfg['maxDistinctTrialsPerAdaptiveCase']:raise Failure('distinct trial budget')
  self.calc+=1
  before=start.copy()
  try:
   if uncached:B,V,Z,st,stage,keys,fix,repair,phase,extra=ext.step(*q.unpack(start),h,self.solar,strict=True,conditional=True,extend=True)
   else:B,V,Z,st,stage,keys,fix,repair,phase,extra,_=cache.step(*q.unpack(start),h,self.solar,strict=True,conditional=True,extend=True,cache=True)
  except (ValueError,FloatingPointError) as e:
   self.memo[key]=(None,str(e));return self.memo[key]
  assert np.array_equal(start,before),'mutated accepted state'
  end=q.pack(B,V,Z);assert list(keys)==list(RAW_EVENTS)
  assert np.isfinite(end).all() and np.min(end[:,[0,1,2,4,5,6,9]])>=0
  b0=book(start);b1=book(end);err=b1-b0-np.array([0.,0.,st['net']])
  assert np.max(abs(err[:2]))<1e-8 and abs(err[2])<2e-6
  dd=dict(zip(keys,stage))
  contact=[]
  for a,b in [('V1','C1'),('P1','C2'),('P2','C3'),('H2','C4')]:
   ch=partial(dd[b])-partial(dd[a]);k=int(np.argmax(abs(ch)))
   contact.append([float(ch[-1]),float(ch[k]),k])
  result=dict(end=end,net=float(st['net']),stats=np.array([st[n] for n in SCALARS]+st['contacts']),contacts=contact,entropy=[float(st[n])for n in ('transportSmin','localPhaseSmin','contactSmin')],branchCounts=[len(repair),len(phase),len(extra)])
  self.memo[key]=(result,None);return self.memo[key]
 def append(self,start,t,h,res):
  assert np.array_equal(start,self.states[-1]);self.states.append(res['end'].copy());self.net+=res['net']
  err=book(res['end'])-book(start)-np.array([0.,0.,res['net']])
  cumulative=book(res['end'])-book(self.origin)-np.array([0.,0.,self.net])
  self.maxMass=max(self.maxMass,float(np.max(abs(cumulative[:2]))));self.maxER=max(self.maxER,float(abs(err[2])));self.maxCumulative=max(self.maxCumulative,float(abs(cumulative[2])))
  assert self.maxMass<1e-8 and self.maxCumulative<2e-4
  p0=pressure(start);p1=pressure(res['end'])
  self.meta.append(dict(t=float(t),h=float(h),net=res['net'],Pbefore=p0,Pafter=p1,deltaPa=p1-p0,N85Before=float(start[-1,9]),N85After=float(res['end'][-1,9]),N75After=float(res['end'][-2,9]),contactPartialJumps=res['contacts'],entropyMin=res['entropy'],branchCounts=res['branchCounts']))
  return res['end']
 def interval(self,start,t,h,eps):
  assert h>=self.cfg['minParentH'] and np.array_equal(start,self.states[-1])
  full,ef=self.eval(start,h);half,eh=self.eval(start,h/2)
  fine,efi=self.eval(half['end'],h/2)if half is not None else (None,'first half failed')
  flags=[full is not None,half is not None,fine is not None]
  error,ix=metric(full['end'],fine['end'],np.array(self.cfg['stockFloors']))if all(flags)else (None,None)
  decision='acceptFine' if error is not None and error<=eps else ('failClosed' if h<=self.cfg['minParentH'] else 'split')
  tr=dict(t=float(t),h=float(h),success=flags,errors=[ef,eh,efi],metric=error,maxIndex=ix,decision=decision,acceptedStart=len(self.states)-1)
  self.trials.append(tr);self.opens.append(start.copy())
  for l,v in [(self.full,full),(self.half,half),(self.fine,fine)]:l.append(v['end'].copy()if v is not None else np.zeros_like(start))
  if decision=='acceptFine':
   mid=self.append(start,t,h/2,half)
   return self.append(mid,t+h/2,h/2,fine)
  if decision=='failClosed':raise Failure('floor discrepancy or failed trial')
  mid=self.interval(start,t,h/2,eps)
  return self.interval(mid,t+h/2,h/2,eps)
 def run(self):
  t0=time.process_time();status='complete';reason=None
  try:
   if self.mode=='fixed':
    h=self.parameter
    for i in range(int(self.cfg['windowSeconds']/h)):
     res,reason0=self.eval(self.states[-1],h,uncached=h==1200)
     if res is None:raise Failure(reason0)
     self.append(self.states[-1],i*h,h,res)
   else:
    h=self.cfg['maxParentH']
    for i in range(int(self.cfg['windowSeconds']/h)):self.interval(self.states[-1],i*h,h,self.parameter)
  except Failure as ex:status='fail closed';reason=str(ex)
  covered=sum(x['h']for x in self.meta)
  if status=='complete':assert covered==self.cfg['windowSeconds']
  vals=[m['deltaPa']for m in self.meta];final=self.states[-1]
  assert self.maxMass<1e-8
  # Exact uncached replay on first/last and strongest contact-jump /
  # ground-deposition steps, chosen after the solve for QA only.
  if self.meta:
   candidates={0,len(self.meta)-1,int(np.argmax([max(abs(x[0])for x in m['contactPartialJumps'])for m in self.meta])),int(np.argmax([abs(m['N85After']-m['N85Before'])for m in self.meta]))}
   for k in sorted(candidates):
    m=self.meta[k];start=self.states[k]
    B,V,Z,st,stg,keys,*_=ext.step(*q.unpack(start),m['h'],self.solar,strict=True,conditional=True,extend=True)
    assert np.array_equal(q.pack(B,V,Z),self.states[k+1]);assert float(st['net'])==m['net']
    self.uncached.append(k)
  fname=f'{self.name}_{self.mode}_{str(self.parameter).replace(".","p")}.npz'
  arrays={'states':np.array(self.states),'steps':np.array([[v['t'],v['h'],v['net'],v['Pbefore'],v['Pafter']]for v in self.meta],float).reshape(-1,5)}
  if self.trials:
   arrays.update(trialOpening=np.array(self.opens),trialFull=np.array(self.full),trialHalf=np.array(self.half),trialFine=np.array(self.fine))
  np.savez_compressed(P/fname,**arrays)
  assert (P/fname).stat().st_size<800000
  return dict(window=self.name,mode=self.mode,parameter=self.parameter,status=status,reason=reason,coveredSeconds=covered,forcingIndex=self.forcing,distinctEvaluations=self.calc,acceptedSteps=len(self.meta),minH=min([v['h']for v in self.meta],default=None),maxH=max([v['h']for v in self.meta],default=None),negativeSteps=sum(x<0 for x in vals),minDeltaPa=min(vals,default=None),totalDeltaPa=pressure(final)-pressure(self.origin),finalN85KgM2=float(final[-1,9]),finalN75KgM2=float(final[-2,9]),maxN85ContactJumpPa=max([abs(v[0])for m in self.meta for v in m['contactPartialJumps']],default=0.),maxMassResidualKgM2=self.maxMass,maxStepEnergyResidualJm2=self.maxER,maxCumulativeEnergyResidualJm2=self.maxCumulative,exactUncachedIndices=self.uncached,steps=self.meta,trials=self.trials,file=fname,sha=sha(P/fname),CPU=time.process_time()-t0)
def main():
 cfg=json.loads((P/'config.json').read_text());source=P.parent/cfg['source'];idx=json.loads((source/'continue-index.json').read_text());c=idx['chunks'][cfg['sourceSol']-1];assert sha(source/c['file'])==c['sha']=='3b987b40084ef5ce31c5f8c198c110f2d268c98beb1fd306e203cce566d13872'
 with np.load(source/c['file'],allow_pickle=False)as a:s=a['states'];r=a['records'];st=a['stats']
 result=dict(sourceIndexSha=sha(source/'continue-index.json'),sourceCheckpointSha=c['sha'],configSha=sha(P/'config.json'),windows=[],cases=[])
 for win in cfg['windows']:
  name=win['name'];i=win['startLocalStep'];assert r[i,1]==r[i+1,1]==1200 and r[i,2]==r[i+1,2];ii=int(r[i,2]);solar=q.SOL[ii]
  result['windows'].append(dict(name=name,sourceLocalStep=i,sourceGlobalStep=int(r[i,4]),sourceElapsed=float(r[i,0]),forcingIndex=ii,forcingEndLs=float(q.END[ii]),openingSha=hashlib.sha256(s[i].tobytes()).hexdigest()))
  params=cfg['fixedHEvent'] if name=='trigger' else cfg['fixedHControls']
  for h in params:
   case=Case(s[i],solar,ii,cfg,name,'fixed',float(h));row=case.run()
   if h==1200:
    assert row['status']=='complete' and np.array_equal(np.array(case.states),s[i:i+3])
    for j in range(2):
     aa,_=case.eval(case.states[j],1200.,uncached=True);assert np.array_equal(aa['stats'],st[i+j])
    row['archivedBaselineExact']=True
   result['cases'].append(row);js(P/'results.json',result)
   print(name,'fixed',h,row['status'],row['acceptedSteps'],row['negativeSteps'],row['totalDeltaPa'],row['finalN85KgM2'],flush=True)
  for eps in cfg['adaptiveRelativeTolerances']:
   case=Case(s[i],solar,ii,cfg,name,'adaptive',float(eps));row=case.run();result['cases'].append(row);js(P/'results.json',result)
   print(name,'adapt',eps,row['status'],row['acceptedSteps'],len(row['trials']),row['negativeSteps'],row['totalDeltaPa'],row['finalN85KgM2'],flush=True)
if __name__=='__main__':main()
