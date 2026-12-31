"""Independent Q135 pressure-integral and packet verifier, extended to continuous calendar."""
from pathlib import Path
import sys,json,numpy as np
P=Path(__file__).parent.resolve()
sys.path.insert(0,str(P.parent/'Q-135'))
import model as x
import verify as v
from run import SCALARS,FKEYS,MODES
q=x.q129;W=x.W;G=x.G;N=x.N;iv=v.iv
def audit(prefix='north'):
 m=json.loads((P/f'{prefix}-index.json').read_text());initial=q.pack(*q.initial(m['sourceIndex']));z0=iv.independent(initial);prev=z0;previous=initial;t=0.;ii=m['sourceIndex']+1;rem=q.DT;net=0.;steps=0;packets=0;proofs=0;sampled=0;verified=[];cmps=[];mins={k:float('inf') for k in ('transportSmin','localPhaseSmin','contactSmin')};maxD=0.;counted=np.zeros((len(MODES),4))
 idx=lambda k:m['keys'].index(k)
 for c in m['chunks']:
  fp=P/c['file'];assert fp.stat().st_size==c['bytes']<800000 and x.sha(fp)==c['sha'];a=np.load(fp,allow_pickle=False);ss=a['states'];rr=a['records'];st=a['stats'];z=v.equal('checkpoint continuity',ss[0],previous);assert len(ss)==len(st)+1==c['steps']+1;groups={}
  for p0 in a['proof']:groups.setdefault(tuple(map(int,p0[:3])),[]).append(p0[3:])
  for i,s in enumerate(st):
   h=rr[i,1];v.audit('continuous chronology',rr[i]-[t,h,ii,rem,steps],1e-8);assert 0<h<=m['dt'];z=iv.independent(ss[i+1]);steps+=1;t+=h;rem-=h;net+=s[idx('net')]
   v.audit('global stock C NC',z['book'][:2]-z0['book'][:2],1e-8);v.audit('external energy per step',z['book'][2]-prev['book'][2]-s[idx('net')],2e-6);v.audit('cumulative energy',z['book'][2]-z0['book'][2]-net,2e-4);v.audit('post stability',max(0.,max(z['D'])),3e-13);maxD=max(maxD,max(z['D']))
   atm=W@(z['ice']-prev['ice']).sum(1);ground=W@(z['M']-prev['M']);delta=s[idx('upperDm')]+s[idx('lowerDm')]-s[idx('groundSnow')]-s[idx('warmSublime')];v.audit('airborne ice ledger',atm-delta,1e-8);v.audit('ground snow ledger',ground-s[idx('groundSnow')]-s[idx('surfaceDm')],1e-8);v.audit('atmospheric mass pressure change',W@(z['Ps']-prev['Ps'])+G*ground,2e-9)
   for label,tol in [('transportSmin',1e-7),('localPhaseSmin',2e-7),('contactSmin',1e-7)]:v.audit(label,min(0.,s[idx(label)]),tol);mins[label]=min(mins[label],s[idx(label)])
   if rem<=1e-7:
    cmps.append((t,ii,ss[i+1].copy()));ii+=1;rem=q.DT
   if i in a['sampleIdx']:
    si=list(a['sampleIdx']).index(i);raw=a['stage_'+str(i)];A,U,M=q.unpack(ss[i]);B,V,Z,stats,stage,keys,calls=x.step(A,U,M,h,q.SOL[int(rr[i,2])],strict=True);v.equal('exact stage replay',raw,stage);v.equal('exact corrected final replay',q.pack(B,V,Z),ss[i+1]);dd=dict(zip(keys,raw));sampled+=1
    for label in keys:
     if not label.endswith('_raw'):iv.independent(dd[label],True)
    for j in range(2):
     aa,uu,mm=q.unpack(a['before'][si,j]);bb,vv,zz=q.unpack(a['after'][si,j]);v.equal('sample before',a['before'][si,j],dd['H1' if j==0 else 'C3']);v.equal('sample raw after',a['after'][si,j],dd['V1_raw' if j==0 else 'V2_raw']);v.equal('ground U',uu,vv);v.equal('ground M',mm,zz);full,_,_=x.OLD_VERTICAL(aa,h/2)
     for b in range(N):
      row=a['rows'][(si*2+j)*N+b];assert tuple(row[:3])==(i,j,b);d=dict(zip(FKEYS,row[4:4+len(FKEYS)]));d['mode']=MODES[int(row[3])];d['packet']=row[-4:];p=groups.get((i,j,b),[]);v.packet_check(aa[b],bb[b],h/2,d,p);packets+=1;proofs+=len(p)
      if d['mode']=='full':v.equal('old full exact',bb[b],full[b])
   prev=z
  previous=ss[-1].copy();v.audit('end checkpoint calendar',np.array([t,ii,rem])-np.array([c['end'],c['calendarIndex'],c['remainingMacro']]),1e-8)
  for k,key in enumerate(['P','caps','cloudGlobalKg']):v.audit('end metric '+key,np.array(q.metrics(*q.unpack(previous))[key])-np.array(c['metrics'][key]),1e-7)
  assert int(np.array(c['totals'])[:,0].sum())==36*len(st);counted+=np.array(c['totals']);verified.append(c['sol'])
  print('verified',prefix,c['sol'],steps,flush=True)
 assert len(cmps)==len(m['comparisons']);assert steps==m['steps']
 for (t1,ii1,state1),row in zip(cmps,m['comparisons']):
  assert ii1==row['sourceIndex'];v.audit('actual Q105 calendar match',np.array([t1,q.END[ii1]])-np.array([row['t'],row['Ls']]),1e-8)
  for label,metric in [('corrected',q.metrics(*q.unpack(state1))),('old',q.metrics(*q.initial(ii1)))]:
   for key in ('P','caps','cloudGlobalKg','surfaceEF','columnEF','heights'):v.audit('comparison '+label+' '+key,np.array(metric[key])-np.array(row[label][key]),1e-8)
 sources=json.loads((P/'sources.json').read_text())
 for f,h in sources.items():assert x.sha(P.parents[2]/f)==h
 if m['status']=='fail closed':
  fail=m['chunks'][-1]['trialFailures'][-1];A,U,M=q.unpack(previous)
  try:x.step(A,U,M,fail[2],q.SOL[fail[1]],strict=True);raise AssertionError('missing blocker')
  except ValueError as ex:assert str(ex)==fail[3],(str(ex),fail[3])
 blockerChecks=0
 if prefix=='north' and m['status']=='fail closed':
  from scipy.optimize import brentq
  bad=json.loads((P/'blocker.json').read_text());archive=np.load(P/'blocker.npz',allow_pickle=False);v.equal('blocked exact origin',archive['origin'],previous);orig=q.contact
  for i,b in enumerate(bad):
   traces=[]
   def capture(A,U,M,enabled=True):
    traces.append(q.pack(A,U,M));return orig(A,U,M,enabled)
   q.contact=capture
   try:x.step(*q.unpack(previous),b['step'],q.SOL[b['forcingIndex']],strict=True);raise AssertionError('missing blocker')
   except ValueError as ex:assert str(ex)==b['reason'];blockerChecks+=1
   finally:q.contact=orig
   v.equal('blocker exact rejected contact traces',np.array(traces),archive['trace'+str(i)]);assert b['stage']=='C'+str(len(traces))
   v.equal('blocker rejected band stock',traces[-1][b['band'],:8].reshape(2,4),archive['contact'+str(i)])
   A=archive['contact'+str(i)];zz=v.decode(A);v.audit('independent blocker T',zz['t']-b['T'],2e-10)
   R=x.R;scale=R*zz['n']*zz['t']/(G*zz['m']);v.audit('independent blocker D',(scale[0]-scale[1])/max(scale)-b['densityContrast'],3e-13)
   Q=b['heatProbe']['diagnosticNeutralQ'];B=A.copy();B[:,3]+=np.array([-Q,Q]);end=v.decode(B);v.audit('diagnostic exact stored material',end['t']-b['heatProbe']['diagnosticT'],2e-10);v.audit('diagnostic total E',end['E'].sum()-zz['E'].sum(),2e-6);scale=R*end['n']*end['t']/(G*end['m']);v.audit('diagnostic density neutral',(scale[0]-scale[1])/max(scale),3e-13);v.audit('diagnostic entropy',end['S']-zz['S']-b['heatProbe']['diagnosticEntropy'],2e-7)
   # Positive heat capacities imply monotone cooling/warming for fixed stocks.
   # The final temperature ordering proves 1/Tupper−1/Tlower≥0 along whole path.
   assert 85<=zz['t'][1]<=end['t'][1]<=200 and 400>=zz['t'][0]>=end['t'][0]>end['t'][1] and Q>0
   assert end['S']>zz['S'];blockerChecks+=1
   for f in [1e-8,1e-7,1./64]:
    mass=zz['m'];cap=mass.prod()/mass.sum();p=A*(cap/mass)[:,None];BB=A+f*(p[::-1]-p)
    assert BB[0,2]>0 and BB[0,3]>q.q.H(200,BB[0,:2].sum(),BB[0,2]);blockerChecks+=1
 result=dict(blockerChecks=blockerChecks,status=m['status'],sols=verified,acceptedSteps=steps,independentChecks=v.count+iv.count,sampledSteps=sampled,sampledPackets=packets,proofs=proofs,allVerticalPacketTotals=counted.tolist(),worst=v.worst,independentPressureWorst=iv.worst,minimumEntropy=mins,maxD=maxD,calendarBoundaries=len(cmps),lastStateSha=x.sha(P/m['chunks'][-1]['file']))
 (P/f'{prefix}-verification.json').write_text(json.dumps(result,indent=2,allow_nan=False));print(result,flush=True)
if __name__=='__main__':audit(sys.argv[1] if len(sys.argv)>1 else 'north')
