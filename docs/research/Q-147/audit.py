"""Independent Q135 pressure-integral and packet verifier, extended to continuous calendar."""
from pathlib import Path
import sys,json,numpy as np
P=Path(__file__).parent.resolve()
sys.path.insert(0,str(P.parent/'Q-135'))
import repair as repair
import model as x
import verify as v
from run import SCALARS,FKEYS,MODES
q=x.q129;W=x.W;G=x.G;N=x.N;iv=v.iv
def heatcheck(pair,info):
 from scipy.optimize import brentq
 A=pair[0,:8].reshape(2,4);B=pair[1,:8].reshape(2,4);v.equal('unchanged fixed stocks',A[:,:3],B[:,:3]);v.equal('unchanged ground state',pair[0,8:],pair[1,8:]);a=v.decode(A);b=v.decode(B);v.audit('pressure invariant',np.array([a['P'],a['p']])-np.array([b['P'],b['p']]),2e-9);Q=info['heatJm2'];v.audit('heat exact amount',B[:,3]-A[:,3]-np.array([-Q,Q]),2e-7)
 # Analytic Cp solid bound: Q70 L'(T)=(R*T/TT) fpp(1-T/TT).
 # fpp(u)=positive*u^-0.1-negative*u^0.9 strictly decreases with u.
 # If fpp<0, Cp solid>CP; if >=0, T fpp increases with T, so minCp at 200 K.
 cpmin=x.CP-repair.q.m.q70.derivatives(200.)[1];assert cpmin>0
 assert a['t'][0]>=b['t'][0]>=b['t'][1]>=a['t'][1] and Q>0
 for j in range(2):
  lo,hi=(85,200)if A[j,2]>0 else(80,400)
  assert lo<=a['t'][j]<=hi and lo<=b['t'][j]<=hi
 r=x.R*a['n']/a['m'];scale=r*a['t'];assert scale[0]>scale[1]
 # Independent root in stored thermal support; exact monotonic contrast
 # follows from positive capacities, spontaneous entropy slope from T order.
 def diff(heat):
  C=A.copy();C[:,3]+=np.array([-heat,heat]);return float(r@ (v.tt(C)*np.array([1.,-1.])))
 v.audit('neutral contrast',diff(Q),2e-10)
 cap=info['thermalBound'];assert 0<Q<=cap+1e-9
 if diff(cap)<0:
  root=brentq(diff,0.,cap,xtol=1e-10);v.audit('independent first neutral root',root-Q,2e-6)
 v.audit('full physical E',b['E'].sum()-a['E'].sum(),2e-6);work=a['p']*(b['z']-a['z']);v.audit('interface work',work-info['workJm2'],2e-6);v.audit('physical E partition',b['E']-a['E']-(B[:,3]-A[:,3])-np.array([-work,work]),2e-6);v.audit('full entropy agreement',b['S']-a['S']-info['dS'],2e-7);v.audit('entropy lower bound',min(0.,b['S']-a['S']),2e-7)
 v.audit('entropy slope opening',1/a['t'][1]-1/a['t'][0]-info['entropySlope0'],1e-12);v.audit('entropy slope end',1/b['t'][1]-1/b['t'][0]-info['entropySlope1'],1e-12)
def audit(prefix='continue'):
 m=json.loads((P/f'{prefix}-index.json').read_text());prior=json.loads((P.parent/'Q-141/north-index.json').read_text());last=prior['chunks'][-1];assert x.sha(P.parent/'Q-141'/last['file'])==last['sha'];initial=np.load(P.parent/'Q-141'/last['file'])['states'][-1].copy();z0=iv.independent(initial);prev=z0;previous=initial;t=prior['elapsed'];ii=last['calendarIndex'];rem=last['remainingMacro'];net=0.;steps=prior['steps'];repairs=0;packets=0;proofs=0;sampled=0;verified=[];cmps=[];mins={k:float('inf') for k in ('transportSmin','localPhaseSmin','contactSmin')};maxD=0.;counted=np.zeros((len(MODES),4))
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
    si=list(a['sampleIdx']).index(i);raw=a['stage_'+str(i)];A,U,M=q.unpack(ss[i]);B,V,Z,stats,stage,keys,calls,fixes=repair.step(A,U,M,h,q.SOL[int(rr[i,2])],strict=True);v.equal('exact stage replay',raw,stage);v.equal('exact corrected final replay',q.pack(B,V,Z),ss[i+1]);dd=dict(zip(keys,raw));sampled+=1
    for label in keys:
     if not label.endswith('_raw'):iv.independent(dd[label],True)
    for j in range(2):
     aa,uu,mm=q.unpack(a['before'][si,j]);bb,vv,zz=q.unpack(a['after'][si,j]);v.equal('sample before',a['before'][si,j],dd['H1' if j==0 else 'C3']);v.equal('sample raw after',a['after'][si,j],dd['V1_raw' if j==0 else 'V2_raw']);v.equal('ground U',uu,vv);v.equal('ground M',mm,zz);full,_,_=x.OLD_VERTICAL(aa,h/2)
     for b in range(N):
      row=a['rows'][(si*2+j)*N+b];assert tuple(row[:3])==(i,j,b);d=dict(zip(FKEYS,row[4:4+len(FKEYS)]));d['mode']=MODES[int(row[3])];d['packet']=row[-4:];p=groups.get((i,j,b),[]);v.packet_check(aa[b],bb[b],h/2,d,p);packets+=1;proofs+=len(p)
      if d['mode']=='full':v.equal('old full exact',bb[b],full[b])
   prev=z
  for pair,info in zip(a['repaired'],c['repaired']):
   heatcheck(pair,info);repairs+=1
  assert len(a['repaired'])==len(c['repaired']);previous=ss[-1].copy();v.audit('end checkpoint calendar',np.array([t,ii,rem])-np.array([c['end'],c['calendarIndex'],c['remainingMacro']]),1e-8)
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
  try:repair.step(A,U,M,fail[2],q.SOL[fail[1]],strict=True);raise AssertionError('missing blocker')
  except ValueError as ex:assert str(ex)==fail[3],(str(ex),fail[3])
 control=json.loads((P/'controls.json').read_text());ar=np.load(P/'controls.npz',allow_pickle=False);oldar=np.load(P.parent/'Q-141/blocker.npz',allow_pickle=False);oldrows=json.loads((P.parent/'Q-141/blocker.json').read_text())
 for i,b in enumerate(control['trials']):
  pair=ar['contact'+str(i)];v.equal('actual prior rejected contact',pair[0,:8].reshape(2,4),oldar['contact'+str(i)]);v.equal('actual prior ground stock',pair[0,8:],oldar['ground'+str(i)]);heatcheck(pair,b)
  rr=oldrows[i];A,U,M=q.unpack(oldar['origin'])
  try:x.step(A,U,M,rr['step'],q.SOL[rr['forcingIndex']],strict=True);raise AssertionError('missing legacy rejected trial')
  except ValueError as ex:assert str(ex)==rr['reason']
  B,V,Z,s,stage,keys,calls,fixes=repair.step(A,U,M,rr['step'],q.SOL[rr['forcingIndex']],strict=True);assert b['fullStatus']=='pass';v.equal('actual fixed complete trial',q.pack(B,V,Z),ar['full'+str(i)]);v.equal('actual full fixed stages',stage,ar['stage'+str(i)])
 # Independent replay on all prior endpoint and heldout raw vectors.
 pp=P.parent/'Q-123';ep=json.loads((pp/'endpoints.json').read_text());archive=np.load(pp/'endpoints.npz',allow_pickle=False)
 for a in ep:
  row=archive[str(a['id'])];A=row[0,:8].reshape(2,4);B,s=repair.adjust(A,row[0,8],row[0,9],a['C']);v.equal('prior Q123 exact parity',B,row[1,:8].reshape(2,4))
 held=json.loads((pp/'feedback.json').read_text())['rows'];nc=0
 with np.load(pp/'feedback-new.npz')as f:
  for a in held:
   if not a['key'].startswith('new'):continue
   key=a['key']+'_adj_'
   for aa,bb in [(f[key+'input'],f[key+'state'][0]),*zip(f[key+'pre'],f[key+'post'])]:
    B,s=repair.adjust(aa[:8].reshape(2,4),aa[8],aa[9],a['C']);v.equal('disjoint Q105 feedback exact parity',B,bb[:8].reshape(2,4));nc+=1
 blockerChecks=0
 if m['status']=='fail closed':
  bad=json.loads((P/'blocker.json').read_text());archive=np.load(P/'blocker.npz',allow_pickle=False);v.equal('exact subsequent blocker origin',archive['origin'],previous);orig=repair.q.sensible
  for i,b in enumerate(bad):
   traces=[]
   def capture(A,U,M,C,dt,K=.1):
    traces.append(np.r_[A.ravel(),U,M,C,dt,K]);return orig(A,U,M,C,dt,K)
   repair.q.sensible=capture
   try:repair.step(*q.unpack(previous),b['h'],q.SOL[b['forcingIndex']],strict=True);raise AssertionError('missing new blocker')
   except ValueError as ex:assert str(ex)==b['reason'];blockerChecks+=1
   finally:repair.q.sensible=orig
   v.equal('subsequent rejected sensible traces',np.array(traces),archive['traces'+str(i)]);aa=traces[-1];A=aa[:8].reshape(2,4);B=archive['supported'+str(i)][:8].reshape(2,4);zz=v.decode(A);bb=v.decode(B);v.audit('subsequent sensible input T',zz['t']-b['T'],2e-10);v.audit('supported boundary T',bb['t']-b['supportedBoundaryT'],2e-10)
   v.equal('boundary same components',A[:,:3],B[:,:3]);v.audit('supported boundary heat conservation',bb['E'].sum()-zz['E'].sum()+b['supportedBoundaryHeat'],2e-6);assert b['residual'][0]>1e-6 or b['residual'][1]<-1e-6
 result=dict(blockerChecks=blockerChecks,actualNewHeatRepairs=repairs,legacyEndpoints=len(ep),heldoutParity=nc,status=m['status'],sols=verified,acceptedSteps=steps-m['sourceSteps'],independentChecks=v.count+iv.count,sampledSteps=sampled,sampledPackets=packets,proofs=proofs,allVerticalPacketTotals=counted.tolist(),worst=v.worst,independentPressureWorst=iv.worst,minimumEntropy=mins,maxD=maxD,calendarBoundaries=len(cmps),lastStateSha=x.sha(P/m['chunks'][-1]['file']))
 (P/f'{prefix}-verification.json').write_text(json.dumps(result,indent=2,allow_nan=False));print(result,flush=True)
if __name__=='__main__':audit(sys.argv[1] if len(sys.argv)>1 else 'continue')
