"""Independent Q135 pressure-integral and packet verifier, extended to continuous calendar."""
from pathlib import Path
import sys,json,numpy as np
P=Path(__file__).parent.resolve()
sys.path.insert(0,str(P.parent/'Q-135'))
sys.path.insert(0,str(P.parent/'Q-165'))
import cached as cached
import extend as ext
import bridge as bridge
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
def phasecheck(triple,info):
 from scipy.optimize import brentq
 A,E,B=[v0[:8].reshape(2,4)for v0 in triple];U,M,C,dt,K=triple[0,8:];V=triple[2,8];f=A[0,2];assert f>0 and E[0,2]==0 and B[0,2]==0 and f==info['convertedKg'];v.equal('phase fixed H',E[:,3],A[:,3]);v.equal('phase constant upper',A[1],E[1]);v.equal('sensible same components',E[:,:3],B[:,:3]);v.equal('fixed sensible upper',E[1],B[1]);v.equal('no ground frost transition',triple[:,9:],np.tile(triple[0,9:],(3,1)))
 v.audit('explicit gas gain',E[0,0]-A[0,0]-f,1e-10);v.audit('explicit solid loss',A[0,2]-E[0,2]-f,0.);v.audit('phase NC unchanged',E[:,1]-A[:,1],0.)
 a=v.decode(A);e=v.decode(E);b=v.decode(B);Tg=x.TR+U/C;Tg2=x.TR+V/C;Q=V-U
 assert M==0 and 85<=e['t'][0]<=a['t'][0]<=200<=b['t'][0]<=Tg2<=Tg and not info['rateKnown']
 # independent affinity via direct pressure integral. Fixed loaded weights and
 # composition c rises, T decreases, psat increasing; dS/dm=-R*r>0.
 def affinity(A,z):
  Pc=z['P'];Pi=z['p'];mean=(Pc*np.log(Pc)-Pi*np.log(Pi))/(Pc-Pi)-1
  return np.log(A[0,0]/z['n'][0])+mean-bridge.q.log_sat(z['t'][0])
 af0=affinity(A,a);af1=affinity(E,e);assert af0<=af1+1e-12 and af1<0
 v.audit('phase initial affinity',af0-info['initialAffinity'],2e-12);v.audit('complete phase affinity',af1-info['endAffinity'],2e-12);v.audit('fixed phase energy',e['E'].sum()-a['E'].sum(),2e-6);v.audit('phase latent closure',x.CP*a['m'][0]*(e['t'][0]-a['t'][0])+f*bridge.q.latent(a['t'][0]),1e-6)
 # Independent sensible nonlinear equation using bare ground and all gas
 # lower layer: analytic root Q=(dt K ΔT)/(1+dt K (1/Cair+1/Cground)).
 ca=x.CP*E[0,:2].sum();root=K*dt*(e['t'][0]-Tg)/(1+K*dt*(1/ca+1/C));v.audit('independent implicit sensible Q',Q-root,2e-7);v.audit('reported sensible Q',Q-info['heat'],2e-7);v.audit('sensible exact H',B[:,3]-E[:,3]-np.array([-Q,0.]),2e-7)
 v.audit('sensible energy',b['E'].sum()-e['E'].sum()+Q,2e-6);v.audit('whole C NC',np.array([(A[:,0]+A[:,2]).sum(),A[:,1].sum()])-np.array([(B[:,0]+B[:,2]).sum(),B[:,1].sum()]),1e-9)
 W=a['p']*(b['z']-a['z']);v.audit('shared hydrostatic work',W-info['work'],2e-6);v.audit('energy partition',b['E']-a['E']-(B[:,3]-A[:,3])-np.array([-W,W]),2e-6)
 groundS=C*np.log(Tg2/Tg);v.audit('phase entropy independent',e['S']-a['S']-info['phaseEntropy'],2e-7);v.audit('heat entropy independent',b['S']-e['S']+groundS-info['heatEntropy'],2e-7);v.audit('whole entropy independent',b['S']-a['S']+groundS-info['S'],2e-7);v.audit('phase entropy loss',min(0.,e['S']-a['S']),2e-7);v.audit('heat entropy loss',min(0.,b['S']-e['S']+groundS),2e-7)
 # For finite tau every nonzero fraction remnant is positive analytically.
 assert 0<np.exp(-dt/600.)<1.
def phaseonly(pair,info):
 A,E=[v0[:8].reshape(2,4)for v0 in pair];j=info['layer'];f=A[j,2];assert f>0 and E[j,2]==0 and f==info['convertedKg'];v.equal('extension phase fixed H',E[:,3],A[:,3]);v.equal('extension phase other layer',A[1-j],E[1-j]);v.equal('extension phase unchanged ground',pair[0,8:],pair[1,8:]);v.audit('extension explicit gas gain',E[j,0]-A[j,0]-f,1e-10);v.audit('extension NC',E[:,1]-A[:,1],0.)
 a=v.decode(A);e=v.decode(E);assert 85<=e['t'][j]<=200 and 85<=a['t'][j]<=200 and e['t'][j]<=a['t'][j]+1e-10 and not info['rateKnown']
 def affinity(A,z):
  P=z['P'];Pi=z['p'];mean=np.log(Pi)-1 if j==1 else (P*np.log(P)-Pi*np.log(Pi))/(P-Pi)-1
  return np.log(A[j,0]/z['n'][j])+mean-bridge.q.log_sat(z['t'][j])
 af0=affinity(A,a);af1=affinity(E,e);assert af0<=af1+1e-12 and af1<0;v.audit('extension phase affinity',np.array([af0,af1])-np.array([info['initialAffinity'],info['endAffinity']]),2e-12)
 v.audit('extension phase pressure',np.array([a['P'],a['p']])-np.array([e['P'],e['p']]),2e-9);v.audit('extension phase E',e['E'].sum()-a['E'].sum(),2e-6);v.audit('extension latent exact',x.CP*a['m'][j]*(e['t'][j]-a['t'][j])+f*bridge.q.latent(a['t'][j]),1e-6);v.audit('extension phase entropy agreement',e['S']-a['S']-info['phaseEntropy'],2e-7);v.audit('extension phase entropy',min(0.,e['S']-a['S']),2e-7)
 W=a['p']*(e['z']-a['z']);v.audit('extension phase work',W-info['phaseWork'],2e-6);v.audit('extension phase energy partition',e['E']-a['E']-np.array([-W,W]),2e-6)
def extensioncheck(triple,info):
 phaseonly(triple[:2],info);A,E,B=[v0[:8].reshape(2,4)for v0 in triple];a=v.decode(A);e=v.decode(E);b=v.decode(B);j=info['layer'];assert b['t'][j]>=200 and B[j,2]==0 and q.q.geom(B)['pc'][j]<=np.exp(q.q.log_sat(200.))
 v.audit('extension stock C NC',np.array([(A[:,0]+A[:,2]).sum(),A[:,1].sum()])-np.array([(B[:,0]+B[:,2]).sum(),B[:,1].sum()]),1e-9)
 if info['stage']=='RAD':
  dh=np.array(info['radH']);du=info['radGround'];v.audit('extension radiant H unchanged',B[:,3]-A[:,3]-dh,2e-7);v.audit('extension radiant U unchanged',triple[2,8]-triple[0,8]-du,2e-7);v.audit('extension radiant E exactly external',b['E'].sum()-a['E'].sum()+du-dh.sum()-du,2e-6)
 else:
  v.equal('extension contact species',E[:,:3],B[:,:3]);v.equal('extension contact ground',triple[0,8:],triple[2,8:]);Q=info['heatJm2'];v.audit('extension contact heat',B[:,3]-E[:,3]-np.array([-Q,Q]),2e-7);v.audit('extension contact E',b['E'].sum()-e['E'].sum(),2e-6);v.audit('extension contact entropy agreement',b['S']-e['S']-info['contactEntropy'],2e-7);v.audit('extension combined entropy agreement',b['S']-a['S']-info['totalEntropy'],2e-7)
  assert e['t'][0]>=b['t'][0]>=b['t'][1]-1e-10 and b['t'][1]>=e['t'][1]
  scale=x.R*b['n']*b['t']/(x.G*b['m']);v.audit('extension contact neutral',max(0.,(scale[0]-scale[1])/max(scale)),3e-13)
def check_sources(stage,keys,group,h,solar):
 dd=dict(zip(keys,stage))
 for triple,info in group:
  j=info['band'];label=info['stage']
  if label=='RAD':
   A,U,M=q.unpack(dd['C2']);met=q.geometry(A,U,M);gas=A[:,:,[0,1,3]];surf,air,lw,sw,re=q.m.radiation(met['Tg'],met['T'],gas,M,solar,q.W,q.lat,q.g,H=0.)
   v.audit('actual Q105 radiant H flux',h*air[j]-np.array(info['radH']),2e-7);v.audit('actual Q105 radiant ground flux',h*surf[j]-info['radGround'],2e-7)
   v.equal('actual RAD phase donor before',triple[0,:8].reshape(2,4)[info['layer']],A[j,info['layer']]);v.equal('actual RAD repaired final',triple[2,:10],dd['RAD'][j])
  else:
   prev={'C1':'V1','C2':'P1','C3':'P2','C4':'H2'}[label];v.equal('actual contact phase before',triple[0,:10],dd[prev][j]);v.equal('actual contact repaired final',triple[2,:10],dd[label][j])
def eq(a,b):
 if isinstance(a,np.ndarray):assert np.array_equal(a,b);return
 if isinstance(a,dict):
  assert a.keys()==b.keys()
  for k in a:eq(a[k],b[k])
 elif isinstance(a,(list,tuple)):
  assert len(a)==len(b)
  for aa,bb in zip(a,b):eq(aa,bb)
 else:assert a==b,(a,b)
def audit(prefix='continue'):
 m=json.loads((P/f'{prefix}-index.json').read_text());prior=json.loads((P.parent/'Q-296/continue-index.json').read_text());last=prior['chunks'][-1];assert x.sha(P.parent/'Q-296'/last['file'])==last['sha'];initial=np.load(P.parent/'Q-296'/last['file'])['states'][-1].copy();z0=iv.independent(initial);prev=z0;previous=initial;t=prior['elapsed'];ii=last['calendarIndex'];rem=last['remainingMacro'];net=0.;steps=prior['steps'];repairs=0;phaseRepairs=0;extensionCount=0;packets=0;proofs=0;sampled=0;verified=[];cmps=[];mins={k:float('inf') for k in ('transportSmin','localPhaseSmin','contactSmin')};maxD=0.;counted=np.zeros((len(MODES),4));wrapRaw={};wrapReplay=[];onsetRaw={};onset=[];cloudRaw={};cloudOnset=[];cloudPeak={"kg":0.};peakInput=None;seenSouth=set(np.flatnonzero((q.lat<0)&(z0['M']>0)));southBands=[];bandRaw={}
 idx=lambda k:m['keys'].index(k)
 for c in m['chunks']:
  fp=P/c['file'];assert fp.stat().st_size==c['bytes']<800000 and x.sha(fp)==c['sha'];raw=np.load(fp,allow_pickle=False);prefix0=c.get('entryPrefix','');a={k[len(prefix0):]:raw[k].copy()for k in raw.files if k.startswith(prefix0)};raw.close();ss=a['states'];rr=a['records'];st=a['stats'];z=v.equal('checkpoint continuity',ss[0],previous);assert len(ss)==len(st)+1==c['steps']+1;groups={}
  for p0 in a['proof']:groups.setdefault(tuple(map(int,p0[:3])),[]).append(p0[3:])
  for i,s in enumerate(st):
   h=rr[i,1];v.audit('continuous chronology',rr[i]-[t,h,ii,rem,steps],1e-8);assert 0<h<=m['dt'];z=iv.independent(ss[i+1]);steps+=1;t+=h;rem-=h;net+=s[idx('net')]
   cloudKg=float(W@z['ice'].sum(1))*q.AREA
   if cloudKg>cloudPeak['kg']:
    cloudPeak=dict(kg=cloudKg,sol=c['sol'],localStep=i,globalStartingStep=int(rr[i,4]),h=float(h),index=ii,Ls=float(q.END[ii]),time=t,layerKg=(W@z['ice']*q.AREA).tolist(),maxLocalKgM2=float(z['ice'].max()),maxBand=int(np.unravel_index(np.argmax(z['ice']),z['ice'].shape)[0]));peakInput=(ss[i].copy(),ss[i+1].copy(),s.copy(),rr[i].copy())
   if not cloudOnset and not np.any(prev['ice']>0) and np.any(z['ice']>0):
    A0,U0,M0=q.unpack(ss[i]);BB,VV,ZZ,st0,stage0,key0,calls0,fix0,phase0,extra0=ext.step(A0,U0,M0,h,q.SOL[ii],strict=True,conditional=True,extend=True);v.equal('uncached airborne onset endpoint',q.pack(BB,VV,ZZ),ss[i+1]);v.equal('airborne onset scalar ledger',np.array([st0[key]for key in SCALARS]+st0['contacts']),s)
    eventChron=[];priorStage=ss[i]
    for label,cur in zip(key0,stage0):
     if label.endswith('_raw'):continue
     pa=iv.independent(priorStage,True);pb=iv.independent(cur,True)
     for b,j in np.argwhere((pa['ice']==0)&(pb['ice']>0)):
      eventChron.append(dict(stage=label,band=int(b),latitude=float(q.lat[b]),layer=int(j),ice=float(pb['ice'][b,j]),beforeT=float(pa['T'][b,j]),afterT=float(pb['T'][b,j]),beforePc=float(pa['pc'][b,j]),afterPc=float(pb['pc'][b,j]),beforeAffinity=float(np.log(pa['pc'][b,j])-q.q.log_sat(pa['T'][b,j])),afterAffinity=float(np.log(pb['pc'][b,j])-q.q.log_sat(pb['T'][b,j])),localGasCO2Delta=float(pb['A'][b,j,0]-pa['A'][b,j,0])))
     priorStage=cur
    assert eventChron
    cloudRaw=dict(before=ss[i].copy(),after=ss[i+1].copy(),stages=stage0,stats=s.copy(),record=rr[i].copy())
    cloudOnset.append(dict(sol=c['sol'],localStep=i,globalStartingStep=int(rr[i,4]),h=float(h),index=ii,Ls=float(q.END[ii]),time=t,Pbefore=float(q.metrics(*q.unpack(ss[i]))['P']),Pafter=float(q.metrics(*q.unpack(ss[i+1]))['P']),stageKeys=key0,cloudGlobalKg=q.metrics(*q.unpack(ss[i+1]))['cloudGlobalKg'],events=eventChron))
   newBands=[int(j)for j in np.flatnonzero((q.lat<0)&(z['M']>0))if int(j)not in seenSouth]
   if newBands:
    A0,U0,M0=q.unpack(ss[i]);BB,VV,ZZ,st0,stage0,key0,calls0,fix0,phase0,extra0=ext.step(A0,U0,M0,h,q.SOL[ii],strict=True,conditional=True,extend=True);v.equal('uncached expanding south frost endpoint',q.pack(BB,VV,ZZ),ss[i+1]);v.equal('expanding south frost scalar ledger',np.array([st0[key]for key in SCALARS]+st0['contacts']),s)
    for j in newBands:
     assert M0[j]==0.;priorStage=ss[i];eventChron=[]
     for label,cur in zip(key0,stage0):
      if label.endswith('_raw'):continue
      if priorStage[j,9]==0 and cur[j,9]>0:
       pa=iv.independent(priorStage,True);pb=iv.independent(cur,True);eventChron.append(dict(stage=label,latitude=float(q.lat[j]),mass=float(cur[j,9]),beforeTg=float(pa['Tg'][j]),afterTg=float(pb['Tg'][j]),beforePc=float(pa['pc'][j,0]),afterPc=float(pb['pc'][j,0]),beforeAffinity=float(np.log(pa['pc'][j,0])-q.q.log_sat(pa['Tg'][j])),afterAffinity=float(np.log(pb['pc'][j,0])-q.q.log_sat(pb['Tg'][j])),localGasCO2Delta=float(pb['A'][j,:,0].sum()-pa['A'][j,:,0].sum())))
      priorStage=cur
     assert eventChron
     k='band'+str(j);bandRaw.update({k+'_before':ss[i].copy(),k+'_after':ss[i+1].copy(),k+'_stages':stage0,k+'_stats':s.copy(),k+'_record':rr[i].copy()})
     southBands.append(dict(sol=c['sol'],localStep=i,globalStartingStep=int(rr[i,4]),h=float(h),index=ii,Ls=float(q.END[ii]),time=t,Pbefore=float(q.metrics(*q.unpack(ss[i]))['P']),Pafter=float(q.metrics(*q.unpack(ss[i+1]))['P']),stageKeys=key0,southCapsKg=q.metrics(*q.unpack(ss[i+1]))['caps'][1]*1e15,events=eventChron));seenSouth.add(j)
   if not onset and not np.any(prev['M'][q.lat<0]>0) and np.any(z['M'][q.lat<0]>0):
    A0,U0,M0=q.unpack(ss[i]);BB,VV,ZZ,st0,stage0,key0,calls0,fix0,phase0,extra0=ext.step(A0,U0,M0,h,q.SOL[ii],strict=True,conditional=True,extend=True);v.equal('uncached first south frost endpoint',q.pack(BB,VV,ZZ),ss[i+1]);v.equal('first south frost scalar ledger',np.array([st0[key]for key in SCALARS]+st0['contacts']),s)
    dd=dict(zip(key0,stage0));j=int(np.flatnonzero((q.lat<0)&(ZZ>0))[0]);assert M0[j]==0.;priorStage=ss[i];eventChron=[]
    for label in key0:
     cur=dd[label]
     if not label.endswith('_raw') and priorStage[j,9]==0 and cur[j,9]>0:
      pa=iv.independent(priorStage,True);pb=iv.independent(cur,True);eventChron.append(dict(stage=label,band=j,latitude=float(q.lat[j]),mass=float(cur[j,9]),beforeTg=float(pa['Tg'][j]),afterTg=float(pb['Tg'][j]),beforePc=float(pa['pc'][j,0]),afterPc=float(pb['pc'][j,0]),beforeAffinity=float(np.log(pa['pc'][j,0])-q.q.log_sat(pa['Tg'][j])),afterAffinity=float(np.log(pb['pc'][j,0])-q.q.log_sat(pb['Tg'][j])),localGasCO2Delta=float(pb['A'][j,:,0].sum()-pa['A'][j,:,0].sum())))
     if not label.endswith('_raw'):priorStage=cur
    assert eventChron
    onsetRaw=dict(before=ss[i].copy(),after=ss[i+1].copy(),stages=stage0,stats=s.copy(),record=rr[i].copy())
    onset.append(dict(sol=c['sol'],localStep=i,globalStartingStep=int(rr[i,4]),h=float(h),index=ii,Ls=float(q.END[ii]),time=t,Pbefore=float(q.metrics(*q.unpack(ss[i]))['P']),Pafter=float(q.metrics(*q.unpack(ss[i+1]))['P']),stageKeys=key0,southCapsKg=q.metrics(*q.unpack(ss[i+1]))['caps'][1]*1e15,events=eventChron))

   v.audit('global stock C NC',z['book'][:2]-z0['book'][:2],1e-8);v.audit('external energy per step',z['book'][2]-prev['book'][2]-s[idx('net')],2e-6);v.audit('cumulative energy',z['book'][2]-z0['book'][2]-net,2e-4);v.audit('post stability',max(0.,max(z['D'])),3e-13);maxD=max(maxD,max(z['D']))
   atm=W@(z['ice']-prev['ice']).sum(1);ground=W@(z['M']-prev['M']);delta=s[idx('upperDm')]+s[idx('lowerDm')]-s[idx('groundSnow')]-s[idx('warmSublime')];v.audit('airborne ice ledger',atm-delta,1e-8);v.audit('ground snow ledger',ground-s[idx('groundSnow')]-s[idx('surfaceDm')],1e-8);v.audit('atmospheric mass pressure change',W@(z['Ps']-prev['Ps'])+G*ground,2e-9)
   for label,tol in [('transportSmin',1e-7),('localPhaseSmin',2e-7),('contactSmin',1e-7)]:v.audit(label,min(0.,s[idx(label)]),tol);mins[label]=min(mins[label],s[idx(label)])
   if rem<=1e-7:
    if ii>0 and q.END[ii]<q.END[ii-1]:
     A0,U0,M0=q.unpack(ss[i]);BB,VV,ZZ,st0,stage0,key0,calls0,fix0,phase0,extra0=ext.step(A0,U0,M0,h,q.SOL[ii],strict=True,conditional=True,extend=True);v.equal('uncached actual calendar wrap endpoint',q.pack(BB,VV,ZZ),ss[i+1]);v.audit('actual calendar wrap external net',st0['net']-s[idx('net')],1e-8)
     wrapRaw['before']=ss[i].copy();wrapRaw['after']=ss[i+1].copy();wrapRaw['stages']=stage0;wrapRaw['stats']=s.copy();wrapRaw['record']=rr[i].copy()
     wrapReplay.append(dict(sol=c['sol'],localStep=i,globalStep=int(rr[i,4]),h=float(h),index=ii,prevLs=float(q.END[ii-1]),Ls=float(q.END[ii]),time=t,Pbefore=float(q.metrics(*q.unpack(ss[i]))['P']),Pafter=float(q.metrics(*q.unpack(ss[i+1]))['P']),stageKeys=key0))
    cmps.append((t,ii,ss[i+1].copy()));ii+=1;rem=q.DT
   if i in a['sampleIdx']:
    si=list(a['sampleIdx']).index(i);raw=a['stage_'+str(i)];A,U,M=q.unpack(ss[i]);B,V,Z,stats,stage,keys,calls,fixes,phase,extra=ext.step(A,U,M,h,q.SOL[int(rr[i,2])],strict=True,conditional=True,extend=True);v.equal('exact stage replay',raw,stage);v.equal('exact corrected final replay',q.pack(B,V,Z),ss[i+1]);v.equal('uncached complete scalar stats',np.array([stats[key]for key in SCALARS]+stats['contacts']),s);dd=dict(zip(keys,raw));sampled+=1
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
  for triple,info in zip(a['phasefix'],c['phasefix']):
   phasecheck(triple,info);phaseRepairs+=1
  assert len(a['phasefix'])==len(c['phasefix']);assert len(a['repaired'])==len(c['repaired'])
  evgroups={}
  for triple,info in zip(a['extensions'],c['extensions']):
   extensioncheck(triple,info);extensionCount+=1;evgroups.setdefault(info['step'],[]).append((triple,info))
  assert len(a['extensions'])==len(c['extensions'])
  for i0,group in evgroups.items():
   A0,U0,M0=q.unpack(ss[i0]);ii0=int(rr[i0,2]);hh=rr[i0,1];BB,VV,ZZ,stt,stages,keys,calls,fixes,phase,extra=ext.step(A0,U0,M0,hh,q.SOL[ii0],strict=True,conditional=True,extend=True);v.equal('actual extension step final',q.pack(BB,VV,ZZ),ss[i0+1]);assert len(extra)==len(group);check_sources(stages,keys,group,hh,q.SOL[ii0])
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
  try:ext.step(A,U,M,fail[2],q.SOL[fail[1]],strict=True,conditional=True,extend=True);raise AssertionError('missing blocker')
  except ValueError as ex:assert str(ex)==fail[3],(str(ex),fail[3])
 control=json.loads((P/'controls.json').read_text())
 for row in control['rows']:
  if row['case']=='Q153':
   docs=json.loads((P.parent/'Q-153/blocker.json').read_text());rr=next(z for z in docs if z['h']==row['step']);ar=np.load(P.parent/'Q-153/blocker.npz',allow_pickle=False);A,U,M=q.unpack(ar['origin']);h=rr['h'];ii=rr['forcingIndex']
  elif row['case']=='source':
   A,U,M=q.unpack(initial);h=1200;ii=prior['chunks'][-1]['calendarIndex']
  else:
   chunk=prior['chunks'][row['sol']-1];ar=np.load(P.parent/'Q-296'/chunk['file'],allow_pickle=False);prefix0=chunk.get('entryPrefix','');i0=row['step'];A,U,M=q.unpack(ar[prefix0+'states'][i0]);h=ar[prefix0+'records'][i0,1];ii=int(ar[prefix0+'records'][i0,2])
  a=cached.step(A,U,M,h,q.SOL[ii],cache=False);b=cached.step(A,U,M,h,q.SOL[ii],cache=True);eq(a[:-1],b[:-1])
  if row['case']=='Q153':
   for en in [False,True]:
    try:cached.step(A,U,M,h,q.SOL[ii],conditional=False,extend=False,cache=en);raise AssertionError('missing finite rejection')
    except ValueError as ex:assert str(ex)==rr['reason']
 wraps=[]
 for j,row in enumerate(m['comparisons']):
  ii1=row['sourceIndex']
  if q.END[ii1]<q.END[ii1-1]:
   assert ii1>m['sourceCalendar'][0]
   wraps.append(dict(previousIndex=ii1-1,index=ii1,previousLs=float(q.END[ii1-1]),Ls=float(q.END[ii1]),time=row['t'],relativeSols=(row['t']-m['sourceElapsed'])/m['solSec']))
 blockerChecks=0
 if m['status']=='fail closed':
  bad=json.loads((P/'blocker.json').read_text());archive=np.load(P/'blocker.npz',allow_pickle=False);v.equal('exact subsequent blocker origin',archive['origin'],previous)
  for i,b in enumerate(bad):
   try:ext.step(*q.unpack(previous),b['h'],q.SOL[b['forcingIndex']],strict=True,conditional=True,extend=True);raise AssertionError('missing new blocker')
   except ValueError as ex:assert str(ex)==b['reason'];blockerChecks+=1
 if wrapReplay:np.savez_compressed(P/'crossing.npz',**wrapRaw)
 if onset:np.savez_compressed(P/'south-onset.npz',**onsetRaw)
 if cloudOnset:np.savez_compressed(P/'cloud-onset.npz',**cloudRaw)
 if peakInput is not None:
  pp,qq,ss0,rr0=peakInput;B,V,Z,st0,stage0,key0,calls0,fix0,phase0,extra0=ext.step(*q.unpack(pp),float(rr0[1]),q.SOL[int(rr0[2])],strict=True,conditional=True,extend=True);v.equal('uncached airborne peak endpoint',q.pack(B,V,Z),qq);v.equal('uncached airborne peak ledger',np.array([st0[key]for key in SCALARS]+st0['contacts']),ss0);np.savez_compressed(P/'cloud-peak.npz',before=pp,after=qq,stages=stage0,stats=ss0,record=rr0);cloudPeak['stageKeys']=key0
 if southBands:np.savez_compressed(P/'south-expansion.npz',**bandRaw)
 observedChecks=0
 if (P/'observations.json').exists():
  obs=json.loads((P/'observations.json').read_text());prevRows=prior['comparisons'];prev0=json.loads((P.parent/'Q-165/continue-index.json').read_text())['comparisons'];current={a['sourceIndex']:a for a in [*[z for z in prev0 if z['Ls']<10],*json.loads((P.parent/'Q-171/continue-index.json').read_text())['comparisons'],*json.loads((P.parent/'Q-177/continue-index.json').read_text())['comparisons'],*json.loads((P.parent/'Q-183/continue-index.json').read_text())['comparisons'],*json.loads((P.parent/'Q-189/continue-index.json').read_text())['comparisons'],*json.loads((P.parent/'Q-195/continue-index.json').read_text())['comparisons'],*json.loads((P.parent/'Q-203/continue-index.json').read_text())['comparisons'],*json.loads((P.parent/'Q-209/continue-index.json').read_text())['comparisons'],*json.loads((P.parent/'Q-215/continue-index.json').read_text())['comparisons'],*json.loads((P.parent/'Q-221/continue-index.json').read_text())['comparisons'],*json.loads((P.parent/'Q-227/continue-index.json').read_text())['comparisons'],*json.loads((P.parent/'Q-233/continue-index.json').read_text())['comparisons'],*json.loads((P.parent/'Q-239/continue-index.json').read_text())['comparisons'],*json.loads((P.parent/'Q-245/continue-index.json').read_text())['comparisons'],*json.loads((P.parent/'Q-251/continue-index.json').read_text())['comparisons'],*json.loads((P.parent/'Q-257/continue-index.json').read_text())['comparisons'],*json.loads((P.parent/'Q-263/continue-index.json').read_text())['comparisons'],*json.loads((P.parent/'Q-278/continue-index.json').read_text())['comparisons'],*json.loads((P.parent/'Q-280/continue-index.json').read_text())['comparisons'],*json.loads((P.parent/'Q-289/continue-index.json').read_text())['comparisons'],*prevRows,*m['comparisons']]};raw=(P.parent/'Q-10/carbon/vl_avep.dat').read_text().splitlines();vals=[]
  for line in raw:
   a=line.split()
   if len(a)>16 and a[0]in ('VL1','VL2') and a[1]=='2' and a[16]=='BB' and 0<=float(a[15])<=.001 and float(a[4])>0:vals.append((a[0],float(a[2]),float(a[4])))
  rawRows=[line.split() for line in raw if len(line.split())>=17];first=obs['rows'][0];firstNew=next((a for a in obs['rows']if a['LsRange'][0]>=50),None)
  for row in obs['rows']:
   lo,hi=row['LsRange'];indices=[i for i,L in enumerate(q.END)if lo<=L<hi];assert len(indices)==row['macroCount'] and all(i in current for i in indices)
   for key,label in [('correctedGlobalMedianPa','corrected'),('oldGlobalMedianPa','old')]:
    p0=np.median([current[i][label]['P']for i in indices]);v.audit('independent observed-bin model median',p0-row[key],1e-10);v.audit('independent relative bin',p0/first[key]-1-row[key+'RelativeFirstBin'],1e-12);observedChecks+=2
    if firstNew is not None and lo>=50:v.audit('independent relative new bin',p0/firstNew[key]-1-row[key+'RelativeFirstNewBin'],1e-12);observedChecks+=1
   for site,cover in row['siteCoverage'].items():
    siteRows=[a for a in rawRows if a[0]==site and a[1]=='2' and lo<=float(a[2])<hi]
    expected=[len(siteRows),sum(float(a[4])>0 for a in siteRows),sum(a[16]=='BB' for a in siteRows),sum(a[16]=='BB' and 0<=float(a[15])<=.001 and float(a[4])>0 for a in siteRows)]
    actual=[cover[k]for k in ('allYear2Rows','positivePressureRows','BBRows','qualityAccepted')]
    assert expected==actual and cover['medianSuppressed']==(expected[-1]<3) and (site in row['sites'])==(expected[-1]>=3)
    observedChecks+=6
   for site,s0 in row['sites'].items():
    values=[x[2]for x in vals if x[0]==site and lo<=x[1]<hi];assert len(values)==s0['n'];p0=np.median(values);v.audit('independent Viking raw median',p0-s0['localMedian'],1e-12)
    if site in first['sites']:v.audit('independent Viking ratio',p0/first['sites'][site]['localMedian']-1-s0['relativeFirstBin'],1e-12)
    if firstNew is not None and lo>=50 and site in firstNew['sites']:v.audit('independent Viking new ratio',p0/firstNew['sites'][site]['localMedian']-1-s0['relativeFirstNewBin'],1e-12);observedChecks+=1
    observedChecks+=2
 result=dict(cloudPeak=cloudPeak,southExpansion=southBands,cloudOnset=cloudOnset,observationChecks=observedChecks,southOnset=onset,wrapReplay=wrapReplay,blockerChecks=blockerChecks,actualNewHeatRepairs=repairs,actualConditionalPhaseEvents=phaseRepairs,actualExtendedEvents=extensionCount,exactCacheControls=control['cases'],exactCacheSpeedup=control['speedup'],calendarWraps=wraps,status=m['status'],sols=verified,acceptedSteps=steps-m['sourceSteps'],independentChecks=v.count+iv.count,sampledSteps=sampled,sampledPackets=packets,proofs=proofs,allVerticalPacketTotals=counted.tolist(),worst=v.worst,independentPressureWorst=iv.worst,minimumEntropy=mins,maxD=maxD,calendarBoundaries=len(cmps),lastStateSha=x.sha(P/m['chunks'][-1]['file']))
 (P/f'{prefix}-verification.json').write_text(json.dumps(result,indent=2,allow_nan=False));print(result,flush=True)
if __name__=='__main__':audit(sys.argv[1] if len(sys.argv)>1 else 'continue')
