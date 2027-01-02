"""Independent physical packet and phase/thermal ledger on actual selected steps.
No alternate solver, prescribed snowfall, cloud optics or calibrated rate.
"""
from audit import P,q,W,G,v,iv,ext,x,SCALARS
import numpy as np,json,math
from scipy.integrate import quad
from scipy.optimize import brentq
M117=q.q; C=q.C; CP=x.CP; R=x.R; TR=x.TR

def col(A,U,M,C0):
 a=v.decode(A)
 if M==0:Tg=TR+U/C0
 else:Tg=brentq(lambda t:C0*(t-TR)+M*(CP*(t-TR)-M117.latent(t))-U,85,200,xtol=1e-11)
 S=a['S']+C0*np.log(Tg)+(M*(CP*np.log(Tg)-R*M117.log_sat(Tg)-M117.latent(Tg)/Tg)if M else 0.)
 # Independent quadrature of pressure-weighted height at actual hydrostatic interfaces.
 sc=R*a['n']*a['t']/(G*a['m']);Ps,Pi=a['P'],a['p'];z=a['z']
 mean=np.array([quad(lambda y:sc[0]*np.log(Ps/(Pi+y*(Ps-Pi))),0,1,epsabs=1e-12)[0],z+sc[1]])
 return a,Tg,S,mean

def audit(k,e,tol):v.audit(k,e,tol)
def run():
 d=json.loads((P/'continue-index.json').read_text());idx=lambda k:d['keys'].index(k)
 totals=np.zeros(len(d['keys']));best={};sols=[];prevCloud=d['initial']['cloudGlobalKg']
 for c in d['chunks']:
  with np.load(P/c['file'],allow_pickle=False) as ar:
   p=c.get('entryPrefix','');states=ar[p+'states'];ss=ar[p+'stats'];rr=ar[p+'records'];totals+=ss.sum(0)
   cloud=(states[:,:,[2,6]].sum(-1)@W)*q.AREA; audit('source cloud continuous',cloud[0]-prevCloud,1e-5);prevCloud=cloud[-1];imax=int(np.argmax(cloud));imin=int(np.argmin(cloud));sols.append(dict(sol=c['sol'],cloudStart=float(cloud[0]),cloudEnd=float(cloud[-1]),cloudPeak=float(cloud[imax]),cloudMin=float(cloud[imin]),cloudPeakLocalEndpoint=imax,cloudMinLocalEndpoint=imin,groundSnowKg=float(ss[:,idx('groundSnow')].sum()*q.AREA),upperFallKg=float(ss[:,idx('upperFall')].sum()*q.AREA),directSurfaceNetKg=float(ss[:,idx('surfaceDm')].sum()*q.AREA),externalNetJm2=float(ss[:,idx('net')].sum()),SWJm2=float(ss[:,idx('sw')].sum()),LWJm2=float(ss[:,idx('lw')].sum())))
   for label,mask in [('southNewBand',(states[:-1,:,9]==0)&(states[1:,:,9]>0)&(q.lat<0)),('northBare',(states[:-1,:,9]>0)&(states[1:,:,9]==0)&(q.lat>0))]:
    if label not in best and np.any(mask):
     n,b=map(int,np.argwhere(mask)[0]);best[label]=(float(states[n+1,b,9]-states[n,b,9]),c['sol'],n,states[n].copy(),states[n+1].copy(),rr[n].copy(),ss[n].copy())
   # Route trace with no retained ground solid at either accepted endpoint.
   # The maximum is selected from actual per-half ground snow, not inferred
   # from atmospheric cloud mass. Independent uncached replay below.
   routeIndex=P/'route-index.json'
   if routeIndex.exists():
    row=json.loads(routeIndex.read_text())[c['sol']-1]
    with np.load(P/row['file'],allow_pickle=False) as a:route=a[row['key']]
   else:
    with np.load(P/f"route-sol{c['sol']:02}.npz",allow_pickle=False) as a:route=a['route']
   snow=route[:,:,:,1].sum(1)
   mask=(states[:-1,:,9]==0)&(states[1:,:,9]==0)&(q.lat<0)
   metric=np.where(mask,snow,0.);n,b=np.unravel_index(np.argmax(metric),metric.shape);value=float(metric[n,b])
   if value>0 and ('transientSouthSnow' not in best or value>best['transientSouthSnow'][0]):
    best['transientSouthSnow']=(value,c['sol'],int(n),states[n].copy(),states[n+1].copy(),rr[n].copy(),ss[n].copy())
    transientBand=int(b)
   # Selected snow operator in a previously/already positive southern band
   # with both direct half exchanges nonnegative: independently prove the
   # actual route is retained at this macro endpoint (no direct loss).
   mask=(states[:-1,:,9]>0)&(states[1:,:,9]>0)&(q.lat<0)&np.all(route[:,:,:,2]>=0,axis=1)
   metric=np.where(mask,snow,0.);n,b=np.unravel_index(np.argmax(metric),metric.shape);value=float(metric[n,b])
   if value>0 and ('retainedSouthSnow' not in best or value>best['retainedSouthSnow'][0]):
    best['retainedSouthSnow']=(value,c['sol'],int(n),states[n].copy(),states[n+1].copy(),rr[n].copy(),ss[n].copy())
    retainedBand=int(b)
   # First direct loss from a previously positive ground bank. A bare bank
   # that only receives transient snow is explicitly not this transition.
   pre=np.stack((states[:-1,:,9],states[:-1,:,9]+route[:,0,:,1:].sum(2)),axis=1)
   mask=(pre>0)&(route[:,:,:,2]<0)
   if 'positiveBankFirstDirectLoss' not in best and np.any(mask):
    n,h,b=map(int,np.argwhere(mask)[0]);value=float(route[n,h,b,2]);best['positiveBankFirstDirectLoss']=(value,c['sol'],n,states[n].copy(),states[n+1].copy(),rr[n].copy(),ss[n].copy());firstLossBand=int(b);firstLossHalf=int(h)
   # First accepted net-negative macro from a bank already positive at
   # its opening, independent of any negative direct half exchange.
   mask=(states[:-1,:,9]>0)&(states[1:,:,9]<states[:-1,:,9])
   if 'positiveBankFirstNetMacroLoss' not in best and np.any(mask):
    n,b=map(int,np.argwhere(mask)[0]);value=float(states[n+1,b,9]-states[n,b,9]);best['positiveBankFirstNetMacroLoss']=(value,c['sol'],n,states[n].copy(),states[n+1].copy(),rr[n].copy(),ss[n].copy());firstNetBand=int(b)
   north=states[:,:,9][:,q.lat>0]@W[q.lat>0];south=states[:,:,9][:,q.lat<0]@W[q.lat<0]
   if 'capDominance' not in best and np.any((south[:-1]>north[:-1])!=(south[1:]>north[1:])):
    n=int(np.flatnonzero((south[:-1]>north[:-1])!=(south[1:]>north[1:]))[0]);best['capDominance']=(float(south[n+1]-north[n+1]),c['sol'],n,states[n].copy(),states[n+1].copy(),rr[n].copy(),ss[n].copy())
   for label,metric in [('groundSnow',ss[:,idx('groundSnow')]),('upperFall',ss[:,idx('upperFall')]),('surfaceGain',ss[:,idx('surfaceDm')]),('surfaceLoss',-ss[:,idx('surfaceDm')])]:
    n=int(np.argmax(metric));value=float(metric[n]);
    if label not in best or value>best[label][0]:best[label]=(value,c['sol'],n,states[n].copy(),states[n+1].copy(),rr[n].copy(),ss[n].copy())
 raw={};out=[];done={}
 for label,(value,sol,i,pp,qq,rr,st) in best.items():
  # Deduplicate if same selected step maximizes more than one pathway.
  key=f'sol{sol:02}step{i:02}'
  if key in done:
   done[key]['selectedFor'].append(label)
   if label=='transientSouthSnow':done[key]['transientSnowBand']=int(transientBand);done[key]['transientSnowLatitude']=float(q.lat[transientBand]);done[key]['transientSnowKgM2']=float(value)
   if label=='retainedSouthSnow':done[key]['retainedSnowBand']=int(retainedBand);done[key]['retainedSnowLatitude']=float(q.lat[retainedBand]);done[key]['retainedSnowKgM2']=float(value)
   if label=='positiveBankFirstDirectLoss':done[key]['firstLossBand']=firstLossBand;done[key]['firstLossHalf']=firstLossHalf;done[key]['firstLossKgM2']=float(value)
   if label=='positiveBankFirstNetMacroLoss':done[key]['firstNetLossBand']=firstNetBand;done[key]['firstNetLossKgM2']=float(value)
   continue
  records=[];counts=dict(settle=0,phase=0,surface=0);old={k:getattr(M117,k)for k in counts}
  def wrapper(name):
   def w(A,U,M,C0,*args,**kw):
    before=np.r_[A.ravel(),U,M];num=counts[name];counts[name]+=1;res=old[name](A,U,M,C0,*args,**kw)
    if name=='phase':B,info=res;V=U;Z=M;amt=info['dm'];layer=int(args[0]);band=(num%36)//2;half=num//36
    elif name=='settle':B,V,Z,info=res;amt=info['fell'];layer=int(args[0]);band=(num%36)//2;half=num//36
    else:B,V,Z,info=res;amt=info['dm'];layer=0;band=num%18;half=num//18
    if amt!=0:records.append((name,band,half,layer,float(amt),before,np.r_[B.ravel(),V,Z],dict(info)))
    return res
   return w
  try:
   for n in old:setattr(M117,n,wrapper(n))
   B,V,Z,s,stage,keys,calls,fix,phase,extra=ext.step(*q.unpack(pp),float(rr[1]),q.SOL[int(rr[2])],strict=True,conditional=True,extend=True)
  finally:
   for n,f in old.items():setattr(M117,n,f)
  assert all(counts[k]==(36 if k=='surface' else 72)for k in counts),counts
  v.equal('selected physical full step endpoint',q.pack(B,V,Z),qq);v.equal('selected physical full step stats',np.array([s[k]for k in SCALARS]+s['contacts']),st)
  rows=[];phaseLat=0.;phaseHeat=0.;groundLatProxy=0.;groundSnow=0.;upperFall=0.;surfaceDm=0.;lowerDm=0.;upperDm=0.;packetGround=0.;packetUpper=0.;potGround=0.;potUpper=0.;latPos=0.;latNeg=0.
  for name,band,half,j,amt,b,a,info in records:
   A=b[:8].reshape(2,4);B=a[:8].reshape(2,4);U,M=b[8:];V,Z=a[8:];aa,Tg,S,mean=col(A,U,M,C[band]);bb,Tg2,S2,mean2=col(B,V,Z,C[band]);weight=W[band]
   audit('actual suboperator total CO2',(B[:,0]+B[:,2]).sum()+Z-(A[:,0]+A[:,2]).sum()-M,1e-9);audit('actual suboperator NC',B[:,1]-A[:,1],1e-10);audit('actual suboperator full energy',bb['E'].sum()+V-aa['E'].sum()-U,2e-6);audit('actual suboperator entropy',min(0.,S2-S),2e-7)
   item=dict(operator=name,band=int(band),latitude=float(q.lat[band]),half=int(half),layer=j,amount=amt,Tair=aa['t'].tolist(),Tafter=bb['t'].tolist(),Tground=float(Tg),TgroundAfter=float(Tg2),groundBeforeKgM2=float(M),groundAfterKgM2=float(Z),entropy=float(S2-S))
   if name=='surface':
    # Independent hydrostatic partial pressure and actual thermodynamic
    # directional affinity at pre/post surface operator. Do not extrapolate
    # the supported CO2 solid saturation curve beyond 85..200 K.
    pp=float(aa['P']*A[0,0]/aa['n'][0]);pp2=float(bb['P']*B[0,0]/bb['n'][0])
    rat=float(math.log(pp)-M117.log_sat(Tg)) if pp>0 and 85<=Tg<=200 else None
    rat2=float(math.log(pp2)-M117.log_sat(Tg2)) if pp2>0 and 85<=Tg2<=200 else None
    item.update(surfaceMode=info['mode'],CO2PartialBeforePa=pp,CO2PartialAfterPa=pp2,saturationLogRatioBefore=rat,saturationLogRatioAfter=rat2)
    if info['mode']=='mixed weight' and rat is not None:
     assert rat*amt>0
   if name=='settle':
    assert 0<amt<=A[j,2];audit('settle donor solid mass',B[j,2]-A[j,2]+amt,1e-12);audit('settle gas unchanged',B[:,:2]-A[:,:2],0.);packet=amt*(CP*(aa['t'][j]-TR)-M117.latent(aa['t'][j])+G*mean[j]);audit('independent donor solid thermal+potential packet',packet-info['packetE'],2e-6)
    if j==0:
     audit('settle ground solid gain',Z-M-amt,1e-10);audit('settle lower physical E loss',bb['E'][0]-aa['E'][0]+packet,2e-6);audit('settle ground physical E gain',V-U-packet,2e-6);groundSnow+=weight*amt;packetGround+=weight*packet;potGround+=weight*amt*G*mean[j]
    else:
     audit('settle lower solid gain',B[0,2]-A[0,2]-amt,1e-12);audit('settle upper physical E loss',bb['E'][1]-aa['E'][1]+packet,2e-6);audit('settle lower physical E gain',bb['E'][0]-aa['E'][0]-packet,2e-6);upperFall+=weight*amt;packetUpper+=weight*packet;potUpper+=weight*amt*G*(mean[j]-mean2[0])
    item.update(packetE=packet,potentialDrop=amt*G*(mean[j]-(mean2[0]if j else 0)),fallRate=info['rate'],supportLimited=info['supportLimited'])
   elif name=='phase':
    audit('phase solid mass',B[j,2]-A[j,2]-amt,1e-12);audit('phase gas mass',B[j,0]-A[j,0]+amt,1e-11);audit('phase fixed H',B[:,3]-A[:,3],0.);L=CP*aa['m'][j]*(bb['t'][j]-aa['t'][j]);audit('exact latent sensible partition',L-(B[j,2]*M117.latent(bb['t'][j])-A[j,2]*M117.latent(aa['t'][j])),1e-6);audit('latent solver parity',L-info['latentExact'],1e-6);phaseLat+=weight*L;latPos+=weight*max(0,L);latNeg+=weight*min(0,L);lowerDm+=weight*amt if j==0 else 0;upperDm+=weight*amt if j==1 else 0;item['latentExact']=L
   else:
    audit('surface direct ground gain',Z-M-amt,1e-10);surfaceDm+=weight*amt;proxy=amt*M117.latent(Tg);groundLatProxy+=weight*proxy;item['localLatentScaleNotExact']=proxy
   rows.append(item)
  # Conditional sensible/radiative/warm projections are distinct from regular
  # phase calls. The existing independent Q183 audit verifies their exact H/S.
  audit('selected exact snow ledger',groundSnow-s['groundSnow'],1e-10);audit('selected exact upper settling ledger',upperFall-s['upperFall'],1e-10);audit('selected exact direct phase ledger',surfaceDm-s['surfaceDm'],1e-9);audit('selected exact upper phase ledger',upperDm-s['upperDm'],1e-9)
  if not phase:audit('selected exact lower phase ledger',lowerDm-s['lowerDm'],1e-9)
  dd=dict(zip(keys,stage));z1=iv.independent(dd['C2'],True);z2=iv.independent(dd['RAD'],True);audit('selected radiative external energy',z2['book'][2]-z1['book'][2]-s['net'],2e-6)
  raw.update({key+'_before':pp,key+'_after':qq,key+'_stages':stage,key+'_record':rr,key+'_stats':st,key+'_substates':np.stack([[b,a]for _,_,_,_,_,b,a,_ in records]) if records else np.empty((0,2,10))})
  rec=dict(selectedFor=[label],sol=sol,localStep=i,globalStartingStep=int(rr[4]),Ls=float(q.END[int(rr[2])]),h=float(rr[1]),stageKeys=keys,groundSnowKgM2=groundSnow,upperFallKgM2=upperFall,directSurfaceNetKgM2=surfaceDm,ordinaryPhaseLatentExactJm2=phaseLat,ordinaryPhaseLatentGrossReleaseJm2=latPos,ordinaryPhaseLatentGrossAbsorbJm2=latNeg,surfaceLatentScaleProxyJm2=groundLatProxy,externalSWJm2=s['sw'],externalLWJm2=s['lw'],externalNetJm2=s['net'],snowPacketPhysicalEJm2=packetGround,upperFallPacketPhysicalEJm2=packetUpper,snowPotentialDropJm2=potGround,upperFallPotentialDropJm2=potUpper,conditionalSensibleEvents=len(phase),extendedEvents=len(extra),suboperators=rows);
  if label=='transientSouthSnow':rec['transientSnowBand']=int(transientBand);rec['transientSnowLatitude']=float(q.lat[transientBand]);rec['transientSnowKgM2']=float(value)
  if label=='retainedSouthSnow':rec['retainedSnowBand']=int(retainedBand);rec['retainedSnowLatitude']=float(q.lat[retainedBand]);rec['retainedSnowKgM2']=float(value)
  if label=='positiveBankFirstDirectLoss':rec['firstLossBand']=firstLossBand;rec['firstLossHalf']=firstLossHalf;rec['firstLossKgM2']=float(value)
  if label=='positiveBankFirstNetMacroLoss':rec['firstNetLossBand']=firstNetBand;rec['firstNetLossKgM2']=float(value)
  out.append(rec);done[key]=rec
 np.savez_compressed(P/'settling-replay.npz',**raw)
 assert (P/'settling-replay.npz').stat().st_size<800000
 result=dict(note='accepted endpoint cloud range, actual selected settling/direct frost raw suboperator replay; atmospheric exact latent partition internal, surface dm*L(Tground) scale only, not extra source. External SW/LW and net separate.',solCycles=sols,intervalTotals={k:float(totals[idx(k)])for k in ('groundSnow','upperFall','surfaceDm','upperDm','lowerDm','warmSublime','heat','sw','lw','net')},selected=out,checks=v.count+iv.count,worst=v.worst);(P/'settling.json').write_text(json.dumps(result,indent=2,allow_nan=False));print('settling replay',len(out),'checks',result['checks'])
if __name__=='__main__':run()
