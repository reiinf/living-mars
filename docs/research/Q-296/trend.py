"""Actual signed pressure changes and persistence of Q289 S55/N85 events.
No extrapolated seasonal turnaround; sampled exact uncached extrema/first nonpositive."""
from audit import P,q,W,G,ext,SCALARS
from retention import read,sha
import numpy as np,json
def run():
 d=json.loads((P/'continue-index.json').read_text());oldP=P.parent/'Q-289'
 old=json.loads((oldP/'retreat.json').read_text())
 assert old['finalGround']==json.loads((P/'retreat.json').read_text())['openingGround']
 s55=int(np.flatnonzero(q.lat==-55)[0]);n85=int(np.flatnonzero(q.lat==85)[0]);n75=int(np.flatnonzero(q.lat==75)[0])
 rows=[];peaks={};byBand=[];count=0;states={};prev=None
 for c in d['chunks']:
  s,r,route=read(P,c)
  with np.load(P/c['file'],allow_pickle=False) as a:stats=a[c.get('entryPrefix','')+'stats']
  if prev is not None:assert np.array_equal(s[0],prev)
  prev=s[-1].copy();states[c['sol']]=(s,r,route,stats)
  pp=G*(s[:,:,[0,1,2,4,5,6]].sum(2)@W);dp=np.diff(pp);count+=len(dp)
  byBand.append(np.diff(s[:,:,9],axis=0))
  rows.append(dict(sol=c['sol'],S55Positive=int(np.count_nonzero(s[1:,s55,9]>0)),S55Max=float(s[1:,s55,9].max()),N85Start=float(s[0,n85,9]),N85End=float(s[-1,n85,9]),N75Positive=int(np.count_nonzero(s[1:,n75,9]>0)),pressureStart=float(pp[0]),pressureEnd=float(pp[-1]),delta=float(pp[-1]-pp[0]),positive=int((dp>0).sum()),zero=int((dp==0).sum()),negative=int((dp<0).sum()),cloudPeakKg=float((s[:,:,[2,6]].sum(2)@W).max()*q.AREA)))
  cases={'minStep':int(dp.argmin()),'maxStep':int(dp.argmax())}
  ix=np.flatnonzero(dp<=0)
  if len(ix):cases['firstNonpositive']=int(ix[0])
  for k,i in cases.items():
   val=float(dp[i]);row=dict(sol=c['sol'],localStep=i,globalStartingStep=int(r[i,4]),h=float(r[i,1]),activeLs=float(q.END[int(r[i,2])]),Pbefore=float(pp[i]),Pafter=float(pp[i+1]),deltaPa=val,pathPressurePa=(-G*np.array([route[i,:,:,1].sum(0)@W,np.maximum(route[i,:,:,2],0).sum(0)@W,np.minimum(route[i,:,:,2],0).sum(0)@W])).tolist())
   assert abs(sum(row['pathPressurePa'])-val)<1e-9
   if k not in peaks or (k=='minStep' and val<peaks[k]['deltaPa']) or (k=='maxStep' and val>peaks[k]['deltaPa']):peaks[k]=row
 raw={}
 for label,e in peaks.items():
  s,r,route,stats=states[e['sol']];i=e['localStep']
  B,V,Z,st,stg,keys,*_=ext.step(*q.unpack(s[i]),float(r[i,1]),q.SOL[int(r[i,2])],strict=True,conditional=True,extend=True)
  assert np.array_equal(q.pack(B,V,Z),s[i+1]);assert np.array_equal(np.array([st[k] for k in SCALARS]+st['contacts']),stats[i])
  raw[label+'_stages']=stg;raw[label+'_state']=s[i:i+2];raw[label+'_record']=r[i];e['exactUncachedEndpointStats']=True
 np.savez_compressed(P/'trend-replay.npz',**raw)
 prevReg=json.loads((oldP/'trend.json').read_text())
 oldRate=prevReg['newRatePaPerSol'];newRate=sum(x['delta']for x in rows)/len(rows)
 band=np.concatenate(byBand)
 out=dict(scope="raw accepted endpoints; prior Q289 full-sol regime vs new actual finite window; no forecast or thermal counterfactual",priorRetreatSha=sha(oldP/'retreat.json'),previousPostExhaustionRatePaPerSol=oldRate,newRatePaPerSol=newRate,acceptedSteps=count,S55PriorZeroEndpoints=prevReg['S55PriorZeroEndpoints']+prevReg['acceptedSteps']-prevReg['S55NewPositiveEndpoints'],S55NewPositiveEndpoints=sum(x['S55Positive']for x in rows),S55NewMax=max(x['S55Max']for x in rows),N75NewPositiveEndpoints=sum(x['N75Positive']for x in rows),perBandSignCounts=[dict(lat=float(q.lat[i]),loss=int((band[:,i]<0).sum()),gain=int((band[:,i]>0).sum()),zero=int((band[:,i]==0).sum()))for i in range(q.N)],pressureExtrema=peaks,rows=rows)
 (P/'trend.json').write_text(json.dumps(out,indent=2,allow_nan=False));print('trend',count,oldRate,newRate,peaks)
if __name__=='__main__':run()
