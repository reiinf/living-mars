"""Recover exact already-saved full north270fine result from raw trajectory.
Previous archive-size assertion fired after all accepted states were written;
no recomputation of trajectory, no invented CPU or rejected trials.
"""
from run import *
def main():
 name='north270fine';case=next(c for c in CASES if c[0]==name);name,group,ls,latitude,seconds,maxh=case;j0=base.find(ls);idx=int(np.argmin(abs(lat-latitude)));path=P/f'{name}.npz';vp=P/f'{name}-vertical.npz'
 assert vp.exists() and vp.stat().st_size>=800000
 with np.load(path,allow_pickle=False)as ar:
  state=ar['states'].copy();st=ar['stats'].copy();rec=ar['records'].copy();samples=sorted(int(k.split('_')[1])for k in ar.files if k.startswith('stage_'))
 with np.load(vp,allow_pickle=False)as f:data={k:f[k].copy()for k in f.files}
 pr=data['packets'];pf=data['proof'];assert len(state)==len(rec)+1==len(st)+1 and len(pr)==len(st)*2*N;assert abs(rec[-1,:2].sum()-seconds)<1e-7
 expected=np.minimum.reduce([np.full(len(rec),maxh),rec[:,3],seconds-rec[:,0]]);assert np.max(abs(expected-rec[:,1]))<1e-7 # each accepted h exactly first attempted h; no hidden retries
 verticalInfo=compact_vertical(vp,data)
 A0,U0,M0=q129.unpack(state[0]);A,U,M=q129.unpack(state[-1]);met0=q129.metrics(A0,U0,M0);met=q129.metrics(A,U,M);initialBook=q129.books(A0,U0,M0);b=q129.books(A,U,M);rad=float(st[:,SCALARS.index('net')].sum());ledger=b-initialBook-np.array([0.,0.,rad]);partialMacros=[]
 for k,row in enumerate(rec):
  if abs(row[1]-row[3])<=1e-7:
   ii=int(row[2]);other=q129.initial(ii);a=q129.metrics(*q129.unpack(state[k+1]));b=q129.metrics(*other);partialMacros.append(dict(archiveIndex=ii,Ls=float(END[ii]),modelPressure=a['P'],q105Pressure=b['P'],modelCaps=a['caps'],q105Caps=b['caps'],modelCloudKg=a['cloudGlobalKg'],modelSurfaceEF=a['surfaceEF'][idx],archiveSurfaceEF=b['surfaceEF'][idx]))
 sums=('net','lw','sw','transportSGain','transportNeg','warmCount','warmSublime','phaseSGain','contactSGain','contactHeat','contactPacket','upperDm','lowerDm','upperFall','groundSnow','surfaceDm','heat');mins=('transportSmin','localPhaseSmin','contactSmin');maxs=('dC','dNC','dE','radResidual','workRes','transportRel','donorFrac','densityPre','densityPost');summ={k:float(st[:,SCALARS.index(k)].sum())for k in sums};summ.update({k:float(st[:,SCALARS.index(k)].min())for k in mins});summ.update({k:float(abs(st[:,SCALARS.index(k)]).max())for k in maxs});summ['contacts']=np.sum(st[:,-3:],axis=0).tolist()
 val=lambda k:pr[:,4+FKEYS.index(k)];sw=W[pr[:,2].astype(int)];mode=pr[:,3].astype(int);vs=dict(modeCounts={k:int(np.count_nonzero(mode==j))for j,k in enumerate(MODES)},proposedGross=float(sw@abs(val('proposed'))),acceptedGross=float(sw@abs(val('actual'))),blockedGross=float(sw@(abs(val('proposed'))-abs(val('actual')))),weightedEntropy=float(sw@val('entropy0')),minLocalEntropy=float(val('entropy0').min()),maxEnergyErr=float(val('energyError').max()),maxInterfaceError=float(val('interfaceError').max()),proofs=len(pf),minCertified=float(pf[:,5].min())if len(pf)else 0.)
 result=dict(name=name,group=group,LsSource=float(END[j0]),sourceIndex=j0,targetLs=ls,latitude=latitude,targetSeconds=seconds,elapsedSeconds=float(rec[-1,:2].sum()),macroBoundaryComparisons=partialMacros,maxDt=maxh,cloud=True,contacts=True,warm=True,status='pass',reason=None,steps=len(st),retries=0,trialFailures=[],ledger=ledger.tolist(),initial=met0,final=met,initialSurfaceEF=met0['surfaceEF'][idx],finalSurfaceEF=met['surfaceEF'][idx],initialColumnEF=met0['columnEF'][idx],finalColumnEF=met['columnEF'][idx],summary=summ,verticalSummary=vs,CPU=None,archive=path.name,bytes=path.stat().st_size,sha=sha(path),**verticalInfo,sampledStages=samples,keys=list(SCALARS)+['Q105Contact','mixedHeatContact','mixedPacketContact'],stageKeys=RAW_EVENTS,verticalKeys=['step','stage','band','mode']+FKEYS+['packetC','packetNC','packetIce','packetH'],modes=MODES,recovery='Full raw trajectory and vertical arrays were saved before the initial >800k serialization assertion. All accepted h equal first proposed h; no retries. Lossless compact split; CPU not recorded, do not infer.')
 (P/f'{name}.json').write_text(json.dumps(result,indent=2,allow_nan=False));print(name,result['status'],len(st),met['P'],met['caps'],met['cloudGlobalKg'],verticalInfo,vs)
if __name__=='__main__':main()
