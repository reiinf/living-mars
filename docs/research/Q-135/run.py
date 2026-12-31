"""Actual chronological Q129 seasonal windows, changed only vertical packet."""
from model import *
import argparse
SOLSEC=88775.244;DT=q129.DT;SOL=q129.SOL;END=q129.END;base=q129.base;lat=q129.lat
CASES=[('north337','Ncap',337.5,85,SOLSEC,1200),('north337fine','Ncap',337.5,85,SOLSEC,600),('north270','N270',270,85,SOLSEC,1200),('north270fine','N270',270,85,SOLSEC,600),('south90','S90',90,-85,SOLSEC,1200),('north235hold','N75',235,75,7200,1200),('south110hold','S65',110,-65,7200,1200),('south142','Scap',142.5,-85,7200,1200)]
SCALARS=('h','net','lw','sw','dC','dNC','dE','radResidual','airMaxRadK','workRes','work','massPhi','transportRel','donorFrac','transportSmin','transportSGain','transportNeg','warmCount','warmSublime','localPhaseSmin','phaseSGain','contactSmin','contactSGain','contactHeat','contactPacket','densityPre','densityPost','upperDm','lowerDm','upperFall','groundSnow','surfaceDm','heat')
PHASES=['H1','V1','V2','H2'];RAW_EVENTS=['H1_raw','H1','V1_raw','V1','C1','P1','C2','RAD','P2','C3','V2_raw','V2','H2_raw','H2','C4']
MODES=['zero_request','full','limited','entropy_blocked','domain_blocked','fail closed'];FKEYS=['proposed','actual','fraction','donor','receiver','entropy0','derivative0','derivativeEnd','certMin','evals','certIntervals','rejectedIntervals','pressureAnomaly','work','massPhi','interfaceError','energyError','speciesError','packetPV','packetInternal','packetGasH','packetSolidSensible','packetSolidLatent']

def compact_vertical(vp,data):
 if vp.stat().st_size<800000:return dict(verticalArchive=vp.name,verticalBytes=vp.stat().st_size,verticalSha=sha(vp),verticalArchives=[dict(name=vp.name,bytes=vp.stat().st_size,sha=sha(vp))])
 # Lossless by explicit consecutive step support. All raw before/after and
 # proof rows retain their original indices and full precision.
 out=[];parts=[]
 for k in range(0,len(data['before']),36):
  b=min(k+36,len(data['before']));p=vp.with_name(vp.stem+f'-part{k//36}.npz');new=dict(before=data['before'][k:b],after=data['after'][k:b],packets=data['packets'][(data['packets'][:,0]>=k)&(data['packets'][:,0]<b)],proof=data['proof'][(data['proof'][:,0]>=k)&(data['proof'][:,0]<b)]);np.savez_compressed(p,**new);assert p.stat().st_size<800000
  with np.load(p,allow_pickle=False)as f:parts.append({key:f[key].copy()for key in f.files})
  out.append(dict(name=p.name,bytes=p.stat().st_size,sha=sha(p),start=k,end=b))
 for key,value in data.items():assert np.array_equal(np.concatenate([v[key]for v in parts]),value)
 vp.unlink()
 return dict(verticalArchive=None,verticalBytes=sum(v['bytes']for v in out),verticalSha=None,verticalArchives=out)

def run(case):
 name,group,ls,latitude,seconds,maxh=case;j0=base.find(ls);idx=int(np.argmin(abs(lat-latitude)));A,U,M=q129.initial(j0);met0=q129.metrics(A,U,M);state=[q129.pack(A,U,M)];stats=[];records=[];warms=[];samples={};fail=[];retries=0;elapsed=0.;ii=j0+1;rem=DT;cpu=time.process_time();status='pass';reason=None;initialBook=q129.books(A,U,M);partialMacros=[];ss=None;packetRows=[];vBefore=[];vAfter=[];proofRows=[]
 while elapsed<seconds-1e-7:
  if ii>=len(END):status='fail closed';reason='calendar range';break
  h=min(maxh,rem,seconds-elapsed)
  while True:
   try:B,V,Z,s,stage,events,calls=step(A,U,M,h,SOL[ii],strict=True);break
   except (ValueError,FloatingPointError) as e:
    fail.append([float(elapsed),int(ii),float(h),str(e)]);retries+=1
    if h/2<60.:status='fail closed';reason=str(e);break
    h*=.5
  if status!='pass':break
  assert events==RAW_EVENTS
  k=len(stats);records.append([elapsed,h,ii,rem]);stats.append([s[key]for key in SCALARS]+s['contacts']);warms.extend([[k,PHASES.index(v[0]),*v[1:]]for v in s['warmRows']]);
  # Actual vertical raw input/output for every band, every call, plus complete
  # proof interval decomposition. Other operator stages sampled as Q129.
  stages=dict(zip(events,stage));vBefore.append([stages['H1'],stages['C3']]);vAfter.append([stages['V1_raw'],stages['V2_raw']])
  for j,call in enumerate(calls):
   for b,i in enumerate(call):
    vals=[0. if i[key] is None else i[key] for key in FKEYS];packetRows.append([k,j,b,MODES.index(i['mode']),*vals,*i['packet']]);proofRows.extend([[k,j,b,*v]for v in i['proof']])
  if k==0 or k%32==0:samples[str(k)]=stage
  ss=stage;A,U,M=B,V,Z;elapsed+=h;rem-=h;state.append(q129.pack(A,U,M))
  if rem<=1e-7:
   other=q129.initial(ii);a=q129.metrics(A,U,M);b=q129.metrics(*other);partialMacros.append(dict(archiveIndex=int(ii),Ls=float(END[ii]),modelPressure=a['P'],q105Pressure=b['P'],modelCaps=a['caps'],q105Caps=b['caps'],modelCloudKg=a['cloudGlobalKg'],modelSurfaceEF=a['surfaceEF'][idx],archiveSurfaceEF=b['surfaceEF'][idx]));ii+=1;rem=DT
 if ss is not None:samples[str(len(stats)-1)]=ss
 st=np.array(stats).reshape(-1,len(SCALARS)+3);rec=np.array(records).reshape(-1,4);wr=np.array(warms).reshape(-1,8);path=P/f'{name}.npz';np.savez_compressed(path,states=np.array(state),stats=st,records=rec,warm=wr,**{'stage_'+k:v for k,v in samples.items()});assert path.stat().st_size<800000
 pr=np.array(packetRows).reshape(-1,4+len(FKEYS)+4);pf=np.array(proofRows).reshape(-1,6);vp=P/f'{name}-vertical.npz';data=dict(before=np.array(vBefore).reshape(-1,2,N,10),after=np.array(vAfter).reshape(-1,2,N,10),packets=pr,proof=pf);np.savez_compressed(vp,**data);verticalArchiveInfo=compact_vertical(vp,data)
 b=q129.books(A,U,M);rad=float(st[:,SCALARS.index('net')].sum())if len(st)else 0.;ledger=b-initialBook-np.array([0.,0.,rad]);met=q129.metrics(A,U,M)
 sums=('net','lw','sw','transportSGain','transportNeg','warmCount','warmSublime','phaseSGain','contactSGain','contactHeat','contactPacket','upperDm','lowerDm','upperFall','groundSnow','surfaceDm','heat');mins=('transportSmin','localPhaseSmin','contactSmin');maxs=('dC','dNC','dE','radResidual','workRes','transportRel','donorFrac','densityPre','densityPost');summ={k:float(st[:,SCALARS.index(k)].sum())for k in sums}if len(st) else {};summ.update({k:float(st[:,SCALARS.index(k)].min())for k in mins}if len(st)else {});summ.update({k:float(abs(st[:,SCALARS.index(k)]).max())for k in maxs}if len(st)else {});summ['contacts']=np.sum(st[:,-3:],axis=0).tolist()if len(st)else [0,0,0]
 val=lambda k:pr[:,4+FKEYS.index(k)];sw=W[pr[:,2].astype(int)] if len(pr) else np.array([]);mode=pr[:,3].astype(int) if len(pr) else np.array([],int)
 vs=dict(modeCounts={k:int(np.count_nonzero(mode==j))for j,k in enumerate(MODES)},proposedGross=float(sw@abs(val('proposed')))if len(pr)else 0.,acceptedGross=float(sw@abs(val('actual')))if len(pr)else 0.,blockedGross=float(sw@(abs(val('proposed'))-abs(val('actual'))))if len(pr)else 0.,weightedEntropy=float(sw@val('entropy0'))if len(pr)else 0.,minLocalEntropy=float(val('entropy0').min())if len(pr)else 0.,maxEnergyErr=float(val('energyError').max())if len(pr)else 0.,maxInterfaceError=float(val('interfaceError').max())if len(pr)else 0.,proofs=len(pf),minCertified=float(pf[:,5].min())if len(pf)else 0.)
 result=dict(name=name,group=group,LsSource=float(END[j0]),sourceIndex=j0,targetLs=ls,latitude=latitude,targetSeconds=seconds,elapsedSeconds=float(elapsed),macroBoundaryComparisons=partialMacros,maxDt=maxh,cloud=True,contacts=True,warm=True,status=status,reason=reason,steps=len(stats),retries=retries,trialFailures=fail,ledger=ledger.tolist(),initial=met0,final=met,initialSurfaceEF=met0['surfaceEF'][idx],finalSurfaceEF=met['surfaceEF'][idx],initialColumnEF=met0['columnEF'][idx],finalColumnEF=met['columnEF'][idx],summary=summ,verticalSummary=vs,CPU=time.process_time()-cpu,archive=path.name,bytes=path.stat().st_size,sha=sha(path),**verticalArchiveInfo,sampledStages=sorted(map(int,samples)),keys=list(SCALARS)+['Q105Contact','mixedHeatContact','mixedPacketContact'],stageKeys=RAW_EVENTS,verticalKeys=['step','stage','band','mode']+FKEYS+['packetC','packetNC','packetIce','packetH'],modes=MODES)
 (P/f'{name}.json').write_text(json.dumps(result,indent=2,allow_nan=False));print(name,status,'seconds',elapsed,'steps',len(stats),'tries',retries,'reason',reason,'CPU',result['CPU'],'bytes',result['bytes'],result['verticalBytes'],'P',met['P'],'cap',met['caps'],'cloud',met['cloudGlobalKg'],'density',met['density'],'bulk',vs,flush=True);return result

def main():
 p=argparse.ArgumentParser();p.add_argument('cases',nargs='*');x=p.parse_args();selected=[c for c in CASES if not x.cases or c[0]in x.cases]
 for case in selected:run(case)
if __name__=='__main__':main()
