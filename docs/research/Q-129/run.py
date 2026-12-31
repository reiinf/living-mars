"""Actual chronological seasonal windows with durable case checkpoints."""
from model import *
import argparse
SOLSEC=88775.244 # full Mars mean solar day; Q105 actual chronological half-day forcing intervals preserved
CASES=[('north270','N270',270,85,SOLSEC,1200,True,True,True),('south90','S90',90,-85,SOLSEC,1200,True,True,True),('north270fine','N270',270,85,SOLSEC,600,True,True,True),('north270dry','N270',270,85,SOLSEC,1200,False,True,True),('north270raw','N270',270,85,120,120,True,True,False),('north270short240','N270',270,85,3600,240,True,True,True),('north270short120','N270',270,85,3600,120,True,True,True),('north215','N85',215,85,7200,1200,True,True,True),('north337','Ncap',337.5,85,7200,1200,True,True,True),('south142','Scap',142.5,-85,7200,1200,True,True,True),('north270nocontact','N270',270,85,7200,1200,True,False,True)]
SCALARS=('h','net','lw','sw','dC','dNC','dE','radResidual','airMaxRadK','workRes','work','massPhi','transportRel','donorFrac','transportSmin','transportSGain','transportNeg','warmCount','warmSublime','localPhaseSmin','phaseSGain','contactSmin','contactSGain','contactHeat','contactPacket','densityPre','densityPost','upperDm','lowerDm','upperFall','groundSnow','surfaceDm','heat')
PHASES=['H1','V1','V2','H2'];RAW_EVENTS=['H1_raw','H1','V1_raw','V1','C1','P1','C2','RAD','P2','C3','V2_raw','V2','H2_raw','H2','C4']

def run(case):
 name,group,ls,latitude,seconds,maxh,cloud,contacts,warm=case;j0=base.find(ls);idx=int(np.argmin(abs(lat-latitude)));A,U,M=initial(j0);met0=metrics(A,U,M);state=[pack(A,U,M)];stats=[];records=[];warms=[];samples={};fail=[];retries=0;elapsed=0.;ii=j0+1;rem=DT;cpu=time.process_time();status='pass';reason=None;initialBook=books(A,U,M);partialMacros=[];first=True;maxInv=-1.;ss=None
 # Save exactly one Mars mean solar sol or chosen shorter observational window,
 # Q105 forcing's macro boundaries honored; remainder is not a fabricated Ls.
 while elapsed<seconds-1e-7:
  if ii>=len(END):status='fail closed';reason='calendar range';break
  h=min(maxh,rem,seconds-elapsed)
  while True:
   try:B,V,Z,s,stage,events=step(A,U,M,h,SOL[ii],cloud,contacts,strict=contacts,rad=RAD,warm=warm);break
   except (ValueError,FloatingPointError) as e:
    fail.append([float(elapsed),int(ii),float(h),str(e)]);retries+=1
    if not warm or h/2<60.:status='fail closed';reason=str(e);break
    h*=.5
  if status!='pass':break
  assert events==RAW_EVENTS
  k=len(stats);records.append([elapsed,h,ii,rem]);stats.append([s[key]for key in SCALARS]+s['contacts']);warms.extend([[k,PHASES.index(v[0]),*v[1:]]for v in s['warmRows']])
  # Replay all raw steps at first, every 32nd and final accepted; preserve
  # exact input/output+stage frames and full warm rows every accepted step.
  if k==0 or k%32==0:samples[str(k)]=stage
  ss=stage
  A,U,M=B,V,Z;elapsed+=h;rem-=h;state.append(pack(A,U,M));maxInv=max(maxInv,s['densityPost'])
  if rem<=1e-7:
   q105=initial(ii);a=metrics(A,U,M);b=metrics(*q105);partialMacros.append(dict(archiveIndex=int(ii),Ls=float(END[ii]),modelPressure=a['P'],q105Pressure=b['P'],modelCaps=a['caps'],q105Caps=b['caps'],modelCloudKg=a['cloudGlobalKg'],modelSurfaceEF=a['surfaceEF'][idx],archiveSurfaceEF=b['surfaceEF'][idx]))
   ii+=1;rem=DT
 if ss is not None:samples[str(len(stats)-1)]=ss
 st=np.array(stats).reshape(-1,len(SCALARS)+3);rec=np.array(records).reshape(-1,4);wr=np.array(warms).reshape(-1,8);path=P/f'{name}.npz';np.savez_compressed(path,states=np.array(state),stats=st,records=rec,warm=wr,**{'stage_'+k:v for k,v in samples.items()});assert path.stat().st_size<800000
 b=books(A,U,M);rad=float(st[:,SCALARS.index('net')].sum())if len(st)else 0.;ledger=b-initialBook-np.array([0.,0.,rad]);met=metrics(A,U,M);
 sums=('net','lw','sw','transportSGain','transportNeg','warmCount','warmSublime','phaseSGain','contactSGain','contactHeat','contactPacket','upperDm','lowerDm','upperFall','groundSnow','surfaceDm','heat');mins=('transportSmin','localPhaseSmin','contactSmin');maxs=('dC','dNC','dE','radResidual','workRes','transportRel','donorFrac','densityPre','densityPost');summ={k:float(st[:,SCALARS.index(k)].sum())for k in sums}if len(st) else {};summ.update({k:float(st[:,SCALARS.index(k)].min())for k in mins}if len(st)else {});summ.update({k:float(abs(st[:,SCALARS.index(k)]).max())for k in maxs}if len(st)else {});summ['contacts']=np.sum(st[:,-3:],axis=0).tolist()if len(st)else [0,0,0]
 result=dict(name=name,group=group,LsSource=float(END[j0]),sourceIndex=j0,targetLs=ls,latitude=latitude,targetSeconds=seconds,elapsedSeconds=float(elapsed),macroBoundaryComparisons=partialMacros,maxDt=maxh,cloud=cloud,contacts=contacts,warm=warm,status=status,reason=reason,steps=len(stats),retries=retries,trialFailures=fail,ledger=ledger.tolist(),initial=met0,final=met,initialSurfaceEF=met0['surfaceEF'][idx],finalSurfaceEF=met['surfaceEF'][idx],initialColumnEF=met0['columnEF'][idx],finalColumnEF=met['columnEF'][idx],summary=summ,CPU=time.process_time()-cpu,archive=path.name,bytes=path.stat().st_size,sha=sha(path),sampledStages=sorted(map(int,samples)),keys=list(SCALARS)+['Q105Contact','mixedHeatContact','mixedPacketContact'],stageKeys=RAW_EVENTS)
 (P/f'{name}.json').write_text(json.dumps(result,indent=2,allow_nan=False));print(name,status,'seconds',elapsed,'steps',len(stats),'tries',retries,'reason',reason,'CPU',result['CPU'],'bytes',result['bytes'],'P',met['P'],'cap',met['caps'],'cloud',met['cloudGlobalKg'],'density',met['density'],flush=True);return result

def main():
 p=argparse.ArgumentParser();p.add_argument('cases',nargs='*');x=p.parse_args();selected=[c for c in CASES if not x.cases or c[0]in x.cases]
 for case in selected:run(case)
if __name__=='__main__':main()
