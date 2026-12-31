"""Q132 unseeded seasonal cloud formation and causal saturation diagnostic on actual Q126.
Checkpoint the last accepted step, reject without advancing on unsupported state.
"""
from pathlib import Path
import sys, hashlib, json, time, importlib.util, subprocess, numpy as np
P=Path(__file__).resolve().parent; D=P.parent
sys.path.insert(0,str(D/'Q-114'))
import experiment as _avoid # module under script name __main__, but Q114 path first
q114=_avoid
assert Path(q114.__file__).resolve()==D/'Q-114/experiment.py'
from model import step, q101, q84, q108, OMEGA, ground, CS, CD
from batch import scoped
sha=q114.sha; write_npz=q114.write_npz

def atomic_json(path,r):
 tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n');tmp.replace(path)

def workbook(q,s,z,m,omega,p0):return q114.snap(q,s,z,m,omega,p0)

def diagnostics(now, s, q, m, I, record, residual):
 A=m.area;X=now['species'];stock=np.sum(A[:,None,None].astype(np.longdouble)*X,axis=0,dtype=np.longdouble)
 T=now['T'];u=q[:,:,1:4]/q[:,:,0,None];Ts,Td,_=ground.surface_decode(s,q114.p,CS,CD)
 W=s[:,0]; cloud=X[:,:,2]+X[:,:,3]
 wt=lambda x:float(A.astype(np.longdouble)@x.astype(np.longdouble))
 return [record[1]+.5*record[0],record[0],*residual, float(np.min(T)),float(np.max(T)),float(np.min(Ts)),float(np.max(Ts)),float(np.max(np.linalg.norm(u,axis=2))),float(np.min(X)),wt(W),float(np.count_nonzero(W>0)),float(np.count_nonzero(cloud>1e-12)),*np.asarray(stock[:,1:].ravel(),float),wt(I['fallMass']),wt(I['ice_settled']),wt(I['evaporated']),wt(I['deposited']),wt(I['ASR']-I['OLR'])]

COLUMNS=['seconds','dt','dryResidual','waterResidual','rotatingEnergyResidual','axialResidual','inertialResidual','TMinK','TMaxK','TsMinK','TsMaxK','windMax','minimumSpecies','groundWaterKg','wetGroundCells','cloudLayerCells','lowerVapourKg','lowerIceKg','lowerLiquidKg','upperVapourKg','upperIceKg','upperLiquidKg','fallKg','settledKg','evaporationKg','depositionKg','TOAJ']
RATE_KEYS={'fallRate','fallV','fallKn','fallRe','settleRate','settleV','settleKn','settleRe','spectralPressure','mixConductance','mixRelax','mixGeometry','groundActive','cloudTau','cloudActive'}
FACE_KEYS={'h_F','h_FE','h_Fspecies','h_FJP','h_FJA','h_St','h_Si'}

def split_record(record,day):
 h,tm,*_=record;t=tm-h/2;js="import {orbit,OB,DAY} from "+json.dumps((D/"Q-11/energy/thermal.mjs").as_uri())+";const [t,h,day]=process.argv.slice(1).map(Number);let r=[];for(let u of [t,t+h/2]){let d=h/2,tm=u+d/2,o=orbit(day+tm/DAY);r.push([d,tm,o.ls,o.swNormal,OB]);}console.log(JSON.stringify(r));"
 return json.loads(subprocess.check_output(["node","--input-type=module","-e",js,str(t),str(h),str(day)]))

def forcing_at(seconds,dt,day,tstart):
 if tstart==0:return q101.q83.forcing(seconds,dt,day)
 # Actual Q11 orbit formula at an absolute midpoint; do not reset solar
 # rotation or accumulate an approximated day offset on the continuation.
 js="import {orbit,OB,DAY} from "+json.dumps((D/"Q-11/energy/thermal.mjs").as_uri())+";const [sec,dt,d,t0]=process.argv.slice(1).map(Number);let r=[];for(let t=0;t<sec;){let h=Math.min(dt,sec-t),tm=t0+t+h/2,o=orbit(d+tm/DAY);r.push([h,tm,o.ls,o.swNormal,OB]);t+=h;}console.log(JSON.stringify(r));"
 return json.loads(subprocess.check_output(["node","--input-type=module","-e",js,str(seconds),str(dt),str(day),str(tstart)]))

def run(name,scenario,seconds,dt,*,seed=None,K=1000.,r=3e-6,k=3e-7,eps=.003,velocity=True,radiation=True,fall=True,settle=True,horizontal=True,omega=OMEGA,checkpoint=False,clouds=True,fast=True,adaptive=False,day=300.,batched=True,require_unseeded=True,start_state=None,tstart=0.):
 q,s,z,m,p0,bank,support,ids=q114.init(scenario,eps,velocity,seed,omega,0.,0.)
 if require_unseeded and start_state is None:assert np.count_nonzero(q[:,:,5:])==0 and np.array_equal(s[:,0],bank)
 if start_state is not None:q,s=(x.copy() for x in start_state)
 with scoped(p0,clouds=clouds,fast=fast,batched=batched):
  A=m.area
  initial=workbook(q,s,z,m,omega,p0);before=initial;B0=np.sum(A[:,None].astype(np.longdouble)*initial['book'],axis=0,dtype=np.longdouble)
  denom=np.array([max(1.,abs(B0[0])),max(1.,abs(B0[1])),max(1.,abs(B0[2])),max(1.,abs(B0[0])*m.radius*400.)],np.longdouble)
  records=forcing_at(seconds,dt,day,tstart)
  I={};stages={};stats=[];digest=[];maxr=np.zeros(5);maxLocal=np.zeros(4);maxHorizontal=np.zeros(6);maxDonor=np.zeros(5);timeStep=0.;failure=None;prange=[np.inf,-np.inf];maxTau=0.;cloudHeatSteps=0;maxCloudCells=0;retries=[];firstIce=None;firstMeaningful=None;diag=[];peakRH=[None,None]
  selected={0,len(records)-1};sampled_at={tstart,tstart+10800.,tstart+21600.,tstart+43200.,tstart+64800.}
  def sample(stageidx,rec,n,led,d):return dict(index=stageidx,record=rec,qlocal=d['qlocal'],**{'pre_'+key:v for key,v in before.items()},**{'post_'+key:v for key,v in n.items()},**led)
  def cumulative(now):return dict(**{'initial_'+key:v for key,v in initial.items()},**{'final_'+key:v for key,v in now.items()},**{'I_'+key:np.asarray(v,float) for key,v in I.items()},area=A,xyz=m.xyz,z=z,bank=bank,support=support,ids=ids,stats=np.array(stats),saturationStats=np.array(diag))
  def checkpoint_save(now,t):
   # This is only a local interrupted-run checkpoint. Final artifacts below are deterministic.
   if checkpoint:
    data=cumulative(now);tmp=P/(name+'.working.npz');old=P/(name+'.checkpoint.npz');write_npz(tmp,data);tmp.replace(old)
    atomic_json(P/(name+'.checkpoint.json'),{'acceptedSteps':len(stats),'seconds':t,'archiveSha256':sha(old),'maxGlobalResidual':maxr.tolist(),'stageDigests':digest})
  cursor=0
  while cursor<len(records):
   j=len(stats);rec=records[cursor]
   before=workbook(q,s,z,m,omega,p0);h=rec[0];prevQ=q.copy();prevS=s.copy();start=time.perf_counter()
   try:
    q1,s1,led,d=step(q,s,z,m,rec,omega,K=K,r=r,k=k,radiation=radiation,fall=fall,settle=settle,horizontal=horizontal,p0=p0)
   except (ValueError,RuntimeError,ArithmeticError) as e:
    timeStep+=time.perf_counter()-start;assert np.array_equal(prevQ,q) and np.array_equal(prevS,s)
    failure={'attemptedStep':j,'record':rec,'exceptionType':type(e).__name__,'message':str(e),'inputUnchanged':True}
    if adaptive and str(e)=='acoustic/Coriolis bound' and h>25:
     halves=split_record(rec,day);retries.append(dict(**failure,retrySteps=[x[0] for x in halves]));records[cursor:cursor+1]=halves;failure=None;continue
    break
   timeStep+=time.perf_counter()-start;q,s=q1,s1;now=workbook(q,s,z,m,omega,p0)
   if 'cloudTau' in led:
    maxTau=max(maxTau,float(np.max(led['cloudTau'].sum(axis=1))));cloudHeatSteps+=int(np.any(led['cloudActive']));maxCloudCells=max(maxCloudCells,int(np.count_nonzero(led['cloudActive'])))
   for key,val in led.items():
    if key in RATE_KEYS or key.endswith(('_error','_product')):continue
    v=np.asarray(val,np.longdouble)
    if key in FACE_KEYS:v=v*h
    I[key]=I.get(key,0)+v
   B=np.sum(A[:,None].astype(np.longdouble)*now['book'],axis=0,dtype=np.longdouble);dB=B-B0;toa=A.astype(np.longdouble)@(I['ASR']-I['OLR']);terrain=I['h_St'].sum(dtype=np.longdouble);dB[2]-=toa;dB[3]-=terrain
   err=np.asarray(abs(dB)/denom,float);inertial=float(abs(dB[2]+omega*dB[3])/max(1.,abs(B0[2]+omega*B0[3])));errs=np.r_[err,inertial];maxr=np.maximum(maxr,errs);assert max(maxr)<2e-11
   maxLocal=np.maximum(maxLocal,d['localResidual']);maxHorizontal=np.maximum(maxHorizontal,d['horizontalResidual']);maxDonor=np.maximum(maxDonor,d['maxDonor']);prange=[min(prange[0],float(np.min(led['spectralPressure']))),max(prange[1],float(np.max(led['spectralPressure'])))]
   stats.append(diagnostics(now,s,q,m,I,rec,errs));t=stats[-1][0]
   _,geo=q108.geometry(q,z,p0);V=q[:,:,6];Ddry=q[:,:,0]-q[:,:,5];Pgas=np.column_stack((geo['Pb'],geo['Pi']));pp=Pgas*p0.Rv*V/(p0.R*Ddry+p0.Rv*V);T=geo['T'];es=np.empty_like(T)
   for kind,mask in [('ice',T<=q114.th.TM),('liquid',T>q114.th.TM)]:
    if np.any(mask):es[mask]=q114.th.psat(T[mask],kind)
   RH=pp/es;Ice=now['species'][:,:,2];areaMass=lambda x:float(A.astype(np.longdouble)@x.astype(np.longdouble));row=[t]
   for l in range(2):
    jj=int(np.argmax(RH[:,l]));row.extend((float(RH[jj,l]),jj,float(T[jj,l]),float(pp[jj,l]),float(es[jj,l]),float(q[jj,l,5]),float(Ice[jj,l]),float(areaMass(Ice[:,l]))))
    if peakRH[l] is None or RH[jj,l]>peakRH[l]['RH']:peakRH[l]=dict(time=t,step=j,cell=jj,layer=l,RH=float(RH[jj,l]),temperatureK=float(T[jj,l]),partialPa=float(pp[jj,l]),saturationPa=float(es[jj,l]),totalWaterKgM2=float(q[jj,l,5]),vapourKgM2=float(V[jj,l]),iceKgM2=float(Ice[jj,l]))
   row.extend((areaMass(I['mixPacket'][:,5]),areaMass(I['h_phase_delta'][:,0,2]),areaMass(I['h_phase_delta'][:,1,2]),float(np.max(Ice))));diag.append(row)
   # Stage-by-stage causal attribution; no initial ice or prescribed ice creation.
   def born():
    qx=before['q'].copy();oldI=q108.constituent(qx)[:,:,2];path=[]
    for key in ('mix','fall','rad','ground'):
     qx=qx+led[key+'_dq'];cur=q108.constituent(qx)[:,:,2];change=cur-oldI;path.append(dict(operator=key,globalIceBeforeKg=[areaMass(oldI[:,l]) for l in range(2)],globalIceAfterKg=[areaMass(cur[:,l]) for l in range(2)],peakIncreaseKgM2=float(change.max()),peakDecreaseKgM2=float(change.min())));oldI=cur
    path.append(dict(operator='horizontal',globalIceBeforeKg=[areaMass(oldI[:,l]) for l in range(2)],globalIceAfterKg=[areaMass(Ice[:,l])for l in range(2)],globalPhaseOnlyIceKg=[areaMass(led['h_phase_delta'][:,l,2])for l in range(2)]));ix=np.unravel_index(Ice.argmax(),Ice.shape)
    return dict(step=j,time=t,cell=int(ix[0]),layer=int(ix[1]),iceKgM2=float(Ice[ix]),temperatureK=float(T[ix]),RH=float(RH[ix]),path=path)
   if firstIce is None and np.max(Ice)>0:firstIce=born();stages[j]=sample(j,rec,now,led,d)
   if firstMeaningful is None and np.max(Ice)>1e-9:firstMeaningful=born();stages[j]=sample(j,rec,now,led,d)
   # Complete q/s digest for each accepted stage; exact original prefix check later.
   digest.append(hashlib.sha256(np.asarray(q,dtype='<f8').tobytes()+np.asarray(s,dtype='<f8').tobytes()).hexdigest())
   if j in selected or t-h in sampled_at or t-tstart in (10800.,21600.,43200.,64800.):stages[j]=sample(j,rec,now,led,d)
   last=sample(j,rec,now,led,d);cursor+=1
   if (t-tstart)%1800==0 or t-tstart in (21600.,43200.,64800.) or j==len(records)-1:
    checkpoint_save(now,t); print(name,'t',t,'Erel',maxr[2], 'cloud',stats[-1][15], 'groundwater',stats[-1][13],flush=True)
  if not stats:raise RuntimeError(('no accepted step',failure))
  stages[int(last['index'])]=last
  final=workbook(q,s,z,m,omega,p0);t=stats[-1][0]
  # Limit sampled packs; first/1200/3600/7200/last accepted start+end. Remove duplicates.
  take=sorted(stages);take=[take[0],*([idx for idx in take[1:-1] if stats[idx][0]-tstart in (10800.,21600.,43200.,64800.)]),take[-1]];take.extend([x['step']for x in (firstIce,firstMeaningful) if x is not None]);take=sorted(set(take))
  weighted=lambda x:np.asarray(np.tensordot(A.astype(np.longdouble),x,axes=(0,0)),float).tolist()
  B=np.sum(A[:,None].astype(np.longdouble)*final['book'],axis=0,dtype=np.longdouble)
  out=dict(name=name,scenario=scenario,day=day,batched=batched,requireUnseeded=require_unseeded,startSeconds=tstart,firstIce=firstIce,firstMeaningfulIce=firstMeaningful,peakRH=peakRH,saturationColumns=['seconds','RHlower','cellLower','Tlower','pVlower','psatLower','Wlower','Ilower','globalIceLower','RHupper','cellUpper','Tupper','pVupper','psatUpper','Wupper','Iupper','globalIceUpper','cumulativeMixWUp','cumulativeHorizontalPhaseILower','cumulativeHorizontalPhaseIUpper','peakIceKgM2'],clouds=clouds,fast=fast,adaptive=adaptive,retries=retries,maxTauSW=maxTau,cloudHeatSteps=cloudHeatSteps,maxCloudCells=maxCloudCells,seconds=t,requestedSeconds=tstart+seconds,dt=dt,omega=omega,steps=len(stats),status='complete' if failure is None else 'rejected',failure=failure,config=dict(scenario=scenario,eps=eps,velocity=velocity,seed=seed,K=K,r=r,k=k,radiation=radiation,fall=fall,settle=settle,horizontal=horizontal),cells=m.n,bankKg=float(A@bank),initialSpeciesKg=weighted(initial['species']),finalSpeciesKg=weighted(final['species']),initialSurfaceWaterKg=float(A@initial['s'][:,0]),finalSurfaceWaterKg=float(A@final['s'][:,0]),maxGlobalResidual=dict(zip(('dry','water','rotatingEnergy','axial','inertial'),maxr.tolist())),maxLocalResidual=maxLocal.tolist(),maxHorizontalResidual=maxHorizontal.tolist(),maxDonor=maxDonor.tolist(),opacityMidpointMbar=prange,stepWallSeconds=timeStep,flows={key:weighted(v) for key,v in I.items() if v.shape[0]==m.n and not key.endswith(('_dq','_dE','_dJ')) and key!='h_phase_delta'},angularTerrain=float(I['h_St'].sum(dtype=np.longdouble)),globalInitialBook=np.asarray(B0,float).tolist(),globalFinalBook=np.asarray(B,float).tolist(),finalWindRms=np.sqrt(A@np.sum((q[:,:,1:4]/q[:,:,0,None])**2,axis=2)/sum(A)).tolist(),statColumns=COLUMNS,finalStats=dict(zip(COLUMNS,stats[-1])),acceptedDigests=digest,sampledSteps=take)
  return out,cumulative(final),[stages[i] for i in take]

def archive_case(name,result,fields,stages):
 a=[write_npz(P/(name+'-cumulative.npz'),fields)]
 for j,st in enumerate(stages):a.append(write_npz(P/(name+f'-stage{j}.npz'),st))
 return a

def main():
 import argparse
 pa=argparse.ArgumentParser();pa.add_argument('case',choices=['peri','aphe','held','pericold','aphecold','peri2','aphe2','held2','pericold2','aphecold2']);args=pa.parse_args();name=args.case
 cfg={'peri':('cold_unseeded',0.,88775.),'aphe':('cold_unseeded',343.49,88775.),'held':('cold_surface',171.745,88775.),'pericold':('cold_surface',0.,88775.),'aphecold':('cold_surface',343.49,88775.),'held2':('cold_surface',171.745,88775.),'pericold2':('cold_surface',0.,88775.),'aphecold2':('cold_surface',343.49,88775.),'peri2':('cold_unseeded',0.,88775.),'aphe2':('cold_unseeded',343.49,88775.)}
 scenario,day,seconds=cfg[name];start=None;tstart=0.
 if name.endswith('2'):
  base=name[:-1];row=json.loads((P/(base+'.json')).read_text())['case'];assert row['status']=='complete' and row['seconds']==88775.;f=np.load(P/(base+'-cumulative.npz'));start=(f['final_q'],f['final_s']);tstart=88775.
 result,fields,stages=run(name,scenario,seconds,200.,day=day,seed=(0.,0.),checkpoint=True,adaptive=True,start_state=start,tstart=tstart)
 pack=archive_case(name,result,fields,stages);atomic_json(P/(name+'.json'),dict(case=result,archive=pack))
 for suffix in ('.checkpoint.npz','.checkpoint.json'):(P/(name+suffix)).unlink(missing_ok=True)
 print('FINISHED',name,result['status'],result['seconds'],result['failure'],'firstIce',result['firstIce'],'RH',result['peakRH'],flush=True)
if __name__=='__main__':main()
