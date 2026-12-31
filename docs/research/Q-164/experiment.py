from model import *
import zipfile,io,time,argparse
def archive(name,ar):
 path=P/name
 with zipfile.ZipFile(path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6)as zz:
  for k,v in sorted(ar.items()):
   b=io.BytesIO();np.save(b,np.asarray(v),allow_pickle=False);zi=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));zi.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(zi,b.getvalue())
 assert path.stat().st_size<800000
 return dict(file=name,bytes=path.stat().st_size,sha256=sha(path))
def digest(q,s,td):return hashlib.sha256(q.tobytes()+s.tobytes()+td.tobytes()).hexdigest()
def run(label,source='warm_mobile',mode='day',cv=1.008e6,nDeep=5,seconds=88775.,dt=1200.,radiation=True):
 x=opening(source,mode,cv,nDeep);m=x['m'];A=m.area;q,s,td=x['q'].copy(),x['s'].copy(),x['td'].copy();B0=x['local0'];toa=np.longdouble(0.);fall=ev=dep=np.longdouble(0.);series=[];samples={};maxRel=0.;maxTherm=0.;t=0.;failure=None;split=[];minTs=math.inf;maxTs=-math.inf;peakL=-1.;firstFreeze=None;firstMelt=None;zeroL=None
 ar=dict(A=A,z=x['z'],xyz=m.xyz,qInitial=q,sInitial=s,tdInitial=td,Cdeep=x['Cdeep'],K=x['K'],dz=x['dz'],TI=x['inertia'],lambda_=x['lam'],Cv=np.array(cv),validMask=x['mask'],origParentQ=x['origParentQ'],origParentZ=np.array(x['origParentZ']),origParentXYZ=x['origParentXYZ'],bank=x['bank'],bank0=x['bank0'],outside=np.asarray(x['outside'],float),whole0=np.asarray(x['whole0'],float),local0=np.asarray(B0,float))
 records=forcing(seconds,dt,x['day'],x['tstart']);i=0;last=None;elapsed=0.;profileT=[];profileTd=[];profileTime=[];profileL=[];profileI=[];ts0,td0,l0=ground.surface_decode(s,p,CS,CD)
 def profile(tt,Ts,L):
  profileTime.append(tt);profileT.append(Ts.copy());profileTd.append(td.copy());profileL.append(L.copy());profileI.append(s[:,0]-L)
 profile(0.,ts0,l0);initialLiquid=float(A@l0);initialW=float(A@s[:,0]);initialIce=initialW-initialLiquid
 while i<len(records):
  rec=records[i];h=rec[0];beforeDigest=digest(q,s,td);start=time.perf_counter()
  try:qn,sn,tdn,st,stage=step(q,s,td,x,rec,radiation)
  except (ValueError,RuntimeError,ArithmeticError)as err:
   assert beforeDigest==digest(q,s,td)
   if 'overshoot' in str(err).lower()and h>75.:
    startAbs=rec[1]-.5*h;halves=forcing(h,h/2,x['day'],startAbs);records[i:i+1]=halves;split.append(dict(time=t,dt=h,error=str(err)));continue
   failure=dict(time=t,record=rec,error=str(err),type=type(err).__name__,inputUnchanged=True);break
  q,s,td=qn,sn,tdn;t+=h;i+=1;toa+=np.longdouble(st['toa']);fall+=np.sum(A*st['settled'],dtype=np.longdouble);ev+=np.sum(A*st['evap'],dtype=np.longdouble);dep+=np.sum(A*st['dep'],dtype=np.longdouble)
  bb=book_local(q,s,x['z'],m);delta=bb-B0;delta[2]-=toa
  rel=float(np.max(abs(delta)/np.maximum(1.,abs(B0))));maxRel=max(rel,maxRel);maxTherm=max(maxTherm,st['maxCellThermalResidual']);Ts=st['surfaceT'];L=st['liquid'];I=st['ice'];minTs=min(minTs,float(Ts.min()));maxTs=max(maxTs,float(Ts.max()));liquid=float(A@L);ice=float(A@I);peakL=max(peakL,liquid)
  if firstFreeze is None and np.max(I)>1e-10 and ice>initialIce+1e-5:firstFreeze=t
  if firstMelt is None and initialLiquid==0 and liquid>1e-5:firstMelt=t
  if zeroL is None and initialLiquid>0 and liquid<1e-6:zeroL=t
  if rel>3e-10 or abs(float(A@s[:,0]-initialW-fall+ev-dep))>1e-5:raise ArithmeticError('cumulative local phase/TOA book')
  # all accepted step compact scalar history; exact q/s/profile hashes
  row=[t,h,float(Ts.min()),float(Ts.max()),float(A@Ts/A.sum()),liquid,ice,float(A@st['airV']),float(A@st['airIce']),float(toa),float(fall),float(ev),float(dep),float(A@st['flux'][:,0]),rel]
  series.append(row)
  n=len(series)-1;last=(n,stage)
  if n==0 or (len(series)>1 and int((t-h)//10800)!=int(t//10800)):
   samples[n]=stage;profile(t,Ts,L)
  if n%20==0:print(label,n,t,'Ts',round(float(Ts.min()),3),round(float(Ts.max()),3),'L',round(liquid,3),'Erel',rel,flush=True)
 if last:
  samples[last[0]]=last[1]
  Ts,TD,L=ground.surface_decode(s,p,CS,CD)
  if profileTime[-1]!=t:profile(t,Ts,L)
 else:Ts,TD,L=ground.surface_decode(s,p,CS,CD)
 for n,data in samples.items():
  for k,v in data.items():ar[f'stage{n}_'+k]=v
 ar.update(history=np.array(series,float).reshape((-1,15)),sampleIndex=np.array(sorted(samples)),profileTime=np.array(profileTime),profileSurfaceT=np.array(profileT),profileDeepT=np.array(profileTd),profileLiquid=np.array(profileL),profileIce=np.array(profileI),qFinal=q,sFinal=s,tdFinal=td)
 B=book_local(q,s,x['z'],m);bankres=B[1]+x['outside'][1]+x['bank'].astype(np.longdouble).sum()-x['bank0'].astype(np.longdouble).sum()
 if abs(bankres)>.3:raise ArithmeticError('whole one-bank final mass')
 meta=archive(label+'.npz',ar)
 return dict(label=label,source=source,sourceSHA=x['sourceSHA'],site=x['site'],parent=x['parent'],case=x['case'],mode=mode,Cv=cv,deepLayers=len(x['Cdeep']),declaredLayerThicknessM=x['dz'].tolist(),lambdaRange=[float(x['lam'].min()),float(x['lam'].max())],admittanceIrange=[float(x['inertia'].min()),float(x['inertia'].max())],Krange=[float(x['K'].min()),float(x['K'].max())],startAbsoluteSeconds=x['tstart'],orbitDay=x['day'],radiation=radiation,dtRequested=dt,requestedSeconds=seconds,acceptedSeconds=t,acceptedSteps=len(series),failure=failure,substeps=split,openingFineWaterKg=initialW,openingFineLiquidKg=initialLiquid,openingFineIceKg=initialIce,openingLocalAtmosphereWaterKg=x['openingLocalAtmosphereWater'],openingInactiveWaterKg=x['inactive'],openingSurfaceTRange=[float(ts0.min()),float(ts0.max())],openingDeepT=x['openingDeepT'],openingGaugeRemapGroundJ=x['openingRemapGroundE'],outsideBook=np.asarray(x['outside'],float).tolist(),closingBankResidualKg=float(bankres),netTOAJ=float(toa),cumulativeIceSettledKg=float(fall),cumulativeEvapKg=float(ev),cumulativeVapourDepKg=float(dep),finalFineWaterKg=float(A@s[:,0]),finalFineLiquidKg=float(A@L),finalFineIceKg=float(A@(s[:,0]-L)),finalAirWaterKg=float(np.sum(A[:,None]*q[:,:,5])),peakFineLiquidKg=peakL,firstNetIceGainTimeS=firstFreeze,firstLiquidAfterInitiallyDryS=firstMelt,firstLiquidGoneTimeS=zeroL,surfaceTminK=minTs if series else None,surfaceTmaxK=maxTs if series else None,finalSurfaceTRange=[float(Ts.min()),float(Ts.max())],finalDeepTRange=[float(td.min()),float(td.max())],maxCumulativeRelative=maxRel,maxThermalCellResidualJm2=maxTherm,archive=meta)
def main():
 cfgs=[dict(label='warm_legacy',mode='legacy'),dict(label='warm_day'),dict(label='warm_night',mode='night'),dict(label='cold_legacy',source='cold_actual',mode='legacy'),dict(label='cold_day',source='cold_actual'),dict(label='valles_legacy',source='valles_heldout',mode='legacy'),dict(label='valles_day',source='valles_heldout'),dict(label='pore_retained_legacy',source='fast_retained',mode='legacy'),dict(label='pore_retained_day',source='fast_retained'),dict(label='warm_day_refined',dt=600.,seconds=21600.),dict(label='warm_day_cvlow',cv=655050.,seconds=21600.)]
 arg=argparse.ArgumentParser();arg.add_argument('--group',choices=['all','a','b','c'],default='all');opts=arg.parse_args();selected=cfgs if opts.group=='all'else cfgs[{'a':0,'b':1,'c':2}[opts.group]::3];rows=[]
 try:opening('valles_heldout','night')
 except ValueError as err:maskrefusal=str(err)
 else:raise ArithmeticError('missing data filled')
 for cfg in selected:
  rows.append(run(**cfg));f=P/f'results-{opts.group}.json';f.write_text(json.dumps(dict(modelSHA=sha(P/'model.py'),TESsha=sha(D/'Q-158/observations.json'),maskRefusal=maskrefusal,cases=rows),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
