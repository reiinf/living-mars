from model import *
import zipfile,io,time,argparse
def archive(name,ar):
 path=P/name
 with zipfile.ZipFile(path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6)as zz:
  for k,v in sorted(ar.items()):
   b=io.BytesIO();np.save(b,np.asarray(v),allow_pickle=False);zi=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));zi.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(zi,b.getvalue())
 assert path.stat().st_size<800000
 return dict(file=name,bytes=path.stat().st_size,sha256=sha(path))
def digest(q,s,td,H):return hashlib.sha256(q.tobytes()+s.tobytes()+td.tobytes()+H.tobytes()).hexdigest()
def run(label,source='fast',mode='day',factor=1.,dt=1200.,seconds=88775.,phi=.5):
 x=allocation(source,mode,factor=factor,phi=phi);m=x['m'];A=m.area;q,s,td,H=[x[k].copy()for k in('q','s','td','poreH')];B0=x['activeBook0'];P0=x['poreB0'];t=0.;toa=np.longdouble(0.);fall=ev=dep=np.longdouble(0.);maxRel=0.;maxPair=0.;maxImp=0.;qp=np.longdouble(0.);qm=np.longdouble(0.);freeze=thaw=0.;firstIce=None;firstThaw=None;zeroL=None;history=[];samples={};splits=[];failure=None;last=None
 T0,PI0,PL0,Hth0,work0,vol0,vmax0=phase_all(H,x);prevI=PI0.copy();surface0,deep0,L0=ground.surface_decode(s,p,CS,CD)
 openingLiquid=float(A@L0);openingSurfaceW=float(A@s[:,0]);W=x['poreW'];poreMass=float(np.sum(A[:,None]*W));HP0=float(np.sum(A[:,None]*H,dtype=np.longdouble))
 ar=dict(A=A,z=x['z'],xyz=m.xyz,qInitial=q,sInitial=s,tdInitial=td,HInitial=H,Cdeep=x['Cdeep'],K=x['K'],dz=x['dz'],TI=x['inertia'],lambda_=x['lam'],validMask=x['mask'],origParentQ=x['origParentQ'],bank=x['bank'],bank0=x['bank0'],outsideActive=np.asarray(x['outsideActive'],float),whole0=np.asarray(x['whole0'],float),activeBook0=np.asarray(B0,float),poreB0=np.asarray(P0,float),poreW=W,poreTag=x['poreTag'],poreFront=x['poreFront'],poreOverlap=x['poreOverlap'],poreCapacityVolume=x['poreCapacityVolume'],poreConductance=x['poreConductance'],poreLoad=x['poreLoad'],poreLoadP=x['poreLoadP'],poreOriginalMass=x['poreOriginalMass'],poreOriginalH=x['poreOriginalH'],poreOriginalTag=x['poreOriginalTag'],poreInitialT=T0,poreInitialI=PI0,poreInitialL=PL0,poreInitialVolume=vol0,poreInitialVapourCapacity=vmax0,poreRF2=x['poreRF2'])
 records=q164.forcing(seconds,dt,x['day'],x['tstart']);i=0;minTs=math.inf;maxTs=-math.inf;minP=math.inf;maxP=0.;minVoid=math.inf;maxVap=0.
 while i<len(records):
  rec=records[i];h=rec[0];before=digest(q,s,td,H)
  try:qn,sn,tdn,Hn,st,stage=step(q,s,td,H,x,rec)
  except (ValueError,RuntimeError,ArithmeticError)as err:
   assert before==digest(q,s,td,H)
   if 'overshoot'in str(err).lower() and h>75.:
    startAbs=rec[1]-.5*h;records[i:i+1]=q164.forcing(h,h/2,x['day'],startAbs);splits.append(dict(time=t,dt=h,error=str(err)));continue
   failure=dict(time=t,record=rec,error=str(err),type=type(err).__name__,inputUnchanged=True);break
  q,s,td,H=qn,sn,tdn,Hn;t+=h;i+=1
  toa+=np.longdouble(st['toa']);fall+=np.sum(A*st['settled'],dtype=np.longdouble);ev+=np.sum(A*st['evap'],dtype=np.longdouble);dep+=np.sum(A*st['dep'],dtype=np.longdouble);heat=st['poreFlux']
  qp+=np.sum(A[:,None]*np.maximum(heat,0.),dtype=np.longdouble);qm+=np.sum(A[:,None]*np.minimum(heat,0.),dtype=np.longdouble)
  PI,PL,PT=st['poreI'],st['poreL'],st['poreT'];change=PI-prevI;fr=float(np.sum(A[:,None]*np.maximum(change,0.)));th=float(np.sum(A[:,None]*np.maximum(-change,0.)));freeze+=fr;thaw+=th;prevI=PI.copy()
  if firstIce is None and np.max(PI)>1e-10:firstIce=t
  if firstThaw is None and th>1e-5:firstThaw=t
  surfaceLiquid=float(A@st['liquid']);surfaceIce=float(A@st['ice'])
  if zeroL is None and openingLiquid>1e-6 and surfaceLiquid<1e-6:zeroL=t
  B=book(q,s,H,x);res=B-B0;res[2]-=toa;rel=float(np.max(abs(res)/np.maximum(1.,abs(B0))));maxRel=max(rel,maxRel);maxPair=max(maxPair,st['maxPairResidual']);maxImp=max(maxImp,st['maxImplicitResidual'])
  if rel>3e-10 or abs(float(A@s[:,0]-openingSurfaceW-fall+ev-dep))>1e-5 or abs(float(np.sum(A[:,None]*H,dtype=np.longdouble))-HP0+qp+qm)>max(.1,1e-12*HP0):raise ArithmeticError('cumulative closed pore heat/water book')
  minTs=min(minTs,float(st['surfaceT'].min()));maxTs=max(maxTs,float(st['surfaceT'].max()));minP=min(minP,float(PT[W>0].min()));maxP=max(maxP,float(PT[W>0].max()));minVoid=min(minVoid,float(np.min((x['poreCapacityVolume']-stage['poreVolume'])[W>0])));vbound=float(np.sum(A[:,None]*st['poreVapourCapacity']));maxVap=max(maxVap,vbound)
  row=[t,h,float(st['surfaceT'].min()),float(st['surfaceT'].max()),surfaceLiquid,surfaceIce,float(PT[W>0].min()),float(PT[W>0].max()),float(np.sum(A[:,None]*PL)),float(np.sum(A[:,None]*PI)),float(np.sum(A[:,None]*st['porePressureWork'])),float(toa),float(fall),float(ev),float(dep),float(qp),float(qm),freeze,thaw,vbound,rel]
  history.append(row);n=len(history)-1;last=(n,stage)
  if n==0 or int((t-h)//10800)!=int(t//10800):samples[n]=stage
  if n%20==0:print(label,n,t,'pore ice',round(row[9],3),'pore L',round(row[8],3),'surface L',round(surfaceLiquid,3),'heat',float(qp+qm),'Erel',rel,flush=True)
 if last:samples[last[0]]=last[1]
 for n,stage in samples.items():
  for k,v in stage.items():ar[f'stage{n}_'+k]=v
 Tf,If,Lf,Htf,workf,vf,vapf=phase_all(H,x);Ts,TD,Ls=ground.surface_decode(s,p,CS,CD);B=book(q,s,H,x)
 bankres=float(B[1]+x['outsideActive'][1]+x['bank'].astype(np.longdouble).sum()-x['bank0'].astype(np.longdouble).sum())
 if abs(bankres)>.3:raise ArithmeticError('one full bank')
 ar.update(qFinal=q,sFinal=s,tdFinal=td,HFinal=H,poreFinalT=Tf,poreFinalI=If,poreFinalL=Lf,poreFinalThermalH=Htf,poreFinalWork=workf,poreFinalVolume=vf,poreFinalVapourCapacity=vapf,history=np.array(history,float).reshape((-1,21)),sampleIndex=np.array(sorted(samples)))
 meta=archive(label+'.npz',ar)
 return dict(label=label,source=source,sourceFile=x['sourceFile'],sourceSHA=x['sourceSHA'],sourceQ152SHA=x['sourceQ152SHA'],mode=mode,phi=phi,fraction=x['frac'],kHydraulic=x['kHydraulic'],Pc=x['Pc'],factor=factor,dt=dt,seconds=seconds,acceptedSeconds=t,acceptedSteps=len(history),failure=failure,substeps=splits,openingPoreWaterKg=poreMass,openingPoreHJ=HP0,openingSurfaceWaterKg=openingSurfaceW,openingSurfaceLiquidKg=openingLiquid,openingPoreTRange=[float(T0[W>0].min()),float(T0[W>0].max())],poreConductanceRange=[float(x['poreConductance'][W>0].min()),float(x['poreConductance'][W>0].max())],fixedOpeningLoadPressurePa=x['poreLoadP'].tolist(),openingPoreGasVapourCapacityDiagnosticKg=float(np.sum(A[:,None]*vmax0)),maxHypotheticalSaturatedPoreVapourKg=maxVap,minimumUnfilledPoreVolumeM3PerM2=minVoid if history else None,finalPoreLiquidKg=float(np.sum(A[:,None]*Lf)),finalPoreIceKg=float(np.sum(A[:,None]*If)),finalSurfaceLiquidKg=float(A@Ls),finalSurfaceIceKg=float(A@(s[:,0]-Ls)),finalSurfaceWaterKg=float(A@s[:,0]),firstPoreIceTimeS=firstIce,firstPoreThawTimeS=firstThaw,firstSignificantSurfaceLiquidGoneS=zeroL,grossPoreFreezeKg=freeze,grossPoreThawKg=thaw,cumulativePositivePoreToSoilHeatJ=float(qp),cumulativeNegativePoreToSoilHeatJ=float(qm),poreLoadWorkJ=float(np.sum(A[:,None]*workf)),netTOAJ=float(toa),cumulativeSurfaceEvapKg=float(ev),cumulativeSurfaceSettledKg=float(fall),cumulativeSurfaceVapourDepKg=float(dep),surfaceTRange=[minTs,maxTs]if history else None,poreTRange=[minP,maxP]if history else None,maxCumulativeRelative=maxRel,maxPairResidualJm2=maxPair,maxImplicitResidualJm2=maxImp,bankResidualKg=bankres,archive=meta)

def controls():
 x=allocation('fast','day');i,k=0,0;W=float(x['poreW'][i,k]);Ep=float(x['poreH'][i,k]);Es=float(x['s'][i,1]);F=float(x['s'][i,0]);load=float(x['poreLoad'][i]);K=float(x['poreConductance'][i,k]);row=x['s'][i:i+1].copy()
 # Conditional *opening* energy redistribution across actual existing pair,
 # not external heat or a forecast. Cool pore to just-solid triple plateau,
 # transfer delta into existing top substrate, then solve closed thaw.
 Eice=W*(HI+load);Ewarm=Es+(Ep-Eice)
 def soilT(E):
  row[0,1]=E;return float(ground.surface_decode(row,p,CS,CD)[0][0])
 lo=CS*ground.Tlo+F*ground.hs(ground.Tlo,'ice',p);hi=CS*ground.Thi+F*ground.hs(ground.Thi,'liquid',p)
 if Ewarm>hi:raise ValueError('finite existing paired heat insufficient thermal bracket')
 e,h=Ewarm,Eice;series=[];base=Es+Ep
 for n in range(10):
  e,h,Q,res=heat_pair(e,h,W,K,1200.,load,soilT,lo,hi);T,I,L,Ht,work=pore_phase(W,h,load);series.append(dict(t=1200*(n+1),soilH=e,poreH=h,soilT=soilT(e),poreT=T,poreI=I,poreL=L,Q=Q,res=res,pairResidual=e+h-base))
  if abs(e+h-base)>1e-7:raise ArithmeticError('closed thaw energy')
 if series[-1]['poreL']<=0:raise ArithmeticError('finite thaw control did not thaw')
 failures=[]
 try:allocation('fast','day',vapor=True)
 except ValueError as er:failures.append(dict(case='vent-vapor request',error=str(er)))
 else:raise ArithmeticError('unsupported vent accepted')
 # phi=.26 admits original liquid increment but not entire ice expansion;
 # deliberate all-ice volume challenge, not added water or a simulation.
 y=allocation('fast','day',phi=.26)
 try:phase_all(y['poreW']*(HI+y['poreLoad'][:,None]),y)
 except ValueError as er:failures.append(dict(case='inadequate expansion void',error=str(er)))
 else:raise ArithmeticError('unsupported ice volume')
 return dict(thaw=dict(actualPairSoilH=Es,actualPairPoreH=Ep,openingReallocatedSoilH=Ewarm,openingReallocatedPoreH=Eice,openingReallocatedSoilT=soilT(Ewarm),W=W,F=F,load=load,K=K,series=series,interpretation='energy-neutral initial alternative from same two actual finite reservoirs; not predicted thaw chronology'),failures=failures)
def main():
 cfg=[dict(label='fast_inactive',factor=0.),dict(label='fast_day'),dict(label='fast_night',mode='night'),dict(label='fast_weak',factor=.1),dict(label='slow_inactive',source='slow',factor=0.),dict(label='slow_day',source='slow'),dict(label='limited_day',source='limited_contact'),dict(label='fast_refined',dt=600.,seconds=21600.)]
 arg=argparse.ArgumentParser();arg.add_argument('--group',choices=['all','a','b','c'],default='all');opts=arg.parse_args();sel=cfg if opts.group=='all'else cfg[{'a':0,'b':1,'c':2}[opts.group]::3];rows=[]
 if opts.group in ('all','a'):(P/'controls.json').write_text(json.dumps(controls(),indent=2,allow_nan=False)+'\n')
 for c in sel:
  rows.append(run(**c));(P/f'results-{opts.group}.json').write_text(json.dumps(dict(modelSHA=sha(P/'model.py'),TESsha=sha(D/'Q-158/observations.json'),cases=rows),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
