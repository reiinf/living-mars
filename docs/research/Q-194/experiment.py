from model import *
import argparse
SOL=88775.
def run(label,parent,shallow=False,seconds=5*SOL,dt=3600.,micro=60.,path_deep=False):
 x,Q,S,TD,y,T,src,meta=opening(parent,shallow or path_deep);
 if path_deep:
  src['index']=len(x['Cdeep'])-1; dz=np.load(D/'Q-170'/f"{x['source']}.npz")['dz'];src['depthCenter']=float(dz[:-1].sum()+.5*dz[-1]);meta['shallow']=False;meta['pathControl']=True
 B0=q.total(Q,S,y,T,src,x);opening0=dict(Q=Q.copy(),S=S.copy(),TD=TD.copy(),y=y.copy(),T=T.copy(),cap=src['cap'],A=x['m'].area,xyz=x['m'].xyz,z=x['z'],Cdeep=x['Cdeep'],K=x['K']);hist=[];states=[];recs=[];t=0.;toa=np.longdouble(0.);net=np.longdouble(0.);failure=None;split=[];records=q164.forcing(seconds,dt,x['day'],x['tstart']);i=0
 while i<len(records):
  rec=records[i];h=rec[0];prev=[Q.copy(),S.copy(),TD.copy(),y.copy(),T.copy()]
  try:qn,sn,td,yn,tn,st=step(Q,S,TD,y,T,src,x,rec,min(micro,h))
  except (ValueError,RuntimeError,ArithmeticError)as e:
   assert all(np.array_equal(a,b)for a,b in zip(prev,[Q,S,TD,y,T]))
   if 'overshoot' in str(e).lower() and h>225.:
    start=rec[1]-.5*h;records[i:i+1]=q164.forcing(h,h/2,x['day'],start);split.append([t,h,str(e)]);continue
   failure=dict(t=t,error=str(e),inputUnchanged=True);break
  Q,S,TD,y,T=qn,sn,td,yn,tn;t+=h;i+=1;toa+=np.longdouble(st['toa']);F=st['sourceFlux'];deliv=F[0]if len(F)else 0.;net+=np.longdouble(deliv);ph=st['phase'];ar=st['stage'];b=q.total(Q,S,y,T,src,x);res=b-B0;res[2]-=toa
  if np.max(abs(res)/np.maximum(1.,abs(B0)))>2e-10:raise ArithmeticError('long continuation budget')
  # Actual stage transfers, signed sensible/air radiation/ground mass enthalpy,
  # native source-specific difference only through matched counterfactual.
  sen=float(ar['rad_sensible'][0]);airHeat=float(ar['rad_layer'][0].sum());groundMassE=-float(ar['ground_condensate_energy'][0]+ar['ground_vapour_energy'][0]);geo=q182.atm.geometry(Q,x['z'],p)[1]
  history=np.r_[t,h,st['toa'],deliv,float(net),st['sourcePairResidual'],st['soilT'],st['soilL'],ph,TD[0],Q[:,:,5].sum(),S[0,0],geo['T'][0],sen,airHeat,groundMassE,st['groundFall'],st['groundEvap'],st['groundDep'],np.asarray(res,float)]
  hist.append(history);recs.append(rec);states.append(dict(Q=Q.copy(),S=S.copy(),TD=TD.copy(),y=y.copy(),T=T.copy(),F=F.copy(),preS=st['sourcePreS'],preTd=st['sourcePreTd'],qPre=st['preQ'],sPre=st['preS'],pore=ph.copy(),radLayer=ar['rad_layer'],radSens=ar['rad_sensible'],radASR=ar['rad_ASR'],radOLR=ar['rad_OLR'],radGroundMass=np.array([ar['ground_condensate_energy'][0],ar['ground_vapour_energy'][0]])))
  if len(hist)%25==0:print(label,t/SOL,'sols',float(net),st['soilT'],TD[0],flush=True)
 archive=dict(**opening0,history=np.array(hist).reshape(-1,34),records=np.array(recs).reshape(-1,5))
 for k in ('Q','S','TD','y','T','F','preS','preTd','qPre','sPre','pore','radLayer','radSens','radASR','radOLR','radGroundMass'):archive['steps_'+k]=np.array([a[k]for a in states])
 np.savez_compressed(P/(label+'.npz'),**archive);fp=P/(label+'.npz');ph=q182.phase(y,x['V']);b=q.total(Q,S,y,T,src,x);res=b-B0;res[2]-=toa;A=float(x['m'].area[0]);H=np.array(hist)
 vals=lambda v:float(v)
 return dict(label=label,**meta,sourceArchive=x['source'],sourceSHA=x['archiveSHA'],cell=x['cell'],source={k:(v.tolist()if isinstance(v,np.ndarray)else v)for k,v in src.items()},initialSourceJ=float(opening0['T']@src['cap'])*A,initialRemainingRelativeJ=float((opening0['T']-src['Tref'])@src['cap'])*A,finalRemainingRelativeJ=float((T-src['Tref'])@src['cap'])*A,epochStart=x['tstart'],dt=dt,micro=micro,requestedSeconds=seconds,acceptedSeconds=t,nSteps=len(hist),failure=failure,splits=split,sourceNetJ=float(net)*A,sourceNetJm2=float(net),sourceGrossOutJm2=float(np.maximum(H[:,3],0.).sum())if hist else 0.,sourceGrossInJm2=float(-np.minimum(H[:,3],0.).sum())if hist else 0.,maxGroundT=float(H[:,6].max())if hist else None,maxDeepT=float(H[:,15:20].max())if hist else None,maxPoreL=float(H[:,11].max())if hist else None,maxSurfaceL=float(H[:,7].max())if hist else None,finalSurfaceT=float(g.surface_decode(S,p,q182.CS,q182.CD)[0][0]),finalPoreT=float(ph[0]),finalPoreI=float(ph[2]),finalPoreL=float(ph[3]),finalAirW=float(Q[:,:,5].sum()),finalSurfaceW=float(S[0,0]),netSensibleJm2=float(H[:,24].sum())if hist else 0.,netAtmosphericRadJm2=float(H[:,25].sum())if hist else 0.,netGroundMassEnergyToAirJm2=float(H[:,26].sum())if hist else 0.,netTOAJm2=float(toa),cumulativeResidual=np.asarray(res,float).tolist(),diffusionEstimate=estimate(src),archiveSHA=sha(fp))
def main():
 cfg=[
 ('none','none'),
 ('small','small'),
 ('high','large_hot'),
 ('shallow_small','small',True,6*SOL),
 ('high_refined','large_hot',False,43200.,1200.,10.),
 ('deep_path','small',False,6*SOL,3600.,60.,True),
 ]
 ap=argparse.ArgumentParser();ap.add_argument('--group',choices=['a','b','c','d','all'],default='all');opts=ap.parse_args();sel=cfg if opts.group=='all'else [cfg[i] for i in {'a':[0,3],'b':[1,4],'c':[2],'d':[5]}[opts.group]];rows=[]
 for c in sel:
  r=run(*c);rows.append(r);print(r['label'],r['acceptedSeconds'],r['failure'],r['sourceNetJ'],flush=True)
  (P/f'results-{opts.group}.json').write_text(json.dumps(dict(modelSHA=sha(P/'model.py'),cases=rows),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
