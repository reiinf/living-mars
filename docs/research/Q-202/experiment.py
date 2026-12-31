from model import *
import argparse
def run(label,parent,mode,seconds=5*SOL,dt=3600.,micro=60.):
 x,Q,S,TD,y,T,src,meta=opening(parent)
 B0=q.total(Q,S,y,T,src,x);o=dict(Q=Q.copy(),S=S.copy(),TD=TD.copy(),y=y.copy(),T=T.copy(),cap=src['cap'],A=x['m'].area,xyz=x['m'].xyz,z=x['z'],Cdeep=x['Cdeep'],K=x['K']);hist=[];states=[];recs=[];t=0.;toa=np.longdouble(0.);net=np.longdouble(0.);failure=None;splits=[];records=q164.forcing(seconds,dt,x['day'],x['tstart']);i=0
 while i<len(records):
  rec=records[i];hh=rec[0];prev=[Q.copy(),S.copy(),TD.copy(),y.copy(),T.copy()]
  try:
   if mode=='strict':qn,sn,td,yn,tn,st=q194.step(Q,S,TD,y,T,src,x,rec,min(micro,hh))
   else:qn,sn,td,yn,tn,st=step(Q,S,TD,y,T,src,x,rec,mode,min(micro,hh))
  except (ValueError,RuntimeError,ArithmeticError)as e:
   assert all(np.array_equal(a,b)for a,b in zip(prev,[Q,S,TD,y,T]))
   if 'overshoot' in str(e).lower() and hh>225.:
    start=rec[1]-.5*hh;records[i:i+1]=q164.forcing(hh,hh/2,x['day'],start);splits.append([t,hh,str(e)]);continue
   failure=dict(t=t,error=str(e),inputUnchanged=True,trialRecord=rec);break
  Q,S,TD,y,T=qn,sn,td,yn,tn;t+=hh;i+=1;toa+=np.longdouble(st['toa']);F=st['sourceFlux'];deliv=F[0]if len(F)else 0.;net+=np.longdouble(deliv);ph=st['phase'];ar=st['stage'];b=q.total(Q,S,y,T,src,x);res=b-B0;res[2]-=toa
  if np.max(abs(res)/np.maximum(1.,abs(B0)))>2e-10:raise ArithmeticError('long continuation budget')
  sen=float(ar['rad_sensible'][0]);airHeat=float(ar['rad_layer'][0].sum());groundMassE=-float(ar['ground_condensate_energy'][0]+ar['ground_vapour_energy'][0]);geo=q182.atm.geometry(Q,x['z'],p)[1]
  history=np.r_[t,hh,st['toa'],deliv,float(net),st['sourcePairResidual'],st['soilT'],st['soilL'],ph,TD[0],Q[:,:,5].sum(),S[0,0],geo['T'][0],sen,airHeat,groundMassE,st['groundFall'],st['groundEvap'],st['groundDep'],np.asarray(res,float)]
  hist.append(history);recs.append(rec);states.append(dict(Q=Q.copy(),S=S.copy(),TD=TD.copy(),y=y.copy(),T=T.copy(),F=F.copy(),preS=st['sourcePreS'],preTd=st['sourcePreTd'],qPre=st['preQ'],sPre=st['preS'],pore=ph.copy(),flux=ar['flux'],ext=ar['ext']))
  if len(hist)%25==0:print(label,t/SOL,'sols',float(net),st['soilT'],TD[0],flush=True)
 archive=dict(**o,history=np.array(hist).reshape(-1,34),records=np.array(recs).reshape(-1,5))
 for k in ('Q','S','TD','y','T','F','preS','preTd','qPre','sPre','pore','flux','ext'):archive['steps_'+k]=np.array([a[k]for a in states])
 np.savez_compressed(P/(label+'.npz'),**archive);fp=P/(label+'.npz');ph=q182.phase(y,x['V']);b=q.total(Q,S,y,T,src,x);res=b-B0;res[2]-=toa;area=float(x['m'].area[0]);H=np.array(hist)
 return dict(label=label,mode=mode,**meta,sourceArchive=x['source'],sourceSHA=x['archiveSHA'],cell=x['cell'],source={k:(v.tolist()if isinstance(v,np.ndarray)else v)for k,v in src.items()},initialRemainingRelativeJ=float((o['T']-src['Tref'])@src['cap'])*area,finalRemainingRelativeJ=float((T-src['Tref'])@src['cap'])*area,dt=dt,micro=micro,requestedSeconds=seconds,acceptedSeconds=t,nSteps=len(hist),failure=failure,splits=splits,sourceNetJ=float(net)*area,sourceNetJm2=float(net),sourceGrossOutJm2=float(np.maximum(H[:,3],0.).sum())if hist else 0.,sourceGrossInJm2=float(-np.minimum(H[:,3],0.).sum())if hist else 0.,maxGroundT=float(H[:,6].max())if hist else None,maxDeepT=float(H[:,15:20].max())if hist else None,maxPoreL=float(H[:,11].max())if hist else None,maxSurfaceL=float(H[:,7].max())if hist else None,finalSurfaceT=float(g.surface_decode(S,p,q182.CS,q182.CD)[0][0]),finalPoreT=float(ph[0]),finalPoreI=float(ph[2]),finalPoreL=float(ph[3]),finalAirW=float(Q[:,:,5].sum()),finalSurfaceW=float(S[0,0]),netSensibleJm2=float(H[:,24].sum())if hist else 0.,netAtmosphericRadJm2=float(H[:,25].sum())if hist else 0.,netTOAJm2=float(toa),cumulativeResidual=np.asarray(res,float).tolist(),archiveSHA=sha(fp))
def main():
 ap=argparse.ArgumentParser();ap.add_argument('label',choices=['strict','none','constant','mineral','rad','refined']);opt=ap.parse_args();l=opt.label
 cfg=dict(strict=('high','strict',5*SOL,3600.,60.),none=('none','mineral',5*SOL,3600.,60.),constant=('high','constant',5*SOL,3600.,60.),mineral=('high','mineral',5*SOL,3600.,60.),rad=('high','rad',5*SOL,3600.,60.),refined=('high','mineral',5*SOL,1800.,60.))
 r=run(l,*cfg[l]);(P/f'results-{l}.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n');print(l,r['acceptedSeconds'],r['failure'],r['sourceNetJ'],flush=True)
if __name__=='__main__':main()
