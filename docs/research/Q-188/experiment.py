from model import *
import argparse
def serial(x):return {k:(v.tolist() if isinstance(v,np.ndarray) else v)for k,v in x.items()}
def run(label,vol,rho,cp,dT,f,k,n,connected,seconds=88775.,dt=1200.,site='fast_day',cell=0,law='sealed'):
 x,Q,S,TD,y=q.opening(site,cell);src=source(x,'none'if label=='none'else'finite',vol,rho,cp,dT,f,k,n,connected);T=src['T'].copy();B0=total(Q,S,y,T,src,x);opening=dict(Q=Q.copy(),S=S.copy(),TD=TD.copy(),y=y.copy(),T=T.copy(),cap=src['cap'],A=x['m'].area,xyz=x['m'].xyz,z=x['z'],Cdeep=x['Cdeep'],K=x['K']);rows=[];recs=[];hist=[];net=np.longdouble(0.);toa=np.longdouble(0.);outHeat=0.;inHeat=0.;t=0.;failure=None
 for rec in q.q164.forcing(seconds,dt,x['day'],x['tstart']):
  states=[Q.copy(),S.copy(),TD.copy(),y.copy(),T.copy()]
  try:qn,sn,td,yn,tn,st=step(Q,S,TD,y,T,src,x,rec,law,10. if dt>=1200 else 5.)
  except (ValueError,RuntimeError,ArithmeticError)as err:
   assert all(np.array_equal(a,b)for a,b in zip(states,[Q,S,TD,y,T]));failure=dict(time=t,error=str(err),inputUnchanged=True);break
  Q,S,TD,y,T=qn,sn,td,yn,tn;t+=rec[0];toa+=np.longdouble(st['toa']);F=st['sourceFlux'];h=F[0]if len(F)else 0.;net+=np.longdouble(h);outHeat+=max(h,0.);inHeat+=max(-h,0.);ph=st['phase'];b=total(Q,S,y,T,src,x);res=b-B0;res[2]-=toa
  if np.max(abs(res)/np.maximum(1.,abs(B0)))>1e-10:raise ArithmeticError('cumulative finite source+local column budget')
  rows.append(dict(Q=Q.copy(),S=S.copy(),TD=TD.copy(),y=y.copy(),T=T.copy(),F=F.copy(),preS=st['sourcePreS'],preTd=st['sourcePreTd'],qPre=st['preQ'],sPre=st['preS'],pore=ph,pressureWork=st['pressureWork'],pressurePhi=st['pressurePhi'],poreTotals=st['totals']))
  hist.append(np.r_[t,st['toa'],h,float(net),st['sourcePairResidual'],st['sourcePairEnergy'],st['soilT'],st['soilL'],ph,Q[:,:,5].sum(),S[0,0],st['groundFall'],st['groundEvap'],st['groundDep'],TD[0,-1],np.asarray(res,float)]);recs.append(rec)
  if len(rows)%24==0:print(label,t,'sourceToSoil',float(net),'soilT',st['soilT'],'deepBottom',TD[0,-1],flush=True)
 archive=dict(**opening,history=np.array(hist).reshape(-1,25),records=np.array(recs).reshape(-1,5))
 for kk in ('Q','S','TD','y','T','F','preS','preTd','qPre','sPre','pore','pressureWork','pressurePhi','poreTotals'):archive['steps_'+kk]=np.array([r[kk]for r in rows])
 # T length may be zero (zero-source parity); arrays intentionally preserve
 # exact native local q8, soil and pore states.
 np.savez_compressed(P/(label+'.npz'),**archive);filename=P/(label+'.npz')
 b=total(Q,S,y,T,src,x);res=b-B0;res[2]-=toa;ph=q.phase(y,x['V']);A=float(x['m'].area[0]);soilT=float(g.surface_decode(S,p,q.CS,q.CD)[0][0]);maxT=max([r[6]for r in hist]+[float(g.surface_decode(opening['S'],p,q.CS,q.CD)[0][0])]);maxDeep=max([r[20]for r in hist]+[float(opening['TD'][0,-1])])
 return dict(label=label,sourceArchive=x['source'],sourceSHA=x['archiveSHA'],cell=x['cell'],law=law,dt=dt,requestedSeconds=seconds,acceptedSeconds=t,nSteps=len(rows),failure=failure,source=serial(src),sourceNetToSoilJm2=float(net),sourceNetToSoilJ=float(net)*A,sourceGrossOutJm2=outHeat,sourceGrossReturnJm2=inHeat,sourceRemainingAbsoluteJ=float(T@src['cap'])*A,sourceRemainingRelativeToOpeningColdJ=float((T-src['Tref'])@src['cap'])*A,finalPoreIce=float(ph[2]),finalPoreLiquid=float(ph[3]),finalPoreT=float(ph[0]),finalSurfaceWater=float(S[0,0]),finalSurfaceT=soilT,maxSurfaceT=maxT,maxDeepBottomT=maxDeep,finalAirWater=float(Q[:,:,5].sum()),cumulativeResidual=np.asarray(res,float).tolist(),archiveSHA=sha(filename))
def main():
 cfg=[
 ('none',0,0,0,0,0,0,0,False),
 ('isolated',VHI,3000,1200,1000,.1,.041,4,False),
 ('small',VLO,1000,630,200,.1,.037,4,True),
 ('large_same_material',VHI,1000,630,200,.1,.037,4,True),
 ('large_hot',VHI,3000,1200,1000,.1,.041,4,True),
 ('small_refined',VLO,1000,630,200,.1,.037,8,True,43200.,600.),
 ('night_holdout',VLO,1000,630,200,.1,.037,4,True,88775.,1200.,'fast_night',9),
 ]
 ap=argparse.ArgumentParser();ap.add_argument('--group',choices=['a','b','c','all'],default='all');opts=ap.parse_args();sel=cfg if opts.group=='all'else cfg[{'a':0,'b':1,'c':2}[opts.group]::3];results=[]
 for x in sel:
  r=run(*x);results.append(r);print(r['label'],r['acceptedSeconds'],r['failure'],r['sourceNetToSoilJ'],flush=True)
  (P/f'results-{opts.group}.json').write_text(json.dumps(dict(modelSHA=sha(P/'model.py'),cases=results),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
