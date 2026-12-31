from model import *
def run(label,source,cell,law,dt=1200.,micro=10.,seconds=43200.):
 x,Q,S,TD,y=opening(source,cell);B0=book(Q,S,y,x);initial=dict(q=Q.copy(),s=S.copy(),td=TD.copy(),y=y.copy(),oldQ=x['originQ'],oldS=x['originS'],oldTd=x['originTd']);t=0.;last=None;hist=[];records=[];states=[];toa=np.longdouble(0.);cumulative=np.zeros(8);failure=None;steps=0
 for rec in q164.forcing(seconds,dt,x['day'],x['tstart']):
  snapshots=[Q.copy(),S.copy(),TD.copy(),y.copy()]
  try:qn,sn,td,ys,st=step(Q,S,TD,y,x,rec,law,micro)
  except (ValueError,RuntimeError,ArithmeticError)as e:
   assert all(np.array_equal(a,b)for a,b in zip(snapshots,[Q,S,TD,y]));failure=dict(time=t,message=str(e),inputUnchanged=True);break
  Q,S,TD,y=qn,sn,td,ys;t+=rec[0];toa+=np.longdouble(st['toa']);cumulative+=st['totals'];b=book(Q,S,y,x);dif=b-B0;dif[2]-=toa
  if np.max(abs(dif)/np.maximum(1.,abs(B0)))>5e-10:raise ArithmeticError('cumulative local conservation')
  recrow=np.r_[t,st['toa'],st['totals'],st['phase'],st['soilT'],st['soilL'],st['pressureRange'],st['maxMismatch'],st['groundFall'],st['groundEvap'],st['groundDep'],st['res'],np.asarray(dif,float),st['micros']]
  hist.append(recrow);records.append(rec);states.append(dict(q=Q.copy(),s=S.copy(),td=TD.copy(),y=y.copy(),preQ=st['preQ'],preS=st['preS'],raw=st['raw'],pressureWork=st['pressureWork'],pressurePhi=st['pressurePhi'],phase=st['phase']))
  steps+=1
  if steps%12==0:print(label,t,'pore T',st['phase'][0],'pore vapor net',cumulative[1],flush=True)
 archive=dict(**initial,records=np.array(records).reshape(-1,5),history=np.array(hist).reshape(-1,34),A=x['m'].area,xyz=x['m'].xyz,z=x['z'])
 for k in ('q','s','td','y','preQ','preS','raw','pressureWork','pressurePhi','phase'):
  archive['steps_'+k]=np.array([a[k]for a in states])
 np.savez_compressed(P/(label+'.npz'),**archive)
 final=phase(y,x['V']);b=book(Q,S,y,x);res=b-B0;res[2]-=toa
 meta={k:v for k,v in x.items()if k in ('source','archiveSHA','cell','stage','poreK','V','path','fraction','rf','fixed','originalW','oldH','gasDebit','initialT','airT','tstart','day','groundPhi')}
 return dict(label=label,law=law,dt=dt,micro=micro,requestedSeconds=seconds,acceptedSeconds=t,steps=steps,failure=failure,opening=meta,netPoreVapourKgM2=float(cumulative[1]),grossOut=float(cumulative[5]),grossIn=float(cumulative[6]),groundFall=sum(h[22] for h in hist),poreHeatToPoreJm2=float(cumulative[0]),finalPoreT=float(final[0]),finalPoreIce=float(final[2]),finalPoreLiquid=float(final[3]),finalPoreVapour=float(final[1]),finalAirWater=float(Q[:,:,5].sum()),finalSurfaceWater=float(S[0,0]),residual=np.asarray(res,float).tolist(),archiveSHA=sha(P/(label+'.npz')))
def main():
 cfg=[('sealed','fast_day',0,'sealed'),('F','fast_day',0,'F'),('B','fast_day',0,'B'),('refined','fast_day',0,'F',600.,5.,21600.),('night_holdout','fast_night',9,'F'),('night_sealed','fast_night',9,'sealed'),('strict','fast_day',0,'measured')]
 rows=[]
 for a in cfg:
  r=run(*a);rows.append(r);print(r['label'],r['acceptedSeconds'],r['failure'],r['netPoreVapourKgM2'],flush=True)
  (P/'results.json').write_text(json.dumps(dict(modelSHA=sha(P/'model.py'),cases=rows),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
