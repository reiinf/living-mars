from model import *
def arr(x):return x.tolist() if isinstance(x,np.ndarray) else x
def run(label,source,stage,cell,dry,law,dt,sec=3600):
 x=opening(source,stage,cell,dry);y=x['state'].copy();states=[y.copy()];phs=[np.r_[*solve(y,x)[:2],solve(y,x)[2]]];flux=[];err=None
 for i in range(round(sec/dt)):
  try:z,f=advance(y,x,dt,law)
  except (ValueError,RuntimeError) as e:err=str(e);break
  y=z;states.append(y.copy());phs.append(np.r_[*solve(y,x)[:2],solve(y,x)[2]]);flux.append(f)
 Y=np.array(states);F=np.array(flux).reshape(-1,11);Z=np.array(phs)
 # Water/dry/energy residual in the actual finite stand.
 B=lambda y:np.array([y[0]+y[3],y[1]+y[4],y[2]+y[5]+y[6]])
 rel=np.max(abs(np.array([B(t)-B(Y[0]) for t in Y])),axis=0)
 np.savez_compressed(P/(label+'.npz'),Y=Y,F=F,Z=Z)
 return dict(label=label,source=source,stage=stage,cell=cell,dry=dry,law=law,dt=dt,seconds=len(F)*dt,error=err,opening={k:arr(v) for k,v in x.items()},netWaterOut=float(F[:,1].sum()),grossWaterOut=float(np.maximum(F[:,1],0).sum()),grossWaterIn=float(-np.minimum(F[:,1],0).sum()),finalPoreIce=float(Z[-1,2]),finalPoreVapour=float(Z[-1,1]),maxResidual=rel.tolist(),archiveSHA=sha(P/(label+'.npz')))
def main():
 cfg=[('cold_sealed','fast_day',73,0,False,'sealed',10),('cold_F','fast_day',73,0,False,'F',10),('cold_B','fast_day',73,0,False,'B',10),('cold_refined','fast_day',73,0,False,'F',5),('dry_F','fast_day',73,0,True,'F',10),('night_holdout','fast_night',73,9,False,'F',10),('measured_reject','fast_day',73,0,False,'measured',10)]
 results=[]
 for a in cfg:
  r=run(*a);results.append(r);print(r['label'],r['seconds'],r['error'],r['netWaterOut'],r['maxResidual'],flush=True)
  (P/'results.json').write_text(json.dumps(dict(modelSHA=sha(P/'model.py'),q20SHA=sha(D/'Q-20/model/chamber-results.json'),cases=results),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
