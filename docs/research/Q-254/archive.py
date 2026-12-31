"""Audit preserved Q214/Q208 transfer ledger separately from new closed network."""
import model as x
import numpy as np,json
D=x.D;P=x.P
j=json.load(open(D/'Q-248/results.json'));origin=j['cases'][0];src=json.load(open(D/'Q-208/results-mineral.json'))['source'];C=np.array(origin['soilC']);cap=np.array(origin['sourceC']);K=np.load(D/'Q-188/large_hot.npz')['K'][0]
def h(a):return np.array([x.h(float(t))for t in np.asarray(a).ravel()]).reshape(np.shape(a))
def audit():
 out=[]
 for label,index in [('shallow',0),('middle',2),('deep',4)]:
  if index==4:
   fs=[D/'Q-208/mineral.npz'];z=np.load(fs[0]);prevT=z['T'];prevDry=z['TD'].ravel();prevU=z['y'][2]
  else:
   fs=[D/'Q-214'/f'{label}-{k:02}.npz'for k in range(4)]
   prevT=np.array(origin['sourceT']);prevDry=np.array(origin['soilT']);prevU=origin['pore']['U']
  maxerr=np.zeros(4);n=0;transfer=0.;pore=0.;top=0.;maxpore=-1e30;mintemp=1e30
  for f in fs:
   z=np.load(f);keys=('steps_T','steps_TD','steps_y','steps_F','steps_preTd','steps_flux','records')if index==4 else ('T','TD','y','F','preTD','flux','record')
   st,td,y,F,pre,flux,rec=[z[k]for k in keys]
   for T,td1,y1,F1,p1,fl1,dt in zip(st,td,y,F,pre,flux,rec[:,0]):
    td1=td1.ravel();p1=p1.ravel();fl1=fl1.ravel();F1=F1.ravel()
    expect=dt*np.r_[src['connect'],np.full(3,src['internal'])]*np.diff(np.r_[p1[index],T])
    de=cap*(T-prevT);er0=max(abs(F1-expect));er1=max(abs(de-np.r_[F1[1:]-F1[:-1],-F1[-1]]))
    d=C*(h(p1)-h(prevDry));target=np.zeros(5);target[index]=F1[0];er2=max(abs(d-target))
    d=C*(h(td1)-h(p1));er3=max(abs(d-(fl1-np.r_[fl1[1:],0.])))
    assert max(er0,er1,er2,er3)<3e-5
    maxerr=np.maximum(maxerr,[er0,er1,er2,er3])
    if index<4:assert abs(y1[2]-prevU-z['poreHeat'][n%180])<2e-6
    transfer+=F1[0];top-=fl1[0];pore+=y1[2]-prevU
    maxpore=max(maxpore,float(y1[2]));mintemp=min(mintemp,min(td1));prevT=T;prevDry=td1;prevU=y1[2];n+=1
  out.append(dict(label=label,n=n,sourceTransfer=transfer,dryToSurface=top,poreNet=pore,maxPoreU=maxpore,maxResidual=maxerr.tolist(),minDryT=mintemp))
 return out
if __name__=='__main__':print(audit())
