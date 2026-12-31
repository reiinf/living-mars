"""Prescribed atmospheric trajectory sensitivity. Never a weather prediction."""
import model as x
import json,numpy as np,math
P=x.P;D=x.D;old=x.old
K=.30554992981286594
def stateT(S,y,V):
 T=x.w.surface(float(S[0,0]),float(S[0,1])).T
 if T>=x.q.TM:raise ValueError('replay outside observed cold surface')
 return T,float(old.phase(y,V)[0])
def pair(S,y,V,dt,micro):
 s=S.copy();yy=y.copy();t=0.
 while t<dt-1e-8:
  h=min(micro,dt-t);ts,tp=stateT(s,yy,V);Q=K*h*(ts-tp);s[0,1]-=Q;yy[2]+=Q;t+=h
 # enforce strictly cold boundary and old dilute compatibility
 stateT(s,yy,V)
 return s,yy
def replay(label,target,driver,rows,ini,micro=600.):
 ix,st,src=ini;Q,S,TD,y,T=[a.copy() for a in st];src=src.copy();src['index']=target
 if label=='none-own':src['n']=0;src['cap']=np.zeros(0);src['T']=np.zeros(0);src['connect']=src['internal']=0.;T=np.zeros(0)
 # Explicit finite atmospheric book: enthalpy/kinetic/geopotential from
 # actual opening; outside dry/moist reservoirs untouched.
 zz=float(ix['z'][0]);Mair=float(np.sum(Q[:,:,0]));Wair=float(np.sum(Q[:,:,5]));Eair=float(np.sum(Q[:,:,4],dtype=np.longdouble)+x.G*zz*Mair)
 Eair0=Eair;Wair0=Wair;srcU=float(np.asarray(T)@np.asarray(src['cap']))if len(T) else 0.
 def total(S,y,T,Eair):
  return (float(np.asarray(T)@np.asarray(src['cap']))if len(T)else 0.)+float(S[0,2])+float(S[0,1])+float(y[2])+Eair+x.G*zz*float(S[0,0]+y[0]+y[1])
 E0=total(S,y,T,Eair);W0=Wair+float(S[0,0]+y[1]);t=0.;c={k:i for i,k in enumerate(x.KEYS)};trace=[];fail=None;sumTOA=0.
 for r in rows:
  dt=r[c['dt']];toa=r[c['TOA']];ext=r[c['surfaceExt']];gh=r[c['groundH']];dw=r[c['groundW']]
  try:
   td,s,tnew,F,*_=x.e.transfer(TD,S,T,src,ix,dt,'mineral')
   Hn,tn,fl,ts,_=x.m.diffuse(float(s[0,1]+ext),float(s[0,0]),td[0],ix['Cdeep'],ix['K'][0],dt,'mineral')
   ss=s.copy();ss[0,1]=Hn+gh;ss[0,0]+=dw;ss[0,2]=x.m.h(tn,'mineral')@ix['Cdeep']
   if ss[0,0]<-1e-12:raise ValueError('negative surface water from prescribed boundary')
   # remove numerical negative roundoff only, not a physical negative stock.
   if ss[0,0]<0:ss[0,0]=0.
   Eair1=Eair+toa-ext-gh-x.G*zz*dw;Wair1=Wair-dw
   if Eair1<=0 or Wair1<0:raise ValueError('finite atmospheric escrow exhausted')
   snew,ynew=pair(ss,y,ix['V'],dt,min(micro,dt))
   ts,tp=stateT(snew,ynew,ix['V'])
   if abs(total(snew,ynew,tnew,Eair1)-E0-(sumTOA+toa))>3e-5:raise ArithmeticError('replay U ledger')
   if abs(Wair1+float(snew[0,0]+ynew[1])-W0)>1e-10:raise ArithmeticError('replay W ledger')
  except ValueError as ex:fail=str(ex);break
  Eair,Wair,S,y,T,TD=Eair1,Wair1,snew,ynew,tnew,tn[None,:];sumTOA+=toa;t+=dt
  vals=[t,ts,tp,float(S[0,0]),float(S[0,1]),float(y[2]),float(Eair),float(Wair),float(sum(T*src['cap']))if len(T)else 0.,float(S[0,2]),total(S,y,T,Eair)-E0-sumTOA,*TD.ravel(),*T.tolist()]
  trace.append(vals)
 ar=np.array(trace);f=P/(label+'.npz');np.savez_compressed(f,rows=ar,keys=np.array(['t','surfaceT','poreT','surfaceW','surfaceH','poreU','airEnergy','airW','sourceU','dryU','res',*[f'dry{i}'for i in range(5)],*[f'source{i}'for i in range(len(T))]]),initial=np.array([E0,W0,Eair0,Wair0]))
 return dict(label=label,target=target,driver=driver,micro=micro,accepted=t,steps=len(ar),failure=fail,archive=f.name,sha=x.sha(f),maxResidual=float(max(abs(ar[:,10])))if len(ar)else 0.,peakSurface=float(max(ar[:,1]))if len(ar)else None,peakPore=float(max(ar[:,2]))if len(ar)else None)
def main():
 j=json.load(open(P/'audit.json'));rows={k:np.load(P/v['archive'])['rows']for k,v in j['traces'].items()}
 ini=x.e.opening(4);out=[]
 # Optional execution checkpoint; identical deterministic cases only.
 import os
 part=P/'replay-partial.json';cache={r['label']:r for r in json.load(open(part))}if part.exists()else {}
 def one(name,idx,driver,micro=600.):
  r=cache.get(name)
  if r and r['driver']==driver and r['micro']==micro and r['driverSHA']==j['traces'][driver]['sha'] and x.sha(P/r['archive'])==r['sha']:return r
  return replay(name,idx,driver,rows[driver],ini,micro)
 # Own forcing reconstructs same source/soil equations; 600 s pore heat
 # approximation independently assessed versus actual native microsteps.
 for lab,target in [('shallow',0),('middle',2),('deep',4),('none',4)]:
  out.append(one(lab+'-own',target,lab))
 # Held-out forcing: neither target-location boundary trace nor its T used.
 # The entire driver atmospheric escrow stays finite and its own trace.
 for target,idx,driver in [('shallow',0,'deep'),('deep',4,'shallow'),('middle',2,'shallow'),('middle',2,'deep'),('shallow',0,'none'),('deep',4,'none')]:
  out.append(one(target+'-from-'+driver,idx,driver))
 out.append(one('deep-own-refined',4,'deep',300.))
 for r in out:
  r['driverSHA']=j['traces'][r['driver']]['sha'];lab=r['label'].split('-')[0];ar=np.load(P/r['archive'])['rows'];rr=rows[lab][:len(ar)]
  if len(ar):
   c={k:i for i,k in enumerate(x.KEYS)}
   r['maxSurfaceErrorVsActual']=float(max(abs(ar[:,1]-rr[:,c['surfaceT']])));r['maxPoreErrorVsActual']=float(max(abs(ar[:,2]-rr[:,c['poreT']])));r['endPoreErrorVsActual']=float(ar[-1,2]-rr[-1,c['poreT']])
  print(r['label'],r['steps'],r['peakSurface'],r['peakPore'],r.get('maxPoreErrorVsActual'),r['failure'],flush=True)
 json.dump(dict(runs=out,scope='whole driver finite boundary prescribed; no atmosphere response to target changes'),open(P/'replay.json','w'),indent=2)
if __name__=='__main__':main()
