"""Actual Q193 operator at fixed macro cadence; independently audit refined subcycles."""
from pathlib import Path
import sys, os, time, inspect, json, hashlib, math
import numpy as np
P=Path(__file__).resolve().parent; D=P.parent
sys.path.insert(0,str(D/'Q-193'))
import experiment as old
import verify as v
old.P=P                                # all generated files stay in Q207
W=old.W
sha=old.sha
prior=json.loads((D/'Q-193/results.json').read_text())
ref=next(c for c in prior['cases'] if c['name']=='cloud100h25')
# Q187 reconstructs identical code at every call. Cache compiled callable once,
# exactly the same globals/algorithm; no cache of state or optical values.
def bind_micro():
 E=old.E;src=inspect.getsource(E.X.micro)
 target="""  if f<0 and i>0:
   res0=-i-dt*rhs(0.)
   if res0>=0:end=0.;complete=True
   else:end=i*brentq(lambda y:y-1-dt*rhs(i*y)/i,0.,1.,xtol=5e-15)"""
 new="""  eventTime=-1.;thick=0.;nfev=0.
  if f<0 and i>0:
   res0=-i-dt*rhs(0.);end,eventTime,thick,nfev=event_solver(i,active,dt,rhs);complete=eventTime>=0"""
 assert src.count(target)==1
 src=src.replace(target,new).replace('f,res0,H,err,nerr])','f,res0,H,err,nerr,eventTime,thick,nfev])').replace('reshape(-1,17)','reshape(-1,20)')
 ns=dict(E.X.micro.__globals__,event_solver=E.sublimation_event)
 exec(compile(src,'<Q187 explicit Q185 sublimation event>','exec'),ns)
 return ns['micro']
old.E.micro_event=bind_micro()
def close(a,b,scale=1.,tol=2e-13):
 v.close(a,b,scale=scale,tol=tol)
def metrics(L,a,inner):
 # Independent cellwise reconstruction; compare explicit total nuclei stock
 # changes, release counts tracked separately (a transaction, not new nuclei).
 rel=np.zeros((320,2),np.longdouble);act=rel.copy()
 arrival=np.zeros(320,np.longdouble);upper=arrival.copy();vapor=arrival.copy()
 dep=arrival.copy();settlen=arrival.copy()
 rsites=0;asites=0;times=[]
 for sub in L['subs']:
  for k in ('L1','L2'):
   h=sub[k];arrival+=h['ground']['ice_settled'];upper+=h['fall'];vapor+=h['ground']['evaporated'];dep+=h['ground']['deposited'];settlen+=h['settleN']
  rows=sub['events'];v.ck(rows[:,10]*rows[:,11]==0)
  for row in rows:
   i,j=map(int,row[:2])
   if row[10]:
    rel[i,j]+=row[8];rsites+=1;times.append(float(row[17]))
    v.ck(row[2]>0 and row[3]==0 and row[9]==0 and 0<=row[17]<=inner)
   if row[11]:
    act[i,j]+=row[9];asites+=1
    v.ck(row[2]==0 and row[3]>0 and row[9]>0)
 # Explicit longdouble atmospheric + ground count delta includes horizontal flow.
 q,C,s,N,Ng,V,vl,I,Sl=a
 a0=L['adv'];A0=a0[3].astype(np.longdouble).sum((1,2))+a0[4];A1=N.astype(np.longdouble).sum((1,2))+Ng
 close(A0,A1,scale=1.,tol=3e-15)
 close(a[4].astype(np.longdouble)-L['adv'][4],settlen,scale=1e7,tol=3e-14)
 return dict(released=float(W@rel.sum(1)),activated=float(W@act.sum(1)),releaseEvents=rsites,activationEvents=asites,lifetimeMin=min(times,default=0),lifetimeMax=max(times,default=0),settleKg=float(W@arrival),fallKg=float(W@upper),evaporatedKg=float(W@vapor),depositedKg=float(W@dep),settledN=float(W@settlen)),dict(arrival=arrival,upper=upper,evaporated=vapor,deposited=dep,settledN=settlen,released=rel,activated=act)
def run(inner,steps=2):
 name='cloud100h'+str(inner).replace('.','p');f,a,z,opts,opening=old.read('cloud');rec=old.A.q83.forcing(1000.,100.,opts['age'])[8:8+steps];B0=old.book(a,z,opts);start=time.perf_counter();cpu0=time.process_time();TOA=terrain=0;out=[];files=[];n0=v.count;prev=None
 assert opening==ref['openingDigest']
 for j,r in enumerate(rec):
  pre=old.snap(*a);t=time.perf_counter();tc=time.process_time()
  a,L=old.step(*a[:8],z,old.m,r,opts,'cloud',a[8],inner=inner,method='event')
  calcWall=time.perf_counter()-t;calcCPU=time.process_time()-tc
  v.macro(pre,L,r,z,opts)
  for sub in L['subs']:
   v.half(sub['pre'],sub['mid'],sub['L1'],z,opts);v.phase(sub['mid'],sub['phase'],sub['events'],z,opts,inner);v.half(sub['phase'],sub['post'],sub['L2'],z,opts)
  extra,cells=metrics(L,a,inner)
  q,C,s,N,Ng,V,vl,I,Sl=a;H=L['heat'];TOA+=W@(H['ASR']-H['OLR']);terrain+=np.sum(r[0]*L['face']['St'],dtype=np.longdouble)
  b1=old.book(a,z,opts);err=b1-B0;err[-3]-=TOA;err[-2]-=terrain;den=np.maximum(abs(B0),1);den[-2]=max(1,B0[:6].sum()*old.m.radius*400);res=np.asarray(abs(err)/den,float);v.ck(res<2e-11)
  en=L['end'];dig=old.dg(a)
  if inner==25.:
   v.ck(dig==ref['physicalDigest'][j])
   for k in ('settleKg','fallKg','evaporatedKg','depositedKg'):close(extra[k],ref['stats'][j][k])
  st=dict(step=j,elapsed=800+(j+1)*100,**extra,globalIce=float(W@I.sum(1)),globalVapor=float(W@(V.sum(1)+vl.sum(1))),globalGround=float(W@(s[:,0].astype(np.longdouble)+Sl)),groundN=float(W@Ng),radiusMax=float(en['radius'].max()),Tmin=float(en['T'].min()),Tmax=float(en['T'].max()),maxRe=float(en['Re'].max()),extensionRows=int(en['extension'].sum()),PbMin=float(en['pressure'][:,0].min()),PbMax=float(en['pressure'][:,0].max()),PiMin=float(en['pressure'][:,1].min()),PiMax=float(en['pressure'][:,1].max()),residual=res.tolist(),ASR=float(W@H['ASR']),OLR=float(W@H['OLR']),digest=dig,calcWall=calcWall,calcCPU=calcCPU)
  out.append(st);print(name,st,flush=True)
  files.append(old.save(f'{name}-step{j+1}.npz',dict(zip(('q','C','s','N','Ng','V','vl','I','Sl'),a),z=z,Rs=opts['Rs'],Cps=opts['Cps'],area=old.m.area,record=r,**cells)))
  files.append(old.save(f'{name}-opt{j+1}.npz',H))
  current=dict(name=name,inner=inner,macro=100.,openingDigest=opening,sourceSHA=sha(f),steps=out,files=files,continuationTOA=float(TOA),continuationTerrain=float(terrain),assertions=v.count-n0,maxScaledDifference=v.worst,wall=time.perf_counter()-start,cpu=time.process_time()-cpu0)
  (P/(name+'.json')).write_text(json.dumps(current,indent=2,allow_nan=False)+'\n')
 return current
if __name__=='__main__':run(float(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 2)
