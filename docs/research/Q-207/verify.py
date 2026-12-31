"""Static independent cross-check of all immutable states and integration summaries.
Optional expensive selected-stage actual replay using original uncached Q193 implementation.
"""
from pathlib import Path
import numpy as np, json, hashlib, sys, os, math
P=Path(__file__).resolve().parent;D=P.parent
sys.path.insert(0,str(D/'Q-193'))
import experiment as old
import verify as v # when run as __main__, resolves Q193 ahead of own directory
from scipy.interpolate import RegularGridInterpolator
W=old.W
def close(a,b,scale=1.,tol=2e-13):v.close(a,b,scale=scale,tol=tol)
keys=('q','C','s','N','Ng','V','vl','I','Sl')
def static(c):
 name=c['name'];f,a0,z,opts,opening=old.read('cloud');v.ck(opening==c['openingDigest']);v.ck(old.sha(f)==c['sourceSHA']);prev=a0;B0=old.book(a0,z,opts);toa=0.;cumA=np.zeros(320,np.longdouble);cumE=cumA.copy();cumD=cumA.copy()
 for j,st in enumerate(c['steps']):
  ar=P/f'{name}-step{j+1}.npz';op=P/f'{name}-opt{j+1}.npz'
  for fn in (ar,op):
   meta=next(f for f in c['files'] if f['name']==fn.name)
   v.ck(fn.stat().st_size==meta['bytes']<=800000);v.ck(old.sha(fn)==meta['sha256'])
  with np.load(ar) as x,np.load(op) as h:
   a=tuple(x[k].copy() for k in keys);q,C,s,N,Ng,V,vl,I,Sl=a;v.ck(old.dg(a)==st['digest']);v.ck(x['area']==old.m.area);v.ck(x['z']==z);v.ck(x['Rs']==opts['Rs']);v.ck(x['Cps']==opts['Cps'])
   rec=old.A.q83.forcing(1000.,100.,opts['age'])[8+j];v.ck(x['record']==rec)
   v.ck(np.isfinite(q));v.ck(C>=0);v.ck(I>=0);v.ck(V.astype(np.longdouble)+vl>=0);v.ck(N>=0);v.ck(Ng>=0);v.ck(s[:,0].astype(np.longdouble)+Sl>=0)
   v.ck((N[:,:,2]>0)==(I>0)); v.thermal(a,opts) 
   # Actual local conserved surface transactions, independent integrated budget
   stock=s[:,0].astype(np.longdouble)+Sl;before=prev[2][:,0].astype(np.longdouble)+prev[8]
   arrival=x['arrival'];evap=x['evaporated'];dep=x['deposited'];settledN=x['settledN'];v.ck(arrival>=0);v.ck(evap>=0);v.ck(dep>=0);v.ck(settledN>=0);v.ck(x['released']>=0);v.ck(x['activated']>=0)
   close(stock-before,arrival+dep-evap,scale=np.maximum(1.,np.abs(before)),tol=1e-14)
   close(Ng.astype(np.longdouble)-prev[4],settledN,scale=np.maximum(1.,Ng),tol=1e-14)
   for label,key in [('settleKg','arrival'),('fallKg','upper'),('evaporatedKg','evaporated'),('depositedKg','deposited'),('settledN','settledN')]: close(float(W@x[key]),st[label],tol=1e-14)
   for key in ('released','activated'):close(float(W@x[key].sum(1)),st[key],tol=1e-14)
   close(float(W@stock),st['globalGround']);close(float(W@I.sum(1)),st['globalIce']);close(float(W@(V.sum(1)+vl.sum(1))),st['globalVapor'])
   B=old.book(a,z,opts);toa+=W@(h['ASR']-h['OLR']);close(B[:7],B0[:7],tol=2e-14);close(B[-1],B0[-1],tol=2e-15);close(B[-3]-B0[-3],toa,scale=1e18,tol=1e-10)
   # Independent scalar broadband adding for every cell from saved actual rows.
   T=h['T'];pr=h['gasPr'];NN=h['gasN'];k=10**RegularGridInterpolator((old.A.q89.TT,np.log(old.A.q89.PP)),old.A.q89.K)(np.column_stack((T.ravel(),np.log(pr.ravel()))))
   gt=np.column_stack((NN.ravel()[:,None]*k,np.zeros((2*len(T),len(v.base.q119.OUT)+1)))).reshape(len(T),2,-1)
   M=np.zeros((len(T),2,37,3));ids=h['rowIds'].astype(int);M[ids[:,0],ids[:,1]]=h['rows'];lat=np.degrees(np.arcsin(old.m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
   for i in range(len(T)):
    vals=v.scalar_flux(h['Ts'][i],T[i],gt[i],M[i],h['S'][i],h['mu'][i],alb[i])
    for val,key in zip(vals,['gl','al','OLR','sw','cloudSW','reflect']):close(val,h['OLR'][i]/100. if key=='OLR' else h[key][i],tol=1e-9)
   v.ck(h['budgetUsed']<=old.S.BUDGET+1e-18)
   cumA+=arrival;cumE+=evap;cumD+=dep;prev=a
 # Mass support only: unknown chronological labeling; lower bound no more
 # than all-arrival minus all evap, upper no more than arrival and pool.
 stock=prev[2][:,0].astype(np.longdouble)+prev[8];lo=np.maximum(0,cumA-cumE);hi=np.minimum(cumA,stock)
 v.ck(lo<=hi+1e-12)
 return dict(steps=len(c['steps']),arrival=float(W@cumA),evaporation=float(W@cumE),condensation=float(W@cumD),grossFreshArrivalMassInterval=[float(W@lo),float(W@hi)],survivalScope='possible water from arrivals in ground pool, not guaranteed solid/snow')
def replay(case,stage):
 # direct original Q193 uncached micro implementation and all nine physical
 # state arrays; not same Q201 cached callable.
 f,a,z,opts,opening=old.read('cloud')
 rec=old.A.q83.forcing(1000.,100.,opts['age'])[8+stage]
 if stage:
  with np.load(P/f"{case['name']}-step{stage}.npz") as x:a=tuple(x[k].copy()for k in keys)
 a,L=old.step(*a[:8],z,old.m,rec,opts,'cloud',a[8],inner=case['inner'],method='event')
 v.ck(old.dg(a)==case['steps'][stage]['digest'])
 with np.load(P/f"{case['name']}-step{stage+1}.npz") as x,np.load(P/f"{case['name']}-opt{stage+1}.npz")as h:
  for k,y in zip(keys,a):v.ck(x[k]==y)
  for k,y in L['heat'].items():v.ck(h[k]==y)
 # separate exact replay parity; the original run audited all operators
 return dict(case=case['name'],stage=stage+1,digest=old.dg(a),allNineStateArraysExact=True,allHeatArraysExact=True)
if __name__=='__main__':
 R=json.loads((P/'results.json').read_text())
 for f,h in json.loads((P/'sources.json').read_text()).items():v.ck(old.sha(D/f)==h)
 out={}
 for c in R['cases']:out[c['name']]=static(c)
 result=dict(status='PASS',checks=v.count,maxScaledDifference=v.worst,cases=out)
 if len(sys.argv)>1:
  name=sys.argv[1];j=int(sys.argv[2]) if len(sys.argv)>2 else 1;c=next(x for x in R['cases'] if x['name']==name);result['exactReplay']=replay(c,j);result['checks']=v.count
 dest='verification-replay.json' if len(sys.argv)>1 else 'verification.json';(P/dest).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(result,flush=True)
