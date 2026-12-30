"""Research-only Q53/56 surface + Q59 terrain dry stock + actual local Q55/Q49/Q45.
No horizontal momentum, terrain dynamics, radiation or canonical IX updates.
"""
from pathlib import Path
import math,json,sys,importlib.util
from dataclasses import replace
import numpy as np
P=Path(__file__).resolve().parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q55=load('q65_q55',P.parent/'Q-55/column.py')
q56=load('q65_q56',P.parent/'Q-56/model.py')
snap=json.loads((P.parent/'Q-59/snapshot.json').read_text())
R=8.31446261815324/(snap['dryMeanMolarMass']/1000)
p=replace(q55.P,R=R)
Dbar=snap['pressurePa']/p.g
WFRAC=.1;RHO=1600.;DEPTH=.5
CONTROLS=dict(mix=1e-6,fall=1e-4,k=3e-7,settle=1e-5,cooling=0.,sensible=.2,conductance=.5)
def spatial(n=320,wfrac=WFRAC,scenario='warm',terrain=True):
 if not(0<=wfrac<=1) or scenario not in ('cold','warm'):raise ValueError('scenario')
 with np.load(P.parent/f'Q-53/mesh-{n}.npz') as raw,np.load(P.parent/f'Q-59/terrain-{n}.npz') as terr:
  a=raw['meshArea'].copy()
  assert np.array_equal(a,terr['meshArea']) and np.array_equal(raw['xyz'],terr['xyz'])
  ix=0 if scenario=='cold' else 1
  dry=terr['dryMassKgM2'][ix].copy() if terrain else np.full(n,Dbar)
  temp=float(terr['temperatureK'][ix])
  return dict(a=a,xyz=raw['xyz'].copy(),support=raw['validSupportFraction'].copy(),water=raw['coefficientPerExactCellArea']*RHO*DEPTH*wfrac,
   D=dry,T=temp,zterrain=terr['elevationMean'].copy())
def initial(dry,T,W,form='two',seed=False):
 # Dry Q59 mass fixed initially; Q55 dry split 60:40; explicitly stable prescribed upper T.
 q=np.zeros((2,8));q[:,0]=dry*np.array([.6,.4]);airD=q[:,0].copy();airT=np.array([T,T-20.])
 if seed:
  # Initial allocation only: draw from existing finite GRS bank by actual Q56
  # instantaneous upper bound at T, then partition 60:40 by dry weight.
  E=q56.CP*dry*T+W*q56.th.phase_enthalpy(T,'ice',q56.PAR)
  _,vap,_,_=q56.equilibrium(float(dry),np.array([W]),np.array([E]))
  V=float(vap[0]);q[:,5]=q[:,6]=V*np.array([.6,.4]);W-=V;q[:,0]+=q[:,5]
 q[:,4]=p.cp*airD*airT+q[:,6]*q55.th.phase_enthalpy(airT,'vapour',p)
 q,_=q55.project(q,p)
 z=np.array([0.,p.R*T/p.g*math.log(1/.4)])
 s=q55.ground.surface_state(W,T,T,q55.M,p,q55.CS,q55.CD)
 if form=='one':
  # Same enthalpy and gravitational book as two layer initial state. No artificial
  # release of initial GPE; uses actual Q55 lifting correction for its centroid.
  z=np.array([float(q[:,0]@z/sum(q[:,0]))])
  q=q.sum(axis=0,keepdims=True)
 elif form=='singleT':
  if seed:raise ValueError('singleT seed unsupported')
  # Q56-equivalent air initial T, NOT energy-matched to two stratified cases.
  q=np.zeros((1,8));q[0,0]=dry;q[0,4]=dry*p.cp*T;z=np.zeros(1)
 elif form!='two':raise ValueError('form')
 return q,s,z
def inventory(q,s,z,zt):
 # Absolute elevation datum term: all dry+water in this isolated cell carry
 # same local terrain base zt. Relative representative heights in actual Q55.
 v=q55.inventory(q,s,z,p);v[2]+=p.g*zt*(v[0]+v[1])
 return v
def instance(dry,T,W,zt,form,seconds,dt,controls,seed):
 if not all(math.isfinite(x) for x in (dry,T,W,zt,seconds,dt)) or dry<=0 or W<0 or seconds<0 or dt<=0 or not 175.<=T<=310.:
  raise ValueError('finite local controls/initial stocks')
 if set(controls)!=set(CONTROLS) or not all(math.isfinite(v) and v>=0 for v in controls.values()) or controls['cooling']!=0:
  raise ValueError('local book supports known controls and zero external heat only')
 q,s,z=initial(dry,T,W,form,seed)
 begin=inventory(q,s,z,zt);q0=q.copy();s0=s.copy()
 flows=dict(evaporated=0.,deposited=0.,ice_fall=0.,liquid_fall=0.,ice_settled=0.,liquid_settled=0.,vapour_up=0.,fall_gpe=0.,ground_gpe=0.)
 maxr=np.zeros(3);maxlocal=np.zeros(3);icepeak=0.
 elapsed=0.;steps=0
 while elapsed<seconds:
  h=min(dt,seconds-elapsed)
  q,s,f,r=q55.step(q,s,z,p,h,**controls)
  elapsed+=h;steps+=1
  for k in flows:flows[k]+=f.get(k,0.)
  maxr=np.maximum(maxr,abs(inventory(q,s,z,zt)-begin))
  maxlocal=np.maximum(maxlocal,abs(r))
  icepeak=max(icepeak,float(q[-1,5]-q[-1,6]-q[-1,7]))
 q,t=q55.project(q,p);Ts,Td,L=q55.ground.surface_decode(s,p,q55.CS,q55.CD)
 return dict(q=q,s=s,z=z,initialQ=q0,initialS=s0,inventory0=begin,inventory=inventory(q,s,z,zt),T=t,Ts=float(Ts[0]),Td=float(Td[0]),Lsurface=float(L[0]),maxResidual=maxr,maxLocalResidual=maxlocal,flows=flows,upperIcePeak=icepeak,steps=steps)
def run(n=320,wfrac=WFRAC,scenario='warm',terrain=True,form='two',seconds=10800,dt=600,k=CONTROLS['k'],only=None,seed=False):
 if not all(math.isfinite(x) and x>=0 for x in (seconds,dt,k)) or dt<=0:raise ValueError('time')
 sp=spatial(n,wfrac,scenario,terrain);D,W,A,zt=(sp[x] for x in ('D','water','a','zterrain'))
 controls=dict(CONTROLS,k=k)
 inds=np.arange(n) if only is None else np.asarray(only)
 rr=[instance(D[i],sp['T'],W[i],zt[i],form,seconds,dt,controls,seed) for i in inds]
 a=A[inds];g=np.array([c['inventory'] for c in rr]);g0=np.array([c['inventory0'] for c in rr])
 q=np.array([c['q'] for c in rr]);s=np.array([c['s'][0] for c in rr]);z=np.array([c['z'] for c in rr]);t=np.array([c['T'] for c in rr]);Ts=np.array([c['Ts'] for c in rr]);Td=np.array([c['Td'] for c in rr])
 total=g.T@a;total0=g0.T@a
 V=q[:,:,6].sum(axis=1);I=(q[:,:,5]-q[:,:,6]-q[:,:,7]).sum(axis=1);L=q[:,:,7].sum(axis=1)
 flows={k:float(a@np.array([r['flows'][k] for r in rr])) for k in rr[0]['flows']}
 final=dict(atmosphereVaporKg=float(a@V),atmosphereIceKg=float(a@I),atmosphereLiquidKg=float(a@L),surfaceWaterKg=float(a@s[:,0]),surfaceLiquidKg=float(a@np.array([r['Lsurface'] for r in rr])),
  maxUpperIceKgM2=max(r['upperIcePeak'] for r in rr),unknownSupportWaterKg=float(a[sp['support'][inds]==0]@(q[:,:,5].sum(axis=1)+s[:,0])[sp['support'][inds]==0]),
  pressureMinPa=float((p.g*q[:,:,0].sum(axis=1)).min()),pressureMaxPa=float((p.g*q[:,:,0].sum(axis=1)).max()),
  lowTempMin=float(t[:,0].min()),lowTempMax=float(t[:,0].max()),surfaceTempMin=float(Ts.min()),surfaceTempMax=float(Ts.max()))
 return dict(n=n,indices=inds.tolist(),scenario=scenario,terrain=terrain,form=form,seconds=seconds,dt=dt,wfrac=wfrac,k=k,seed=seed,Tinitial=sp['T'],controls=controls,
  initialDryKg=float(total0[0]),initialWaterKg=float(total0[1]),initialAbsoluteBookJ=float(total0[2]),globalResidualRelative=[float(abs(x)/max(abs(y),1.)) for x,y in zip(total-total0,total0)],
  maxLocalAbsoluteResidual=np.max([r['maxResidual'] for r in rr],axis=0).tolist(),maxSingleStepResidual=np.max([r['maxLocalResidual'] for r in rr],axis=0).tolist(),flows=flows,final=final,
  spatial=dict(q=q.tolist(),s=s.tolist(),z=z.tolist(),T=t.tolist(),Ts=Ts.tolist(),Td=Td.tolist(),q0=[r['initialQ'].tolist() for r in rr],s0=[r['initialS'].tolist() for r in rr]))
def instant(n,scenario,terrain):
 # Actual Q56 instantaneous interface at same initial air/ice T and dry column.
 # No substrate energy included in this local limit, as Q56 initial projection.
 sp=spatial(n,scenario=scenario,terrain=terrain);a=sp['a'];W=sp['water'];D=sp['D'];T=sp['T']
 vs=[];ts=[]
 for w,d in zip(W,D):
  e=q56.CP*d*T+w*q56.th.phase_enthalpy(T,'ice',q56.PAR)
  tt,vv,ii,ll=q56.equilibrium(float(d),np.array([w]),np.array([e]))
  vs.append(float(vv[0]));ts.append(float(tt[0]))
 return dict(n=n,scenario=scenario,terrain=terrain,stockKg=float(a@W),dryKg=float(a@D),vaporKg=float(a@np.array(vs)),
  tempMin=min(ts),tempMax=max(ts),pressureMinPa=float(p.g*np.min(D)),pressureMaxPa=float(p.g*np.max(D)))
