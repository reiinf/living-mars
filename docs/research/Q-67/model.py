"""Actual Q62 hydrostatic column on exact Q65 finite GRS / Q59 dry terrain cells.
No horizontal momentum, calibrated forcing or IX update.
"""
from pathlib import Path
import math,json,sys,importlib.util
import numpy as np
from dataclasses import replace
P=Path(__file__).resolve().parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q65=load('q67_q65',P.parent/'Q-65/model.py')
col=load('q67_q62',P.parent/'Q-62/column.py')
p=replace(col.P,R=q65.R);g=p.g
CONTROLS=dict(q65.CONTROLS)
LEGACY=json.loads((P.parent/'Q-65/results.json').read_text())
def absolute_book(q,s,zt):
 D=float(np.sum(q[:,0]-q[:,5]));W=float(np.sum(q[:,5])+s[0,0])
 # Identity for pressure-coordinate isothermal hydrostatic layers at terrain base zt.
 return np.array([D,W,float(np.sum(q[:,4])+s[0,1]+s[0,2]+g*zt*(D+W))])
def physical_book(q,s,zt):
 a=col.inventory(q,s,p);a[2]+=g*zt*(a[0]+a[1]);return a
def init_new(dry,T,W,seed_cold=False):
 q,s,z=q65.initial(dry,T,W,'two',seed=seed_cold)
 if seed_cold:
  # SAME finite bank/allocation from Q65 seed method, but distinct colder
  # initial upper-air energy. This is a prescribed initial condition, not
  # a heat pulse or a claim of cooling from Q65. Both solvers get identical H.
  tt=T-45.
  d=q[1,0]-q[1,5];w=q[1,5]
  q[1,6]=w;q[1,7]=0.;q[1,4]=p.cp*d*tt+w*col.th.phase_enthalpy(tt,'vapour',p)
  q,_=col.q55.project(q,p)
 return q,s,z
def instance(q,s,zfixed,zt,seconds,dt,controls,legacy=False):
 if q.shape!=(2,8) or s.shape!=(1,4) or np.asarray(zfixed).shape!=(2,) or np.any(~np.isfinite(zfixed)) or zfixed[0]!=0. or zfixed[1]<=0. or np.any(~np.isfinite(q)) or np.any(~np.isfinite(s)) or not all(math.isfinite(x) for x in (zt,seconds,dt)) or seconds<0 or dt<=0 or set(controls)!=set(CONTROLS) or not all(math.isfinite(x) and x>=0 for x in controls.values()) or controls['cooling']!=0:
  raise ValueError('finite known controls; zero external heat only')
 q0=q.copy();s0=s.copy()
 b0=physical_book(q,s,zt);geom0=col.geometry(q,p)
 fixed0=q65.q55.inventory(q,s,zfixed,p)
 maxr=np.zeros(3);maxlocal=np.zeros(3);workerr=0.;peakI=float(q[-1,5]-q[-1,6]-q[-1,7])
 flows=dict(evaporated=0.,deposited=0.,ice_fall=0.,liquid_fall=0.,ice_settled=0.,liquid_settled=0.,vapour_up=0.,fall_gpe=0.,fall_work=0.,fall_phi=0.,interface_work=0.,interface_mass_phi=0.)
 elapsed=0.;steps=0
 while elapsed<seconds:
  h=min(dt,seconds-elapsed)
  if legacy:
   q,s,f,r=q65.q55.step(q,s,zfixed,p,h,**controls);err=0.
  else:q,s,f,r,err=col.step(q,s,p,h,**controls)
  elapsed+=h;steps+=1
  for k in flows:flows[k]+=f.get(k,0.)
  maxr=np.maximum(maxr,abs(absolute_book(q,s,zt)-b0));maxlocal=np.maximum(maxlocal,abs(r));workerr=max(workerr,err)
  peakI=max(peakI,float(q[-1,5]-q[-1,6]-q[-1,7]))
 b=physical_book(q,s,zt);geom=col.geometry(q,p);Ts,Td,L=col.ground.surface_decode(s,p,col.CS,col.CD)
 fixed=q65.q55.inventory(q,s,zfixed,p)
 return dict(q=q,s=s[0],q0=q0,s0=s0[0],geom=geom,geom0=geom0,zfixed=zfixed,
  initial=b0,final=b,absoluteFinalDiff=b-b0,maxResidual=maxr,maxLocal=maxlocal,workResidual=workerr,
  legacyFixedResidual=fixed-fixed0,flows=flows,Ts=float(Ts[0]),Td=float(Td[0]),surfaceL=float(L[0]),peakIce=peakI,steps=steps)
def select(n,scenario='warm'):
 sp=q65.spatial(n,scenario=scenario);d=sp['D'];w=sp['water'];a=sp['support'];z=sp['xyz'][:,2]
 # Frozen design: extrema, partial support near 1/2, completely unknown and
 # eight RNG positions. No selection on model results.
 ids={int(np.argmin(d)),int(np.argmax(d)),int(np.argmax(w)),int(np.argmin(abs(a-.5))),int(np.argmin(a)),int(np.argmax(z)),int(np.argmin(z))}
 ids.update(np.random.default_rng(20261230+n).choice(n,8,replace=False).tolist())
 return sorted(ids)
def run(n=320,scenario='warm',terrain=True,seconds=10800,dt=600,wfrac=.1,seed_cold=False,legacy=False,only=None,archived=None):
 if not all(math.isfinite(x) and x>=0 for x in (seconds,dt,wfrac)) or dt<=0 or wfrac>1:raise ValueError('scenario controls')
 sp=q65.spatial(n,wfrac,scenario,terrain);D,W,A,zt=(sp[x] for x in ('D','water','a','zterrain'))
 inds=np.arange(n) if only is None else np.array(only,dtype=int)
 if len(inds)==0 or len(set(inds))!=len(inds) or min(inds)<0 or max(inds)>=n:raise ValueError('cell indices')
 inputs=[]
 if archived is not None:
  old=LEGACY['cases'][archived]
  assert n==320 and old['terrain']==terrain and old['scenario']==scenario and not old['seed'] and old['form']=='two' and wfrac==old['wfrac']
  with np.load(P.parent/'Q-65/spatial.npz',allow_pickle=False) as npz:
   for i in inds:inputs.append((npz[f'case{archived}_q0'][i].copy(),npz[f'case{archived}_s0'][i].copy(),npz[f'case{archived}_z'][i].copy()))
 else:
  inputs=[init_new(D[i],sp['T'],W[i],seed_cold) for i in inds]
 rr=[instance(q,s,z,zt[i],seconds,dt,CONTROLS,legacy) for i,(q,s,z) in zip(inds,inputs)]
 a=A[inds];b=np.array([r['final'] for r in rr]);b0=np.array([r['initial'] for r in rr]);total=b.T@a;total0=b0.T@a
 q=np.array([r['q'] for r in rr]);s=np.array([r['s'] for r in rr]);q0=np.array([r['q0'] for r in rr]);s0=np.array([r['s0'] for r in rr])
 geom={k:np.array([r['geom'][k] for r in rr]) for k in ('T','Pb','Pt','z_interface','scale','z_mean','pressure_integral','U','G','E','pv')}
 geom0={k:np.array([r['geom0'][k] for r in rr]) for k in ('T','Pb','Pt','z_interface','scale','z_mean','pressure_integral','U','G','E','pv')}
 flows={k:float(a@np.array([r['flows'][k] for r in rr])) for k in rr[0]['flows']}
 I=(q[:,:,5]-q[:,:,6]-q[:,:,7]);L=q[:,:,7];V=q[:,:,6]
 final=dict(vaporKg=float(a@V.sum(axis=1)),iceKg=float(a@I.sum(axis=1)),liquidKg=float(a@L.sum(axis=1)),surfaceWaterKg=float(a@s[:,0]),surfaceLiquidKg=float(a@np.array([r['surfaceL'] for r in rr])),
   upperIceKg=float(a@I[:,1]),maxUpperIceKgM2=max(r['peakIce'] for r in rr),
   minBasePressurePa=float(geom['Pb'][:,0].min()),maxBasePressurePa=float(geom['Pb'][:,0].max()),minInterfaceM=float(geom['z_interface'].min()),maxInterfaceM=float(geom['z_interface'].max()),
   interfaceShiftMinM=float((geom['z_interface']-geom0['z_interface']).min()),interfaceShiftMaxM=float((geom['z_interface']-geom0['z_interface']).max()),
   surfaceTmin=min(r['Ts'] for r in rr),surfaceTmax=max(r['Ts'] for r in rr))
 result=dict(n=n,indices=inds.tolist(),scenario=scenario,terrain=terrain,dt=dt,seconds=seconds,wfrac=wfrac,seedCold=seed_cold,legacy=legacy,archivedQ65Case=archived,
  controls=CONTROLS,totalAreaM2=float(a.sum()),initialDryKg=float(total0[0]),initialWaterKg=float(total0[1]),initialPhysicalBookJ=float(total0[2]),
  globalAbsoluteDiff=(total-total0).tolist(),globalRelativeDiff=((total-total0)/np.maximum(abs(total0),1)).tolist(),
  maxLocalAbsoluteDiff=np.max([r['maxResidual'] for r in rr],axis=0).tolist(),maxSingleStepResidual=np.max([r['maxLocal'] for r in rr],axis=0).tolist(),maxInterfaceResidualJm2=max(r['workResidual'] for r in rr),flows=flows,final=final,
  legacyFixedMaxAbsResidual=np.max(np.abs([r['legacyFixedResidual'] for r in rr]),axis=0).tolist() if legacy else None,
  spatial={k:v.tolist() for k,v in dict(q=q,s=s,q0=q0,s0=s0,zfixed=np.array([r['zfixed'] for r in rr]),Ts=np.array([r['Ts'] for r in rr]),Td=np.array([r['Td'] for r in rr]),**geom,**{k+'0':v for k,v in geom0.items()}).items()})
 if archived is not None:
  with np.load(P.parent/'Q-65/spatial.npz',allow_pickle=False) as npz:
   qo=npz[f'case{archived}_q'][inds];so=npz[f'case{archived}_s'][inds]
  bo=np.array([physical_book(x,y[None,:],zt[i]) for i,x,y in zip(inds,qo,so)])
  # Q65 old fixed-energy book reinterpreted under same Q62 physical convention.
  result['legacyReinterpretation']=dict(initialPhysicalJ=float(total0[2]),finalPhysicalJ=float(a@bo[:,2]),physicalDiffJ=float(a@(bo[:,2]-b0[:,2])),legacyOldFixedInitialBookJ=LEGACY['cases'][archived]['initialAbsoluteBookJ'],
     legacyArchivedSeconds=old['seconds'],matchedDuration=bool(seconds==old['seconds']),
     oldVaporKg=float(a@qo[:,:,6].sum(axis=1)),vaporDeltaKg=float(a@(V.sum(axis=1)-qo[:,:,6].sum(axis=1))) if seconds==old['seconds'] else None,qMaxAbsDiff=float(np.max(abs(q-qo))) if seconds==old['seconds'] else None,surfaceMaxAbsDiff=float(np.max(abs(s-so))) if seconds==old['seconds'] else None)
 if not legacy:
  assert max(abs(np.array(result['globalRelativeDiff'])))<1e-12
  assert max(result['maxLocalAbsoluteDiff'][:2])<1e-9 and result['maxLocalAbsoluteDiff'][2]<1e-3
 else:
  # With lower reference z0=0 and zero external heat, fixed-book extra fall
  # heating must equal actual hydrostatic H energy surplus.
  assert abs(float(a@(b[:,2]-b0[:,2]))-flows['fall_gpe'])<max(2e-6*abs(flows['fall_gpe']),1e-12*abs(total0[2]))
 return result
def pulse_control(n=1280):
 sp=q65.spatial(n);i=select(n)[0];q,s,z=init_new(sp['D'][i],sp['T'],sp['water'][i],True)
 a=col.geometry(q,p);f=.01*q[0,0];r,led=col.pulse(q,p,f);b=col.geometry(r,p)
 return dict(cell=i,transferKgM2=float(f),initialPb=a['Pb'].tolist(),finalPb=b['Pb'].tolist(),interfaceShiftM=b['z_interface']-a['z_interface'],work=led,
  dH=float(sum(r[:,4]-q[:,4])),dWater=float(sum(r[:,5]-q[:,5])),dDry=float(sum(r[:,0]-r[:,5]-q[:,0]+q[:,5])))
