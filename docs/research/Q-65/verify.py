"""Read-only independent final and initial absolute energy/mass/pressure books."""
import json,math,hashlib,importlib.util,sys
from pathlib import Path
import numpy as np
P=Path(__file__).parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
th=load('q65_verify_q45',P.parent/'Q-45/thermo/thermo.py')
R=json.loads((P/'results.json').read_text());snap=json.loads((P.parent/'Q-59/snapshot.json').read_text())
gasR=8.31446261815324/(snap['dryMeanMolarMass']/1000);p=th.Parameters(R=gasR,Tmax=310.)
g=3.71;cp=735.;Cs=40000.;Cd=200000.;tm=th.TM
worst={};ncheck=0
def check(name,x,tol):
 global ncheck
 ncheck+=1;x=float(x);worst[name]=max(x,worst.get(name,0.));assert x<=tol,(name,x,tol)
def rel(x,y):return abs(x-y)/max(abs(y),1.)
def book(q,s,z,zt):
 D=(q[:,:,0]-q[:,:,5]).sum(axis=1);W=q[:,:,5].sum(axis=1)+s[:,0]
 E=q[:,:,4].sum(axis=1)+g*(q[:,:,0]*z).sum(axis=1)+s[:,1]+s[:,2]+g*zt*(D+W)
 return D,W,E
for f,h in R['codeSha256'].items():check('own code hash',int(hashlib.sha256((P/f).read_bytes()).hexdigest()!=h),0)
for f,h in R['inputs'].items():check('input hash',int(hashlib.sha256((P.parent/f).read_bytes()).hexdigest()!=h),0)
archive=P/R['spatialArchive']['file'];check('NPZ SHA256',int(hashlib.sha256(archive.read_bytes()).hexdigest()!=R['spatialArchive']['sha256']),0)
npz=np.load(archive,allow_pickle=False);seen=set()
for c in R['cases']:
 n=c['n'];inds=c['indices']
 with np.load(P.parent/f'Q-53/mesh-{n}.npz') as raw,np.load(P.parent/f'Q-59/terrain-{n}.npz') as terr:
  A=raw['meshArea'][inds];W0=raw['coefficientPerExactCellArea'][inds]*1600*.5*c['wfrac'];D=terr['dryMassKgM2'][0 if c['scenario']=='cold' else 1][inds] if c['terrain'] else np.full(len(inds),snap['pressurePa']/g)
  zt=terr['elevationMean'][inds];unknown=raw['validSupportFraction'][inds]==0
 x={}
 for name,v in c['spatial'].items():
  key=v['key'];seen.add(key);x[name]=npz[key]
  check('spatial raw SHA256',int(hashlib.sha256(x[name].tobytes(order='C')).hexdigest()!=v['rawSha256']),0)
  check('spatial shape/dtype',int(list(x[name].shape)!=v['shape'] or x[name].dtype.str!=v['dtype']),0)
 q,s,z,T,Ts,Td,q0,s0=[x[k] for k in ('q','s','z','T','Ts','Td','q0','s0')];s0=s0[:,0,:]
 b0=book(q0,s0,z,zt);b=book(q,s,z,zt)
 check('initial terrain dry kg/m2',max(abs(b0[0]-D)),1e-10)
 check('initial GRS bank kg/m2',max(abs(b0[1]-W0)),1e-10)
 check('absolute initial dry',rel(A@b0[0],c['initialDryKg']),1e-14)
 check('absolute initial water',rel(A@b0[1],c['initialWaterKg']),1e-14)
 check('absolute initial energy',rel(A@b0[2],c['initialAbsoluteBookJ']),1e-14)
 for name,v0,v in zip(('dry','water','energy'),b0,b):
  check('global '+name,rel(A@v,A@v0),1e-13)
  check('cell '+name,max(abs(v-v0)),1e-4 if name=='energy' else 1e-9)
 check('unknown local water kg/m2',max(abs(b[1][unknown])),0.)
 # Independent pressure and phase thermodynamics in actual Q55 representative base.
 dry=q[:,:,0]-q[:,:,5];V=q[:,:,6];L=q[:,:,7];I=q[:,:,5]-V-L
 check('nonnegative phase sludge',max(0.,-float(min(I.min(),L.min(),V.min()))),1e-12)
 H=cp*dry*T+V*th.phase_enthalpy(T,'vapour',p)+I*th.phase_enthalpy(np.minimum(T,tm),'ice',p)+L*th.phase_enthalpy(np.maximum(T,tm),'liquid',p)
 check('phase exact E J/m2',np.max(abs(H-q[:,:,4])),2e-5)
 pb=g*np.cumsum(q[:,:,0][:,::-1],axis=1)[:,::-1]
 pv=pb*p.Rv*V/(p.R*dry+p.Rv*V)
 es=np.where(T<=tm,th.psat(np.minimum(T,tm),'ice'),th.psat(np.maximum(T,tm),'liquid'))
 check('saturation upper excess Pa',max(0.,np.max(pv-es)),1e-6)
 cond=I+L>1e-8
 if np.any(cond):check('condensed saturation equality Pa',np.max(abs(pv[cond]-es[cond])),1e-6)
 check('base min pressure',abs(pb[:,0].min()-c['final']['pressureMinPa']),1e-9)
 check('base max pressure',abs(pb[:,0].max()-c['final']['pressureMaxPa']),1e-9)
 check('atmos vapor',rel(A@V.sum(axis=1),c['final']['atmosphereVaporKg']),1e-13)
 check('atmos ice',rel(A@I.sum(axis=1),c['final']['atmosphereIceKg']),1e-13)
 check('atmos liquid',rel(A@L.sum(axis=1),c['final']['atmosphereLiquidKg']),1e-13)
 check('ground water',rel(A@s[:,0],c['final']['surfaceWaterKg']),1e-13)
 # Recreate actual surface plateau independently, then exact E.
 ei=Cs*tm+s[:,0]*th.phase_enthalpy(tm,'ice',p);el=Cs*tm+s[:,0]*th.phase_enthalpy(tm,'liquid',p)
 Ls=np.where(Ts>tm,s[:,0],np.where(Ts<tm,0.,np.divide((s[:,1]-ei)*s[:,0],el-ei,out=np.zeros(len(Ts)),where=el>ei)))
 Hs=Cs*Ts+Ls*th.phase_enthalpy(np.maximum(Ts,tm),'liquid',p)+(s[:,0]-Ls)*th.phase_enthalpy(np.minimum(Ts,tm),'ice',p)
 check('surface phase E J/m2',np.max(abs(Hs-s[:,1])),2e-6)
 check('deep E J/m2',np.max(abs(Cd*Td-s[:,2])),2e-6)
 check('surface flow budget',rel(A@s[:,0],A@s0[:,0]-c['flows']['evaporated']+c['flows']['deposited']+c['flows']['ice_settled']+c['flows']['liquid_settled']),1e-13)
check('NPZ all arrays',int(seen!=set(npz.files)),0);npz.close()
print(json.dumps(dict(assertions=ncheck,maxErrors=worst),indent=2))
