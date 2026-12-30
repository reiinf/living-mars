"""Independent root checks of Q51 thermal enthalpy and finite flux book."""
import json, numpy as np, math, hashlib
from pathlib import Path
import model as m
rng=np.random.default_rng(20261230);maxT=0.;maxf=0.;count=0
for k in range(500):
 T=rng.uniform(155,m.tm) if k%2 else rng.uniform(m.tm,310)
 branch='ice' if T<m.tm else 'liquid'
 h=float(m.th.phase_enthalpy(T,branch,m.par))
 x,f=m.invert(np.array([h]));maxT=max(maxT,abs(float(x[0])-T));count+=1
 assert abs(float(x[0])-T)<1e-5 and (f[0]==0 if branch=='ice' else f[0]==1)
for f in np.linspace(0,1,101):
 h=(1-f)*m.HI+f*m.HL;x,v=m.invert(np.array([h]))
 assert x[0]==m.tm and abs(v[0]-f)<1e-14
 maxf=max(maxf,abs(v[0]-f));count+=1
# Six finite non-phase and phase pulse scenarios; exact independent boundary integration.
cases=[]
for Ti,q,depth,dz,scale in [(220.,[0.]*4,1.,.1,1.),(220.,[5.,0,-5,0],1.,.1,1.),(270.,[300.]*3+[-300.]*3,1.,.1,1.),(270.,[300.]*3+[-300.]*3,1.,.05,1.),(270.,[300.]*3+[-300.]*3,1.,.1,.25),(270.,[300.]*3+[-300.]*3,1.,.05,.25)]:
 o=m.simulate(q,day=3600.,depth=depth,dz=dz,Ti=Ti,scale=scale)
 E=3600*math.fsum(q)
 assert abs(o['inputNetJm2']-E)<1e-5
 assert abs(o['energyResidualJm2'])<1e-4 and 0<=o['finalLiquidKgM2']<=o['initialWaterKgM2']
 if not any(q):assert abs(o['maxSurfaceCellTK']-Ti)<1e-6 and o['peakLiquidKgM2']==0
 cases.append(dict(Ti=Ti,q=q,dz=dz,scale=scale,peak=o['peakLiquidKgM2'],end=o['finalLiquidKgM2'],energyResidual=o['energyResidualJm2']));count+=1
print(json.dumps(dict(checks=count,maxTableTemperatureErrorK=maxT,maxPlateauFractionError=maxf,cases=cases,
   modelSha256=hashlib.sha256((Path(__file__).parent/'model.py').read_bytes()).hexdigest()),indent=2))
