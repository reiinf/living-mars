"""Heldout finite warm-vapour deposition via actual final Q47 sphere + Q45 source.
No radiation/settling; water transfer direction tested independently.
"""
from pathlib import Path
import numpy as np, importlib.util,sys,json,hashlib
P=Path(__file__).resolve().parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
core=load('q47_independent_sphere',P/'sphere'/'core.py')
col=load('q47_independent_column',P.parent/'Q-45'/'warm-column'/'model.py')
p=col.backend().Parameters(Tmin=155,Tmax=310)
m=core.Mesh(1);a=m.area/m.area.sum();x,y,z=m.xyz.T
D=(16000+190*x)/p.g;T=284.+.7*y
W=160.+12*z
V=np.array([col.sat_v(t,d+w,w,p,'liquid') for t,d,w in zip(T,D,W)])
L=W-V
q=col.state(D+W,T,W,V,L,m,p)
q,_=col.phase(q,p)
s=col.surface_state(.4+.05*x,277.+.25*y,np.full(m.n,277.),m,p,4e4,2e5)
# Independent pressure from mole fractions (both gases, condensate load supports total column).
MD=p.R/p.Rv
vp=p.g*q[:,0]*q[:,6]/(MD*(q[:,0]-q[:,5])+q[:,6])
es=np.array([float(col.psat(t)) for t in 277.+.25*y])
assert np.min(vp-es)>0
def inv(q,s):
 # direct surface+air angular momentum from Cartesian position and momentum.
 # Q47 geometry uses spherical metric from mesh; derive rotation contribution from cos lat.
 J=q[:,0]*p.rotation*m.radius**2*(1-z*z)+m.radius*(x*q[:,2]-y*q[:,1])
 Js=p.rotation*m.radius**2*(1-z*z)*s[:,0]+s[:,3]
 return np.array([a@(q[:,0]-q[:,5]),a@(q[:,5]+s[:,0]),a@(q[:,4]+s[:,1]+s[:,2]),a@(J+Js)])
start=inv(q,s)
out=[]
for k in (0.,3e-7):
 for dt in (60.,30.):
  def horizontal(q,m,p,t):return core.run(q,m,p,t,kind='liquid',high=False)
  r,t,log=col.run(q,s,m,p,240.,dt,k=k,settle=0.,radiate=False,horizontal=horizontal)
  fin=inv(r,t);df=fin-start
  assert max(abs(df)/np.maximum(1,abs(start)))<2e-11
  ground=float(a@(t[:,0]-s[:,0]));air=float(a@(r[:,5]-q[:,5]))
  assert abs(ground+air)<1e-10
  assert log['exchange'][0]==log['exchange'][1]==0
  if k==0:assert abs(ground)<1e-13
  else:assert ground>0 and air<0 and log['exchange'][2]>0 and log['exchange'][3]==0
  out.append(dict(dt=dt,k=k,groundWaterGainKgM2=ground,airWaterChangeKgM2=air,
                  directLedgerResidual=df.tolist(),depositionKgM2=log['exchange'][2],evaporationKgM2=log['exchange'][3],
                  finalTairRange=[float(col.temperatures(r,p).min()),float(col.temperatures(r,p).max())]))
print(json.dumps(dict(cells=m.n,durationS=240,initialSaturationDrivePa=[float((vp-es).min()),float((vp-es).max())],
  coreSha256=hashlib.sha256((P/'sphere'/'core.py').read_bytes()).hexdigest(),cases=out),indent=2))
