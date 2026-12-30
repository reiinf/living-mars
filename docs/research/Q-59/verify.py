"""Independent root checks on actual dry mass normalization and geometry."""
import json, math, hashlib
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
import model as m
P=Path(__file__).parent
r=json.loads((P/'results.json').read_text())
count=0;worst={}
def check(k,a,b,rtol=1e-11,atol=1e-11):
 global count
 a,b=float(a),float(b)
 err=abs(a-b);scale=max(abs(a),abs(b),atol)
 assert err<=atol+rtol*scale,(k,a,b,err)
 worst[k]=max(worst.get(k,0),err/scale);count+=1
# Different area expression and direct existing dry species mass rather than pressure scaling.
lat=np.deg2rad(89.75-.5*np.arange(360))
area=2*m.R*m.R*math.radians(.5)*np.cos(lat)*math.sin(math.radians(.25))
A=math.fsum(area)*720
check('wholeArea',A,m.A)
mass=math.fsum(v['kgM2'] for v in m.snap['drySpecies'].values())*A
check('drySpeciesMass',mass,m.M)
for src in r['sourceGrid']:
 T=src['TK'];H=m.Rgas*T/m.g
 w=np.exp(-m.Z/H)
 # monotonic solve unknown p0 independently with actual per-cell weight sum.
 def total(p):return math.fsum((np.sum(w,axis=1)*area*p/m.g).tolist())
 p=brentq(lambda p:total(p)-mass,0,10*m.Pbar)
 check('independentReferencePressure',p,src['referenceSeaLevelPa'])
 check('directFiniteMass',total(p),mass)
 for s in src['siteComparisons']:
  check('pointHydrostatic',s['referencePa'],p*math.exp(-s['coarseHeightM']/H))
 if abs(T-(m.snap['tempC']+273.15))<1e-10:
  for s in src['siteComparisons']:
   check('existingIXdiagnostic',s['IXLocalAirPa'],m.Pbar*math.exp(-s['coarseHeightM']/H),rtol=4e-10)
  check('naiveGlobalMassBias',total(m.Pbar)/mass-1,src['naiveRefEqualsMeanMassBiasRelative'])
# Independent hydrostatic source shift invariance and mass constraints across synthetic topography.
rng=np.random.default_rng(20261230)
for _ in range(160):
 z=rng.uniform(-9000,22000,50);a=rng.uniform(1,1e7,50);T=rng.uniform(155,310);Pmean=rng.uniform(100,30000)
 p,w=m.fit_reference(T,Pmean,z,a);H=m.Rgas*T/m.g
 pt=p*np.exp(-z/H)
 check('syntheticMass',np.dot(pt,a),Pmean*a.sum())
 dz=rng.uniform(-2000,2000);ps,ws=m.fit_reference(T,Pmean,z+dz,a)
 check('datumShiftReference',ps,p*math.exp(dz/H))
 for pp,qq in zip(pt,ps*ws):check('datumShiftPointPressure',pp,qq)
for n in (320,1280):
 with np.load(P/f'terrain-{n}.npz') as a:
  mesh=m.q53.geo.Mesh(2 if n==320 else 3,m.R)
  assert np.array_equal(a['xyz'],mesh.xyz) and np.array_equal(a['meshArea'],mesh.area)
  for k in range(3):
   check('meshDryMass',np.dot(a['dryMassKgM2'][k],mesh.area),mass)
   check('meanElevationAlternativeMass',np.dot(a['dryMassMeanElevationApproxKgM2'][k],mesh.area),mass)
   assert np.all(a['dryMassKgM2'][k]>0) and np.all(a['elevationStd']>=0)
  check('globalElevation',np.dot(a['elevationMean'],a['quadratureArea'])/A,np.sum(m.Z*area[:,None])/A)
for z in (-500.,0.,5000.):
 p,w=m.fit_reference(265.,m.Pbar,np.full(5,z),np.ones(5));assert np.allclose(p*w,m.Pbar,rtol=1e-14)
 p,w=m.fit_reference(265.,0.,np.full(5,z),np.ones(5));assert p==0
 count+=2
for args in ((0,100,[0],[1]),(265,-1,[0],[1]),(265,100,[0],[0]),(265,100,[float('nan')],[1])):
 try:m.fit_reference(*args)
 except ValueError:count+=1
 else:raise AssertionError('guard')
print(json.dumps(dict(assertions=count,maxRelativeErrors=worst,
 modelSha256=hashlib.sha256((P/'model.py').read_bytes()).hexdigest()),indent=2))
