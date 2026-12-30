"""Independent raw NASA table and all-triangle search audit on Q53."""
import hashlib, json, math, sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
import remap as m
P=Path(__file__).parent
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()==m.data['source']['sha256']
data=np.loadtxt(sys.argv[1]);assert data.shape==(2592,5)
A=4*math.pi*m.R**2
totals=np.zeros(4,dtype=np.longdouble);seen=set();count=0
for lat,lon,h,s0,s in data:
 j=int(round((87.5-lat)/5));lon=(lon+180)%360-180;i=int(round((lon+177.5)/5))
 assert 0<=j<36 and 0<=i<72 and (j,i) not in seen;seen.add((j,i))
 v=m.data['values'][j*72+i]
 if h==9999.999:assert v is None;count+=1;continue
 assert v==[h,s0,s];count+=1
 # direct area formula from central latitude rather than edge differences
 B=2*m.R*m.R*math.radians(5)*math.cos(math.radians(lat))*math.sin(math.radians(2.5))
 totals+=B*np.array([1.,h/100,max(0,h-s)/100,(h+s)/100],dtype=np.longdouble)
r=json.loads((P/'results.json').read_text());native=r['sourceCoverage'][0]
observed=np.array([native['areaM2'],native['equivalentWaterCoefficientM2'],native['lowCorrelatedEnvelopeM2'],native['highCorrelatedEnvelopeM2']])
err_native=float(np.max(abs(totals-observed)/observed));assert err_native<1e-14
rng=np.random.default_rng(20261230);checks=[]
for level in (2,3):
 mesh=m.geo.Mesh(level,m.R);n=mesh.n
 # separate direct edge-side construction with explicit endpoint orientation.
 sides=[[] for i in range(n)]
 for a,b,v in zip(mesh.l,mesh.r,mesh.normal):
  assert v@mesh.xyz[a]<0 and v@mesh.xyz[b]>0
  sides[a].append(-v);sides[b].append(v)
 sides=np.array(sides)
 x=rng.normal(size=(3000,3));x/=np.linalg.norm(x,axis=1)[:,None]
 x=np.concatenate((x,mesh.xyz))
 got=m.locate(x,mesh,cKDTree(mesh.xyz),m.inward(mesh))
 for i in range(0,len(x),80):
  inside=np.all(np.einsum('nki,pi->pnk',sides,x[i:i+80])>=-5e-14,axis=2)
  assert np.all(inside.sum(axis=1)>=1)
  exact=np.argmax(inside,axis=1);assert np.array_equal(exact,got[i:i+80])
 count+=len(x)
 with np.load(P/f'mesh-{n}.npz') as b:
  assert np.array_equal(b['xyz'],mesh.xyz) and np.array_equal(b['meshArea'],mesh.area)
  support=b['validSupportFraction'];c=b['coefficientPerExactCellArea'];lo=b['lowPerExactCellArea'];hi=b['highPerExactCellArea']
  assert np.min(support)>=0 and np.max(support)<=1+1e-14 and np.all(c[support==0]==0) and np.all(c>=lo) and np.all(c<=hi)
  numerical=np.array([np.sum(b['sampledArea']*support),np.sum(mesh.area*c),np.sum(mesh.area*lo),np.sum(mesh.area*hi)])
  e=float(np.max(abs(numerical-observed)/observed));assert e<1e-13
  # Different mesh radii are not silently mixed; this file records explicit R.
  checks.append(dict(cells=n,pointMembershipCount=len(x),maxAreaWeightedLedgerRelative=e,unknownCells=int(np.count_nonzero(support==0))))
for v in r['scenarios']:
 expected=float(totals[1])*v['scenarioBulkDensityKgM3']*v['scenarioThicknessM']*v['assumedAccessibleFraction']
 assert math.isclose(expected,v['conditionalAccessibleWaterEquivalentKg'],rel_tol=1e-14,abs_tol=1e-12)
 if v['assumedAccessibleFraction']==0:assert v['globalEquivalentLiquidDepthM']==v['conditionalAllIceAt220KToMeltEnergyJ']==v['conditionalAllIceAt220KToVaporEnergyJ']==0
 count+=1
print(json.dumps(dict(checks=count,rawSourceRows=2592,rawSha256=hashlib.sha256(raw).hexdigest(),
 independentRawAreaWeightedRelative=err_native,meshChecks=checks),indent=2))
