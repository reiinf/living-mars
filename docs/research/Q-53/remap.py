"""Conservative conditional spatial near-surface H2O-equivalent stock prior.
Actual GRS 5 degree cells -> actual Q33/Q49-compatible triangular mesh.
No water assigned to IX. Unknown support stays separate; no claim of ice.
"""
from pathlib import Path
import math, json, numpy as np, importlib.util,sys,hashlib,time
from scipy.spatial import cKDTree
P=Path(__file__).resolve().parent
repo=P.parents[2]
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
geo=load('q53_geo',P.parent/'Q-33/sphere/model.py')
thermo=load('q53_thermo',P.parent/'Q-45/thermo/thermo.py')
R=3396190.;A=4*np.pi*R**2
raw=(repo/'assets/ice-context/index.json').read_bytes()
data=json.loads(raw)['water']
assert (data['width'],data['height'],data['cellDeg'],data['north'],data['west'])==(72,36,5,90,-180)
w=np.full((36,72),np.nan);sig=w.copy()
for i,row in enumerate(data['values']):
 if row is not None:
  w.flat[i]=row[0]/100;sig.flat[i]=row[2]/100
valid=np.isfinite(w);assert valid.sum()==data['validCells']==1508
# no parametric uncertainty from independent-pixel averaging (the grid is smoothed).
low=np.maximum(0,w-sig);high=w+sig
def area_rows(nlat,nlon):
 phi=np.linspace(np.pi/2,-np.pi/2,nlat+1)
 return (2*np.pi/nlon)*R**2*(np.sin(phi[:-1])-np.sin(phi[1:]))
def native_summary():
 area=area_rows(36,72)[:,None]*np.ones((1,72))
 def total(v,mask):return float(np.sum(area[mask]*v[mask],dtype=np.longdouble))
 out=[]
 phi=87.5-5*np.arange(36)
 for name,mask in [('covered',valid),('tropical45',valid&(abs(phi[:,None])<45)),('north45plus',valid&(phi[:,None]>=45)),('south45plus',valid&(phi[:,None]<=-45))]:
  ar=float(np.sum(area[mask],dtype=np.longdouble));out.append(dict(band=name,cells=int(mask.sum()),areaM2=ar,coveredPlanetFraction=ar/A,
   equivalentWaterCoefficientM2=total(w,mask),lowCorrelatedEnvelopeM2=total(low,mask),highCorrelatedEnvelopeM2=total(high,mask),
   areaWeightedMassFraction=total(w,mask)/ar))
 return out

def inward(m):
 vec=np.zeros((m.n,3,3));count=np.zeros(m.n,int)
 for l,r,n in zip(m.l,m.r,m.normal):
  vec[l,count[l]]=-n;count[l]+=1;vec[r,count[r]]=n;count[r]+=1
 assert np.all(count==3) and np.min(np.einsum('nki,ni->nk',vec,m.xyz))>0
 return vec
def locate(points,m,tree,vec):
 # Candidate nearest centroids are only acceleration; actual triangular side
 # tests determine membership. Deterministic smallest index at coincident edges.
 k=min(8,m.n)
 _,cand=tree.query(points,k=k,workers=1)
 mask=np.min(np.einsum('pkji,pi->pkj',vec[cand],points),axis=2)>=-5e-14
 idx=np.min(np.where(mask,cand,m.n),axis=1)
 for j in np.flatnonzero(idx==m.n):
  allgood=np.flatnonzero(np.min(vec@points[j],axis=1)>=-5e-14)
  if not len(allgood):raise ValueError('point outside all actual spherical triangles')
  idx[j]=allgood.min()
 return idx
def remap(level,sub):
 if not isinstance(sub,int) or sub<1:raise ValueError('positive subdivision')
 m=geo.Mesh(level,R);tree=cKDTree(m.xyz);vec=inward(m)
 nr,nc=36*sub,72*sub
 lons=np.deg2rad(-180+(np.arange(nc)+.5)*360/nc)
 c=np.cos(lons);s=np.sin(lons)
 areas=area_rows(nr,nc);fields=np.zeros((5,m.n))
 for j in range(nr):
  lat=np.deg2rad(90-(j+.5)*180/nr);q=np.column_stack((np.cos(lat)*c,np.cos(lat)*s,np.full(nc,np.sin(lat))))
  dest=locate(q,m,tree,vec);vals=w[j//sub,np.arange(nc)//sub];l=low[j//sub,np.arange(nc)//sub];h=high[j//sub,np.arange(nc)//sub];ok=np.isfinite(vals)
  source=np.column_stack((np.ones(nc),ok,np.where(ok,vals,0),np.where(ok,l,0),np.where(ok,h,0)))*areas[j]
  fields+=np.array([np.bincount(dest,weights=source[:,i],minlength=m.n) for i in range(5)])
 total,covered,C,Clo,Chi=fields
 # total approximates true polygon area; support defined wrt sampled area, not true area.
 assert np.all(covered>=0) and np.all(covered<=total+1e-2) and np.all(total>0)
 coverage=covered/total
 mass_per_native_area=C/m.area
 return dict(n=m.n,subdivisionsPer5deg=sub,maxApproxCellAreaRelative=float(np.max(abs(total/m.area-1))),
     meanAreaRelative=float(np.sum(abs(total-m.area))/A),totalAreaM2=float(total.sum()),coveredAreaM2=float(covered.sum()),coefficientM2=float(C.sum()),
     lowM2=float(Clo.sum()),highM2=float(Chi.sum()),coveredCells=int(np.count_nonzero(covered)),
     completelyUnknownCells=int(np.count_nonzero(covered==0)),meshArea=m.area,xyz=m.xyz,sampledArea=total,validSupportFraction=coverage,
     coefficientPerExactCellArea=mass_per_native_area,lowPerExactCellArea=Clo/m.area,highPerExactCellArea=Chi/m.area)
def main():
 t=time.perf_counter();native=native_summary();ref=native[0];runs=[]
 for lv in (2,3):
  old=None
  for sub in (5,10,20):
   r=remap(lv,sub)
   assert abs(r['coveredAreaM2']-ref['areaM2'])/A<1e-13 and abs(r['coefficientM2']-ref['equivalentWaterCoefficientM2'])/ref['equivalentWaterCoefficientM2']<1e-13
   if old:
    r['L1CoefficientChangeRelative']=float(np.sum(abs(r['coefficientPerExactCellArea']-old['coefficientPerExactCellArea'])*r['meshArea'])/ref['equivalentWaterCoefficientM2'])
    r['L1SupportChangeRelative']=float(np.sum(abs(r['validSupportFraction']-old['validSupportFraction'])*r['meshArea'])/A)
   if sub==20:
    np.savez_compressed(P/f'mesh-{r["n"]}.npz',xyz=r['xyz'],meshArea=r['meshArea'],sampledArea=r['sampledArea'],
       validSupportFraction=r['validSupportFraction'],coefficientPerExactCellArea=r['coefficientPerExactCellArea'],
       lowPerExactCellArea=r['lowPerExactCellArea'],highPerExactCellArea=r['highPerExactCellArea'])
   old=r
   runs.append({k:v for k,v in r.items() if not isinstance(v,np.ndarray)})
 # Mass fractions water-equivalent H. Illustrate explicit density, thickness,
 # free/exchangeable fraction; do not make geologic stock or use missing area.
 par=thermo.Parameters(Tmax=310)
 q_m=float(thermo.phase_enthalpy(thermo.TM,'liquid',par)-thermo.phase_enthalpy(220.,'ice',par))
 q_v=float(thermo.phase_enthalpy(thermo.TM,'vapour',par)-thermo.phase_enthalpy(220.,'ice',par))
 scenarios=[]
 for rho in (1200.,1600.):
  for depth in (.1,.5,1.):
   for f in (0.,.1,1.):
    mass=ref['equivalentWaterCoefficientM2']*rho*depth*f
    scenarios.append(dict(scenarioBulkDensityKgM3=rho,scenarioThicknessM=depth,assumedAccessibleFraction=f,
      conditionalAccessibleWaterEquivalentKg=mass,globalEquivalentLiquidDepthM=mass/A/1000,
      correlatedLowKg=ref['lowCorrelatedEnvelopeM2']*rho*depth*f,correlatedHighKg=ref['highCorrelatedEnvelopeM2']*rho*depth*f,
      conditionalAllIceAt220KToMeltEnergyJ=mass*q_m,conditionalAllIceAt220KToVaporEnergyJ=mass*q_v))
 return dict(scope='research-only-conditional-nearsurface-H-context-no-added-water',inputSha256=hashlib.sha256(raw).hexdigest(),
      dataSource=data['source'],radiusM=R,sourceCoverage=native,remapRuns=runs,scenarios=scenarios)
if __name__=='__main__':print(json.dumps(main(),indent=2,allow_nan=False))
