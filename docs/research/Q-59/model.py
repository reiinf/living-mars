"""Research-only terrain-aware hydrostatic reference: finite dry atmosphere.
Actual Q46 MOLA and Q53-compatible sphere; no IX state change or dynamics.
"""
from pathlib import Path
import math, json, numpy as np, importlib.util,sys,hashlib
from scipy.spatial import cKDTree
P=Path(__file__).resolve().parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q53=load('q59_q53',P.parent/'Q-53/remap.py')
hips=load('q59_hypsometry',P.parent/'Q-46/hypsometry/model.py')
b,z,rowarea=hips.load()
snap=json.loads((P/'snapshot.json').read_text())
assert hashlib.sha256(b).hexdigest()==snap['molaSha256']
R=hips.R;A=4*np.pi*R**2;g=3.71;Rgas=8.31446261815324/(snap['dryMeanMolarMass']/1000)
Pbar=snap['pressurePa'];M=Pbar/g*A
Z=-10000+125*z.astype(float)
pixelArea=rowarea[:,None]
temps=(210.,snap['tempC']+273.15,285.)
scale=np.array([Rgas*T/g for T in temps])
def fit_reference(T,mean_pressure,heights,area):
 if not math.isfinite(T) or T<=0 or not math.isfinite(mean_pressure) or mean_pressure<0:raise ValueError('T/P')
 heights,area=np.broadcast_arrays(heights,area)
 if not np.all(np.isfinite(heights)) or not np.all(np.isfinite(area)) or np.any(area<=0):raise ValueError('area/topography')
 H=Rgas*T/g;w=np.exp(-heights/H)
 if not np.all(np.isfinite(w)&(w>0)):raise ValueError('isothermal geometry outside range')
 ref=mean_pressure*np.sum(area,dtype=np.longdouble)/np.sum(area*w,dtype=np.longdouble)
 return float(ref),w
def source_result(T):
 pref,w=fit_reference(T,Pbar,Z,pixelArea)
 H=Rgas*T/g;p=pref*w
 # normalized once from specified total weight; not dynamic rescaling of states.
 total=float(np.sum(pixelArea*p/g,dtype=np.longdouble))
 bias=float(np.sum(pixelArea*(Pbar*w)/g,dtype=np.longdouble)/M-1)
 return dict(TK=T,Hm=H,referenceSeaLevelPa=pref,weightedMeanPa=total*g/A,
             pressureMinPa=float(p.min()),pressureMaxPa=float(p.max()),massKg=total,
             globalMassResidualRelative=total/M-1,naiveRefEqualsMeanMassBiasRelative=bias,
             quantizationOnlyRelativeFactor=[math.exp(-125/H),math.exp(125/H)],
             siteComparisons=[dict(id=s['id'],coarseHeightM=s['coarseBilinearHeightM'],
                 referencePa=pref*math.exp(-s['coarseBilinearHeightM']/H),IXLocalAirPa=s['modelLocalAirPa'],
                 diagnosticRelative=(pref*math.exp(-s['coarseBilinearHeightM']/H)/s['modelLocalAirPa']-1)) for s in snap['sites']])
def remap(level,sub):
 m=q53.geo.Mesh(level,R);tree=cKDTree(m.xyz);vec=q53.inward(m)
 nlat,nlon=360*sub,720*sub
 lons=np.deg2rad(-180+(np.arange(nlon)+.5)*360/nlon);c=np.cos(lons);s=np.sin(lons)
 areas=q53.area_rows(nlat,nlon);out=np.zeros((3+len(temps),m.n))
 for j in range(nlat):
  lat=np.deg2rad(90-(j+.5)*180/nlat);pts=np.column_stack((np.cos(lat)*c,np.cos(lat)*s,np.full(nlon,np.sin(lat))))
  dest=q53.locate(pts,m,tree,vec);h=Z[j//sub,np.arange(nlon)//sub]
  vals=np.column_stack((np.ones(nlon),h,h*h,np.exp(-h[:,None]/scale[None,:])))*areas[j]
  out+=np.array([np.bincount(dest,weights=vals[:,k],minlength=m.n) for k in range(vals.shape[1])])
 B,TZ,TZ2=out[:3]
 zmean=TZ/B
 variance=np.maximum(0,TZ2/B-zmean*zmean)
 refs=np.array([source_result(T)['referenceSeaLevelPa'] for T in temps])
 mass_per_area=out[3:]*refs[:,None]/(m.area[None,:]*g)
 # Alternative from mean elevation with same stock solved independently, compare spatial error.
 alt=np.array([fit_reference(T,Pbar,zmean,m.area)[0]*np.exp(-zmean/H)/g for T,H in zip(temps,scale)])
 assert np.max(abs(mass_per_area @ m.area/M-1))<2e-13
 return dict(cells=m.n,sub=sub,meanAreaMismatch=float(np.sum(abs(B-m.area))/A),
  maxAreaMismatch=float(np.max(abs(B/m.area-1))),globalMeanElevationM=float(np.sum(TZ)/A),
  maxSubcellElevationStdM=float(np.sqrt(variance).max()),
  massExactResidualRelative=(mass_per_area @ m.area/M-1).tolist(),
  meanElevationApproxMassResidualRelative=(alt@m.area/M-1).tolist(),
  meanElevationVsSubgridL1Relative=(np.sum(abs(alt-mass_per_area)*m.area,axis=1)/M).tolist(),
  xyz=m.xyz,meshArea=m.area,quadratureArea=B,elevationMean=zmean,elevationStd=np.sqrt(variance),
  dryMassKgM2=mass_per_area,dryMassMeanElevationApproxKgM2=alt)
def main():
 sources=[source_result(t) for t in temps]
 runs=[]
 for lv in (2,3):
  old=None
  for sub in (1,2,4):
   r=remap(lv,sub)
   if old:
    r['L1MassChangeRelative']= (np.sum(abs(r['dryMassKgM2']-old['dryMassKgM2'])*r['meshArea'],axis=1)/M).tolist()
   if sub==4:
    np.savez_compressed(P/f'terrain-{r["cells"]}.npz',**{k:v for k,v in r.items() if isinstance(v,np.ndarray)},temperatureK=temps)
   old=r
   runs.append({k:v for k,v in r.items() if not isinstance(v,np.ndarray)})
 return dict(scope='conditional dry isothermal hydrostatic initialization, no atmospheric transport or canonical update',snapshotUTC=snap['utc'],inputSha256=snap['molaSha256'],
    dryMolarMassGmol=snap['dryMeanMolarMass'],dryR=Rgas,gravity=g,radiusM=R,areaM2=A,finiteDryMassKg=M,globalMeanDryWeightPa=Pbar,
    sourceGrid=sources,remapRuns=runs)
if __name__=='__main__':print(json.dumps(main(),indent=2,allow_nan=False))
