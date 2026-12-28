#!/usr/bin/env python3
"""Independent 24-sector reduction of original PQ19 co-retrieved d/TI, conditional joint areas."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from math import sin,radians
HERE=Path(__file__).resolve().parent
D=[0,.05,.1,.2,.4,.6,.79]
I=[20,150,225,300,450.0001]
THRESH=[.03,.06,.12,.30,.50]
FILES=['d_m.ascii','TI_SI.ascii','Lat.ascii','Lon.ascii','Notes.txt']
def q(v,w):
 if not len(v):return None
 z=np.argsort(v);x=v[z];cw=np.cumsum(w[z])
 return list(map(float,np.interp([.1*cw[-1],.5*cw[-1],.9*cw[-1]],cw,x)))
def summary(d,t,w):
 w=np.broadcast_to(w,d.shape);total=w.sum()
 both=(d>=0)&(t>0)
 good=both&(d<.79)&(t>=20)&(t<=450)
 if (d[both]>0.80001).any():raise ValueError('depth exceeds retrieval bound')
 weights=lambda ok:float(w[ok].sum()/total)
 a=weights(good)
 row={'supportFraction':a,'censoredFraction':weights(both&~good),'unknownFraction':weights(~both),'cells':int(good.sum()),'bins':[],'depthQuantilesM':q(d[good],w[good]),'upperInertiaQuantiles':q(t[good],w[good]),'depthMeanM':float(np.sum(w[good]*d[good])/w[good].sum()) if a else None,'upperInertiaMean':float(np.sum(w[good]*t[good])/w[good].sum()) if a else None}
 for x,y in zip(D,D[1:]):
  for c,e in zip(I,I[1:]):
   mask=good&(d>=x)&(d<y)&(t>=c)&(t<e);wi=w[mask].sum()
   if wi>0:row['bins'].append(dict(depthM=float(np.sum(w[mask]*d[mask])/wi),upperInertia=float(np.sum(w[mask]*t[mask])/wi),areaFraction=float(wi/total),n=int(mask.sum()),depthEdgesM=[x,y],inertiaEdges=[c,e]))
 row['depthThresholds']={str(x):{'validAreaBelowFraction':weights(good&(d<x)), 'withinValidAreaFraction':weights(good&(d<x))/a if a else None} for x in THRESH}
 row['validButWeakDepthAbove50cmFraction']=weights(good&(d>=.5))
 # Do not constrain unsupported depth even where the preferred inversion returns no data.
 row['nearUpperBoundFraction']=weights(both&(d>=.79))
 if abs(sum(b['areaFraction'] for b in row['bins'])-a)>1e-12:raise AssertionError('joint bins')
 return row
def run(repo,cache):
 prior=json.loads((repo/'docs/research/Q-16/energy/map.json').read_text())
 for f in FILES:
  b=(cache/f).read_bytes()
  if hashlib.md5(b).hexdigest()!=prior['sha256'][f]['md5'] or hashlib.sha256(b).hexdigest()!=prior['sha256'][f]['sha256']:raise ValueError('source check '+f)
 d,t,lat,lon=[np.loadtxt(cache/f) for f in FILES[:4]]
 assert d.shape==t.shape==(360,720) and lat.shape==(360,) and lon.shape==(720,)
 assert np.allclose(lat,np.arange(89.75,-90,-.5)) and np.allclose(lon,np.arange(.25,360,.5))
 base=json.loads((repo/'docs/research/Q-17/map/sectors.json').read_text())
 rows=[];bands=[]
 for lo in [-60,-55]:
  latmask=(lat>=lo)&(lat<lo+5);z=d[latmask];r=t[latmask]
  w=(np.sin(np.deg2rad(lat[latmask]+.25))-np.sin(np.deg2rad(lat[latmask]-.25)))[:,None]
  wb=(sin(radians(lo+5))-sin(radians(lo)))/2
  band=summary(z,r,w);old=next(b for b in prior['bands'] if b['lo']==lo)
  for k in ('supportFraction','censoredFraction','unknownFraction'):
   if abs(old[k]-band[k])>1e-12:raise ValueError('Q16 band mismatch '+k)
  bb={k:v for k,v in band.items() if k!='bins'}
  bands.append(dict(lat=[lo,lo+5],globalAreaFraction=wb,**bb))
  for east in range(0,360,30):
   mask=(lon>=east)&(lon<east+30);s=summary(z[:,mask],r[:,mask],w)
   src=next(k for k in base['sectors'] if k['lat']==[lo,lo+5] and k['lonEast']==[east,east+30])
   rows.append(dict(id=src['id'],bandIndex=src['bandIndex'],lat=src['lat'],lonEast=src['lonEast'],globalAreaFraction=src['globalAreaFraction'],pq19=s,q17NightTES={'upperApparentMean':src['thermalInertia'],'coverage':src['thermalInertiaCoverage']},dryVeneerDepthM=None,iceTableInference='conditional model, not direct detection or a constraint on high-inertia veneer'))
  for k in ('supportFraction','censoredFraction','unknownFraction'):
   if abs(sum(s['pq19'][k] for s in rows[-12:])/12-band[k])>1e-12:raise ValueError('sector closure')
 return dict(schema='q18-sector-substrate-v1',parentCommit='91337681219bddf02c92e4769820753b45eaf316',sourceDOI='10.22002/D1.1316',sourceHashes=prior['sha256'],definition='Areas are horizontal-area fractions of full sector. Valid d≥0,d<.79m and 20≤I≤450; near bound and excluded, unknown distinct. Thresholds not fractions of total physical ice; Q17 dry veneer remains unmeasured.',depthEdgesM=D,upperInertiaEdges=I,bands=bands,sectors=rows)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('repository',type=Path);p.add_argument('cache',type=Path);p.add_argument('out',type=Path);a=p.parse_args()
 a.out.write_text(json.dumps(run(a.repository,a.cache),indent=2,ensure_ascii=False,allow_nan=False)+'\n')
