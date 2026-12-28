#!/usr/bin/env python3
"""Aggregate primary PQ19 depth/TI maps, no redistribution of raw data.
Fetch from CaltechDATA DOI 10.22002/D1.1316, use exact MD5. All rights reserved:
retain only small derived area-weighted aggregate quantities.
"""
import json,sys,hashlib
from pathlib import Path
import numpy as np
p=Path(sys.argv[1])
expected={'d_m.ascii':'080dd616a822fa74f20f4c923a1d79f1','TI_SI.ascii':'267810eb52f6c053dd2adefe4dc2010a','Lat.ascii':'9b70d4b2f0297594ce7e02494cf8564b','Lon.ascii':'c60b8ff5f8b0bc603c92967862ad7431','Notes.txt':'931c03a665d02755470be11becf7841b'}
hashes={}
for f,md in expected.items():
 b=(p/f).read_bytes();assert hashlib.md5(b).hexdigest()==md,f;hashes[f]={'md5':md,'sha256':hashlib.sha256(b).hexdigest()}
d,ti,lat,lon=[np.loadtxt(p/f) for f in ('d_m.ascii','TI_SI.ascii','Lat.ascii','Lon.ascii')]
assert d.shape==ti.shape==(360,720) and lat.shape==(360,) and lon.shape==(720,)
assert np.allclose(lat,np.arange(89.75,-90,-.5)) and np.allclose(lon,np.arange(.25,360,.5))
# Exact spherical grid-cell weights, equal longitude width. Censored depths near
# upper .8m retrieval bound excluded from physical substitution, not no-ice.
strict=(d>=0)&(d<.79)&(ti>=20)&(ti<=450)
db=np.array([0,.05,.1,.2,.4,.6,.79])
ib=np.array([20,150,225,300,450.0001])
def q(v,w,ps=[.1,.5,.9]):
 i=np.argsort(v);x=v[i];c=np.cumsum(w[i]);return [float(np.interp(j*c[-1],c,x)) for j in ps]
rows=[]
for lo in list(range(-90,-50,5))+list(range(50,90,5)):
 m=(lat>=lo)&(lat<lo+5);z=d[m];t=ti[m];ok=strict[m]
 w0=np.sin(np.deg2rad(lat[m]+.25))-np.sin(np.deg2rad(lat[m]-.25));w=np.broadcast_to(w0[:,None],z.shape);total=w.sum()
 both=(z>=0)&(t>0);bins=[]
 for i in range(len(db)-1):
  for j in range(len(ib)-1):
   a=ok&(z>=db[i])&(z<db[i+1])&(t>=ib[j])&(t<ib[j+1])
   if not np.any(a):continue
   f=w[a].sum()
   bins.append({'areaFraction':float(f/total),'depthM':float(np.sum(w[a]*z[a])/f),'upperInertia':float(np.sum(w[a]*t[a])/f),'n':int(a.sum())})
 r={'lo':lo,'hi':lo+5,'bandAreaFraction':float((np.sin(np.deg2rad(lo+5))-np.sin(np.deg2rad(lo)))/2),'supportFraction':float(w[ok].sum()/total),'censoredFraction':float(w[both&~ok].sum()/total),'unknownFraction':float(w[~both].sum()/total),'cells':int(ok.sum()),'bins':bins}
 if np.any(ok):r.update({'depthQuantilesM':q(z[ok],w[ok]),'inertiaQuantiles':q(t[ok],w[ok])})
 rows.append(r)
i=np.argmin(abs(lat-68.22));j=np.argmin(abs(lon-234.25))
out={'sourceDOI':'10.22002/D1.1316','paper':'10.1029/2019GL083947','sha256':hashes,'sourceURL':'https://data.caltech.edu/records/ym7fc-x0r93','licenseNote':'Notes.txt Copyright 2019 All rights reserved. Raw excluded. Derived aggregate quantiles/means only.','method':'Coordinates descending latitude ascending east longitude verified. Joint area weighted depth and TI bins fixed before calculation: d=0,.05,.10,.20,.40,.60,.79m, I=20,150,225,300,450. No-data -32768 and depth near upper 0.8m retrieval bound remain fallback. Aggregate common support no extrapolation. Mixed retrieval is conditional two-layer model, not direct excavation.','bands':rows,'phoenix':{'coordinates':[float(lat[i]),float(lon[j])],'nearestDepthM':float(d[i,j]),'nearestTI':float(ti[i,j]),'nineCellDepthRangeM':[float(np.min(d[i-1:i+2,j-1:j+2])),float(np.max(d[i-1:i+2,j-1:j+2]))],'nineCellTIRange':[float(np.min(ti[i-1:i+2,j-1:j+2])),float(np.max(ti[i-1:i+2,j-1:j+2]))],'independentInSituDepthMeanM':.046,'independentTECPk':.085,'independentTECPcv':1.05e6,'sources':['10.1029/2009JE003417','10.1029/2009JE003420']}}
print(json.dumps(out,indent=2))
