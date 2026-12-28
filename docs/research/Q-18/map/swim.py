#!/usr/bin/env python3
"""Read official SWIM2 GeoTIFF *numeric* consistency; exact intersection on spherical raster."""
import argparse,hashlib,io,json,zipfile
from pathlib import Path
from math import pi
import numpy as np
from PIL import Image
HERE=Path(__file__).resolve().parent
R=3396190.
H={'N':('neutron.zip','b1d22a97a0e0795fa7a4623401b1759c64ed4d5415650ec1cc680986827e4b17'),'T':('thermal.zip','d950319d91774fa63f48de078376d4045f43ddef99cd93749d105e18d177038b')}
def read(cache,key):
 name,sha=H[key];data=(cache/name).read_bytes()
 if hashlib.sha256(data).hexdigest()!=sha:raise ValueError(name+' SHA')
 with zipfile.ZipFile(io.BytesIO(data)) as z:
  nm='SWIM2_'+key+'.tif'
  if z.namelist()!=[nm]:raise ValueError('bad archive')
  b=z.read(nm)
 with Image.open(io.BytesIO(b)) as im:
  if im.mode!='F' or im.size!=(7200,2400) or '3396190.0' not in str(im.tag_v2.get(34737)):raise ValueError('bad TIFF CRS or mode')
  dx,dy,_=im.tag_v2[33550];tie=im.tag_v2[33922]
  if tie[:3]!=(0,0,0) or dx<=0 or dy<=0:raise ValueError('nonstandard affine')
  X=np.rad2deg((tie[3]+dx*np.arange(im.width+1))/R)
  Y=np.rad2deg((tie[4]-dy*np.arange(im.height+1))/R)
  # Read contiguous latitude strip and preserve actual cell-edge angles.
  rows=np.flatnonzero((Y[1:]<-50)&(Y[:-1]>-60));a=np.array(im.crop((0,int(rows[0]),im.width,int(rows[-1]+1))),dtype=float)
  y=Y[rows[0]:rows[-1]+2]
  nd=float(im.tag_v2[42113]);mask=np.isfinite(a)&(a>=-1)&(a<=1)
  if np.any(~mask & (np.abs(a-nd)>abs(nd)*1e-6)&np.isfinite(a)):raise ValueError('unexpected nodata encoding')
  return dict(a=a,ok=mask,x=X,y=y,sourceSha=sha,tiffSha=hashlib.sha256(b).hexdigest(),nativeShape=[im.height,im.width],originXY=list(tie[3:5]),stepXY=[dx,-dy],nodata=nd)
def xweights(x,lo,hi,keep):
 w=np.zeros(len(x)-1)
 # Restrict native raster to exactly one full 360deg; no duplicate seam.
 a=np.maximum(x[:-1],keep[0]);b=np.minimum(x[1:],keep[1])
 for k in range(-2,3):w+=np.maximum(0,np.minimum(b,hi+360*k)-np.maximum(a,lo+360*k))*pi/180
 return w
def yweights(y,lo,hi):
 a=np.maximum(y[1:],lo);b=np.minimum(y[:-1],hi)
 return np.where(b>a,np.sin(np.deg2rad(b))-np.sin(np.deg2rad(a)),0.)
def stats(a,w,ok):
 v=a[ok];good=w[ok];h=float(np.sum(good));total=float(w.sum())
 if not h:return {'representedArea':0.,'mean':None,'negativeArea':0.,'zeroArea':0.,'positiveArea':0.,'unitScoreArea':0.}
 return {'representedArea':h,'mean':float(np.sum(v*good)/h),'negativeArea':float(good[v<0].sum()),'zeroArea':float(good[v==0].sum()),'positiveArea':float(good[v>0].sum()),'unitScoreArea':float(good[v==1].sum())}
def merged(parts,A):
 m=sum(p['representedArea'] for p in parts)
 return {'areaFraction':min(1.,m/A),'meanScore':sum((p['mean'] or 0)*p['representedArea'] for p in parts)/m if m else None,**{k+'Fraction':min(1.,sum(p[k] for p in parts)/A) for k in ['negativeArea','zeroArea','positiveArea','unitScoreArea']}}
def run(cache,pq):
 data={k:read(cache,k) for k in H};x=data['N']['x'];y=data['N']['y'];assert np.array_equal(x,data['T']['x']) and np.array_equal(y,data['T']['y'])
 full=[x[-1]-360,x[-1]];alternate=[x[0],x[0]+360]
 assert x[0]<=full[0]<=x[0]+.1
 # Use exact intersections of source raster and 0.5° PQ pixels, not point matching.
 # Outer loop over 20×720 PQ pixels, each extract only local sliver.
 D,T=np.loadtxt(cache/'d_m.ascii'),np.loadtxt(cache/'TI_SI.ascii')
 partD=D[280:300];partT=T[280:300];qok=(partD>=0)&(partD<.79)&(partT>=20)&(partT<=450)
 r=[]
 for s in pq['sectors']:
  lo,hi=s['lat'];e,f=s['lonEast'];sarea=(np.sin(np.deg2rad(hi))-np.sin(np.deg2rad(lo)))*np.deg2rad(f-e)
  Y=yweights(y,lo,hi);X=xweights(x,e,f,full);ww=Y[:,None]*X[None,:]
  W2=Y[:,None]*xweights(x,e,f,alternate)[None,:]
  if abs(ww.sum()-sarea)>3e-13:raise ValueError('area gap')
  # select by support; each score still uses its own native valid raster.
  sums={}
  for k,o in data.items():
   all=merged([stats(o['a'],ww,o['ok']&(ww>0))],sarea)
   other=merged([stats(o['a'],W2,o['ok']&(W2>0))],sarea)
   sums[k]=dict(all=all,alternateSeamMean=other['meanScore'])
  # independently cross-tab N and PQ19 support on exact shared area.
  p={'pq19Supported':[],'pq19Unsupported':[]}
  for i in range(-2*(hi+50),-2*(lo+50)):
   y0=-50-i/2.;wy=yweights(y,y0-.5,y0);iy=np.flatnonzero(wy)
   for j in range(e*2,f*2):
    wx=xweights(x,j/2,(j+1)/2,full);ix=np.flatnonzero(wx)
    w=wy[iy,None]*wx[None,ix];sid='pq19Supported' if qok[i,j] else 'pq19Unsupported'
    l=data['N'];p[sid].append(stats(l['a'][np.ix_(iy,ix)],w,l['ok'][np.ix_(iy,ix)]))
  sums['NByPQ19Support']={k:merged(v,sarea) for k,v in p.items()}
  if abs(sum(v['areaFraction'] for v in sums['NByPQ19Support'].values())-sums['N']['all']['areaFraction'])>1e-12:raise AssertionError('joint area')
  r.append(dict(id=s['id'],lat=s['lat'],lonEast=s['lonEast'],globalAreaFraction=s['globalAreaFraction'],**sums))
 return dict(schema='q18-swim2-numerical-consistency-v1',role='Diagnostic independent N proxy only; T numeric source score only; NO depth or probability conversion',sourceURL='https://swim.psi.edu/SWIM2Products.php',sourceQueries={k:'files[]=C_'+k+':GeoTIFF' for k in H},sourceMetadata={k:{i:v for i,v in o.items() if i not in ('a','ok','x','y')} for k,o in data.items()},nativeExtentDeg=[float(x[0]),float(x[-1]),float(y[-1]),float(y[0])],oneCircuitDeg=list(map(float,full)),alternateOneCircuitDeg=list(map(float,alternate)),sectors=r)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('cache',type=Path);p.add_argument('out',type=Path);a=p.parse_args()
 ans=run(a.cache,json.loads((HERE/'substrate.json').read_text()));a.out.write_text(json.dumps(ans,indent=2,allow_nan=False)+'\n')
