#!/usr/bin/env python3
"""Sample 3 exact coordinate pairs in the Q18 numeric input files; don't infer 1m properties."""
import json,io,zipfile,hashlib,math,argparse
from pathlib import Path

def sha(b):return hashlib.sha256(b).hexdigest()
def pq_index(lat,lon):
 if not -90<lat<90:raise ValueError('unsupported poles')
 return math.floor(2*(90-lat)),math.floor(2*(lon%360))%720
def pq_val(d,t):
 if d==-32768 or t==-32768:return 'no inversion',None,None
 if d>=.79:return 'upper-bound/censored',None,None
 if not (0<=d<.79 and 20<=t<=450):return 'outside Q18 bounds',None,None
 return 'retrieved (model, not excavation)',float(d),float(t)
def sw_value(x,nd):
 if not math.isfinite(x) or abs(x-nd)<=abs(nd)*1e-6:return None
 if not -1<=x<=1:raise ValueError('unknown SWIM score')
 return x
def sampleq(repo,cache,viii):
 import numpy as np
 from PIL import Image
 sm=json.loads((repo/'docs/research/Q-18/map/sources.json').read_text())['files']
 def get(name):
  b=(cache/name).read_bytes()
  if sha(b)!=sm[name]['sha256']:raise ValueError('source hash: '+name)
  return b
 d,t,lat,lon=[np.loadtxt(io.BytesIO(get(q))) for q in ['d_m.ascii','TI_SI.ascii','Lat.ascii','Lon.ascii']]; get('Notes.txt')
 assert d.shape==t.shape==(360,720) and np.allclose(lat,np.arange(89.75,-90,-.5)) and np.allclose(lon,np.arange(.25,360,.5))
 r={'schema':'q20-site-geography-v1','sha256':{k:v['sha256'] for k,v in sm.items()},'Piqueux':'0.5° square pixels; center identified from actual Lat/Lon. Half-open eastern/southern pixel on exact boundaries; adjacent 3×3 count for robustness, not area statistics.',
 'SWIM':'Project lon/lat on GeoTIFF Mars 2000 sphere, north-up Plate Carrée true origin/affine. Scores in [-1,1] are consistency diagnostics of their input, not measured 1-m burial depths or water probability. NoData != zero. 3×3 ranges are native adjacent pixels, NOT footprints of neutron detector.',
 'rows':[]}
 for s in viii['sites']:
  i,j=pq_index(s['lat'],s['lon']); box=[pq_val(d[i+dy,(j+dx)%720],t[i+dy,(j+dx)%720]) for dy in [-1,0,1] for dx in [-1,0,1]]
  tag,z,ti=box[4];good=[x[1] for x in box if x[1] is not None]
  r['rows'].append({'id':s['id'],'latLon':[s['lat'],s['lon']], 'pq19':dict(row=i,col=j,centerLatLonE=[float(lat[i]),float(lon[j])],status=tag,proxyDepthM=z,proxyUpperInertia=ti,neighborSupportOf9=len(good),neighborDepthRangeM=[min(good),max(good)] if good else None,
   halfDegreeLonBoundary=math.isclose((s['lon']%360)*2,round((s['lon']%360)*2),abs_tol=1e-10,rel_tol=0)),
   'SWIM2':{},'siteTransfer':dict(measuredIceInventoryKg=None,burialDepthM=None,frontTemperatureK=None,connectedPorosity=None,tortuosity=None,poreThroatRadiusM=None,inSituD_m2_s=None,fluxKgM2s=None)})
 for key,name in [('N','neutron.zip'),('T','thermal.zip')]:
  with zipfile.ZipFile(io.BytesIO(get(name))) as zp:
   if zp.namelist()!=[sm[name]['expectedTIFF']]:raise ValueError(name)
   tif=zp.read(zp.namelist()[0])
  if sha(tif)!=sm[name]['tiffSHA256']:raise ValueError('TIFF hash')
  with Image.open(io.BytesIO(tif)) as im:
   assert im.size==(7200,2400) and im.mode=='F' and '3396190.0' in str(im.tag_v2[34737])
   dx,dy,_=im.tag_v2[33550];tie=im.tag_v2[33922];nd=float(im.tag_v2[42113]);R=3396190.
   assert tuple(tie[:3])==(0,0,0) and dx>0 and dy>0
   for rec in r['rows']:
    lat,lon=rec['latLon']; X=R*math.radians((lon+180)%360-180);Y=R*math.radians(lat)
    j=math.floor((X-tie[3])/dx);i=math.floor((tie[4]-Y)/dy)
    assert 1<=i<im.height-1 and 1<=j<im.width-1
    v=sw_value(float(im.getpixel((j,i))),nd);ns=[sw_value(float(p),nd) for p in np.array(im.crop((j-1,i-1,j+2,i+2))).flat];gs=[p for p in ns if p is not None]
    rec['SWIM2'][key]={'row':i,'col':j,'centerLatLon':[math.degrees((tie[4]-(i+.5)*dy)/R),math.degrees((tie[3]+(j+.5)*dx)/R)],'score':v,'validOf9':len(gs),'neighborRange':[min(gs),max(gs)] if gs else None}
 return r
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('repo',type=Path);p.add_argument('cache',type=Path);p.add_argument('viii',type=Path);p.add_argument('out',type=Path);a=p.parse_args()
 a.out.write_text(json.dumps(sampleq(a.repo,a.cache,json.loads(a.viii.read_text())),indent=2,allow_nan=False)+'\n')
