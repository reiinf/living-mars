#!/usr/bin/env python3
"""Independent coordinate/byte audit (does not import the atlas builder).
Usage: python atlas-source.py checkout/assets/regional-atlas raw-cache
Raw-cache is optional for routine JS audit; download documented ranges separately.
"""
import sys, json, hashlib, re, math
from pathlib import Path
import numpy as np
from PIL import Image
assets, cache=map(Path,sys.argv[1:]);m=json.loads((assets/'manifest.json').read_text());sha=lambda x:hashlib.sha256(x.read_bytes()).hexdigest()
Image.MAX_IMAGE_PIXELS=250_000_000
im=Image.open(cache/'viking.jpg').convert('RGB');assert hashlib.sha1((cache/'viking.jpg').read_bytes()).hexdigest()==m['viking']['sha1']
# Infer each original tile's coordinate origin from its signed PDS label, not filename/manifest bounds.
raw=[];records=[]
for s in m['sites']:
  for p in s['products']:
    name=Path(p['label']).stem;l=cache/(name+'.lbl');label=l.read_text();f=cache/f"{name}-{p['sourceRows'][0]}-{p['sourceRows'][1]}.bin"
    assert sha(l)==p['labelSha256'] and sha(f)==p['rangeSha256'];assert f.stat().st_size==p['bytes']
    n=lambda k:float(re.search(r'^\s*'+k+r'\s*=\s*(-?[\d.]+)',label,re.M).group(1));assert '"EAST"' in label and '"PLANETOCENTRIC"' in label and 'MSB_INTEGER' in label
    top,west,pp=n('MAXIMUM_LATITUDE'),n('WESTERNMOST_LONGITUDE'),n('MAP_RESOLUTION');assert n('RECORD_BYTES')==23040 and n('LINE_SAMPLES')==11520 and pp==128
    data=np.memmap(f,dtype='>i2',mode='r',shape=(p['sourceRows'][1]-p['sourceRows'][0],11520));raw.append((top,west,p['sourceRows'][0],p['sourceRows'][1],data))
    records.append(name)
def get(lat,lon):
  for top,west,start,end,data in raw:
    col=math.floor((lon%360-west)*128);row=math.floor((top-lat)*128)
    if 0<=col<11520 and start<=row<end:return float(data[row-start,col])
  raise ValueError((lat,lon))
# Average source by geographical area in the 512-cell footprint, independent of PIL resizing.
def mean_geo(b,i,j):
  n=512;x0=b['west']+i*(b['east']-b['west'])/n;x1=b['west']+(i+1)*(b['east']-b['west'])/n
  y1=b['north']-j*(b['north']-b['south'])/n;y0=b['north']-(j+1)*(b['north']-b['south'])/n
  vals=[];w=[]
  for rr in range(math.floor(y0*128+1e-8),math.ceil(y1*128-1e-8)):
    wy=min(y1,(rr+1)/128)-max(y0,rr/128)
    for cc in range(math.floor(x0*128+1e-8),math.ceil(x1*128-1e-8)):
      wx=min(x1,(cc+1)/128)-max(x0,cc/128)
      vals.append(get((rr+.5)/128,(cc+.5)/128));w.append(wx*wy)
  return np.average(vals,weights=w),min(vals),max(vals)
summary={}
for s in m['sites']:
  key=s['id'];b=s['bounds'];g=np.fromfile(assets/(key+'-mola.bin'),dtype='<i2').reshape((512,512));assert list(map(int,(g.min(),g.max())))==s['rangeM']
  for name,z in s['files'].items():assert sha(assets/name)==z['sha256']
  errors=[];samples=[]
  for i in [3,53,128,255,256,389,507]:
    for j in [3,54,127,254,257,358,508]:
      h,lo,hi=mean_geo(b,i,j);errors.append(float(g[j,i]-h));samples.append((int(g[j,i]),h,lo,hi))
  # Resampling rounds/crops source columns twice and takes an unweighted BOX, not exact area. Require same local patch rather than identical interpolation.
  assert np.sqrt(np.mean(np.square(errors)))<100
  # Confirm overview in same east-positive frame by source area-color sampling.
  a=np.array(Image.open(assets/(key+'-viking.webp')).convert('RGB')).astype(float);v=s['overviewBounds'];rgb=[]
  for i in [100,350,600,850,1100]:
    for j in [100,350,600,850,1100]:
      lon=v['west']+(i+.5)/1200*(v['east']-v['west']);lat=v['north']-(j+.5)/1200*(v['north']-v['south']);u=round((lon+180)/360*im.width);w=round((90-lat)/180*im.height)
      rgb.extend(a[j-2:j+3,i-2:i+3].mean((0,1))-np.array(im.crop((u-5,w-5,u+6,w+6))).mean((0,1)))
  assert np.sqrt(np.mean(np.square(rgb)))<15
  # Independent center from raw cell, no interpolated probe.
  local=get(s['lat'],s['lon']);center=int(g[256,256]);summary[key]={'rawCenterM':local,'gridCenterM':center,'gridSpotCount':len(errors),'gridAreaMeanRMSE_M':float(np.sqrt(np.mean(np.square(errors)))),'gridAreaMeanMaxAbsM':float(max(abs(x) for x in errors)),'vikingSpotCount':25,'vikingRGBRMSE':float(np.sqrt(np.mean(np.square(rgb))))}
  print(key,summary[key],file=sys.stderr)
print(json.dumps({'tiles':records,'samples':summary,'context':'Fixed measured elevation and photo, not model epoch water/impact or actual high precision slopes'},indent=2))
