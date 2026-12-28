#!/usr/bin/env python3
'''Independent optional source-data read. Recompute mean and counts for all 864 8ppd CRISM cells from downloaded numeric VICAR, without importing observers' reader or reduction. Do not copy raw input into release. Usage: python verify-wms.py observations/work observations/crism.json.'''
from pathlib import Path
import hashlib,json,math,re,sys
import numpy as np
work=Path(sys.argv[1]);obsfile=Path(sys.argv[2]);obs=json.loads(obsfile.read_text());rows={(x['Ls0'],x['lat0'],x['lon0E']):x for x in obs['rows']};assert len(rows)==864
err=0;nt=0;nd=0;slices=[]
for ls in range(0,360,10):
 p=work/f'c_{ls:03d}_8ppd.vic';b=p.read_bytes();hdr=b[:256].decode('ascii');off=int(re.search(r'^LBLSIZE=(\d+)',hdr)[1]);assert b"FORMAT='REAL'" in b[:off] and b"REALFMT='RIEEE'" in b[:off];assert len(b)==off+80*2880*4
 arr=np.frombuffer(b,dtype='<f4',offset=off).reshape(80,2880);w=np.cos(np.deg2rad(-50-(np.arange(80)+.5)/8));slices.append(hashlib.sha256(b[off:]).hexdigest())
 for lo in [-60,-55]:
  ly=(-50-lo-5)*8
  for e in range(0,360,30):
   x=rows[ls,lo,e];lx=((e+180)%360)*8;pixels=arr[ly:ly+40,lx:lx+240];valid=(pixels!=-9999)&np.isfinite(pixels);weights=np.broadcast_to(w[ly:ly+40,None],pixels.shape)
   assert ((pixels[valid]>=0)&(pixels[valid]<=1)).all();n=int(valid.sum());assert n==x['nValid'] and x['nSampled']==40*240
   blockMask=valid.reshape(5,8,30,8).any(axis=(1,3));assert blockMask.sum()==x['nSubcells'];nt+=n
   if n:err=max(err,abs(float(np.average(pixels[valid],weights=weights[valid]))-x['pMean']))
   else:assert x['pMean'] is None;nd+=1
assert err<5.1e-9
print(json.dumps(dict(source='ASU 8ppd numeric WMS, 36 layers; locally verified payloads only',species='CRISM CO2 ice, not H2O or density',obsSHA256=hashlib.sha256(obsfile.read_bytes()).hexdigest(),phaseBandsLongitudeCells=864,payloadDigestsConcatenation=hashlib.sha256(''.join(slices).encode()).hexdigest(),validSpatialSamples=nt,noDataCells=nd,maxAbsValueDifference=err),indent=2))
