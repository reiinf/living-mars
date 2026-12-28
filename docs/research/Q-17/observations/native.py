#!/usr/bin/env python3
'''Complete 64 ppd WMS numeric original-grid checks. Chunks are fixed geographic half-belts; 4 blind seasons preselected for resolution sensitivity. Never ship primary image payloads.'''
from pathlib import Path
import argparse, concurrent.futures as C, time, urllib.error
import numpy as np
from get import sha
from get import H, LAY, mapurl, fetch
from crism import vic,pixel_stats,writej
NW=30

def one(d,ls,start,PPD=64):
 box=[start,-60,start+NW,-50];w=NW*PPD;h=10*PPD;url=mapurl(LAY.format(ls,ls+10),box,w,h);p=d/f'whole_{ls:03}_{start+180:03}.vic';pieces=[]
 try:
  # Opportunistically use an entire pre-checked 30° rectangle. Truncated HTTP bodies never count as no data.
  a,hsh=vic(p,w,h);pieces=[dict(url=url,dataSHA256=hsh)]
 except (OSError,ValueError,TypeError,AssertionError):
  # Registered same geographic extent on an exactly congruent pixel lattice, low-memory crops.
  a=np.empty((h,w),np.float32)
  for iy,latbot in enumerate((-55,-60)):
   for ix in range(2):
    lo=start+15*ix;bb=[lo,latbot,lo+15,latbot+5];u=mapurl(LAY.format(ls,ls+10),bb,15*PPD,5*PPD);fp=fetch(d,f'tile_{ls:03}_{lo+180:03}_{abs(latbot)}.vic',u,b'LBLSIZE');t,st=vic(fp,15*PPD,5*PPD);a[iy*5*PPD:(iy+1)*5*PPD,ix*15*PPD:(ix+1)*15*PPD]=t;pieces.append(dict(url=u,dataSHA256=st))
  hsh=sha(a.astype('<f4').tobytes())
 rows=[]
 for lat in (-60,-55):
  y=(-50-(lat+5))*PPD; r=pixel_stats(a[y:y+5*PPD],lat+5,PPD); e=start%360;rows.append(dict(lat0=lat,lat1=lat+5,lon0E=e,lon1E=e+30,Ls0=ls,Ls1=ls+10,localHour=15,**r))
 return dict(nominalURL=url,Ls0=ls,lon0=start,dataSHA256=hsh,sourcePieces=pieces),rows

def run(d,seasons,jobs):
 ans=[]; errors=[]
 def task(x):
  try:return one(d,*x)
  except Exception as e:return (x,repr(e))
 with C.ThreadPoolExecutor(jobs) as pool:
  for x in pool.map(task,[(ls,lo) for ls in seasons for lo in range(-180,180,NW)]):
   if isinstance(x[0],tuple):errors.append(x);print('UNAVAILABLE',x,flush=True)
   else:ans.append(x); print('ok',x[0]['Ls0'],x[0]['lon0'],flush=True)
 if errors:raise ValueError(f'{len(errors)} missing queries: {errors[:2]}')
 return dict(nativePPD=64,seasons=list(seasons),scope='Full spatial support at native CRISM BPM nominal 64 ppd. Numeric WMS raster in the published display projection (not raw unwarped spectral detector pixels). 4 fixed 10-degree Ls bins chosen before scores: Ls20,80,140,200. 1° block coverage criterion remains identical to broad 36 season 8ppd run.',pins=[a for a,_ in ans],rows=[t for _,rr in ans for t in rr])
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--work',type=Path,default=H/'work');p.add_argument('--seasons',default='20,80,140,200');p.add_argument('--jobs',type=int,default=3);p.add_argument('--out',type=Path,default=H/'crism-full-native.json');z=p.parse_args();seasons=list(range(0,360,10)) if z.seasons=='all' else [int(v) for v in z.seasons.split(',')];out=run(z.work,seasons,z.jobs);writej(z.out,out)
