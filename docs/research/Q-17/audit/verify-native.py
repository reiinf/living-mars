#!/usr/bin/env python3
"""Optional: verify full area processed at original map resolution for four preselected 10-degree Ls periods, not a 36-phase year. Input: work/ crism-full-native.json."""
import json,re,hashlib,sys
from pathlib import Path
import numpy as np
wd=Path(sys.argv[1]);q=Path(sys.argv[2]);ref=json.loads(q.read_text());rows={(r['Ls0'],r['lat0'],r['lon0E']):r for r in ref['rows']};assert len(rows)==96 and ref['nativePPD']==64 and ref['seasons']==[20,80,140,200];err=0;validN=0;nullN=0;pins=[]
pin={(v['Ls0'],v['lon0']):v for v in ref['pins']}
def load(n,w,h):
 b=(wd/n).read_bytes();off=int(re.match(rb'LBLSIZE=(\d+)',b[:64])[1])
 if off<=0 or len(b)!=off+h*w*4 or b"FORMAT='REAL'" not in b[:off] or b"REALFMT='RIEEE'" not in b[:off]:raise ValueError(n+' invalid VICAR')
 return np.frombuffer(b,dtype='<f4',offset=off).reshape(h,w)
for ls in ref['seasons']:
 for xWest in range(-180,180,30):
  entry=pin[ls,xWest];pieces=entry['sourcePieces']
  if len(pieces)==1:
   raw=load(f'whole_{ls:03}_{xWest+180:03}.vic',1920,640)
  else:
   assert len(pieces)==4
   quadrants=[[load(f'tile_{ls:03}_{xWest+180+15*i:03}_{lat}.vic',960,320) for i in range(2)] for lat in [55,60]]
   qs=[x for rr in quadrants for x in rr];assert [hashlib.sha256(v.tobytes()).hexdigest() for v in qs]==[e['dataSHA256'] for e in pieces]
   raw=np.block(quadrants)
  dig=hashlib.sha256(raw.tobytes()).hexdigest();assert dig==entry['dataSHA256'];pins.append(dig)
  for lo in [-60,-55]:
   i=(-50-lo-5)*64;d=raw[i:i+320];area=np.cos(np.deg2rad(lo+5-(np.arange(320)+.5)/64));r=rows[ls,lo,xWest%360];ok=np.isfinite(d)&(d!=-9999);assert ((d[ok]>=0)&(d[ok]<=1)).all();n=int(ok.sum());validN+=n
   assert n==r['nValid'] and r['nSampled']==320*1920 and ok.reshape(5,64,30,64).any(axis=(1,3)).sum()==r['nSubcells']
   if not n:assert r['pMean'] is None;nullN+=1;continue
   weights=np.broadcast_to(area[:,None],d.shape);err=max(err,abs(np.average(d[ok],weights=weights[ok])-r['pMean']))
assert err<5.1e-9
print(json.dumps(dict(source='ASU 64ppd data payload; full sector areas in four fixed seasons, not complete year',obsSHA256=hashlib.sha256(q.read_bytes()).hexdigest(),phaseBandsLongitudeCells=96,digestsOfPayloads=hashlib.sha256(''.join(pins).encode()).hexdigest(),validSpatialSamples=validN,missingCells=nullN,maxAbsValueDifference=float(err)),indent=2))
