#!/usr/bin/env python3
"""Numerical interval extraction only; does not redistribute article text or artwork. Requires PyMuPDF, NumPy; run with the pinned publisher PDF as sole argument."""
import argparse, csv, hashlib, json, os, sys
from pathlib import Path
import fitz, numpy as np
HERE=Path(__file__).resolve().parent
ARTICLE='https://api-digital.inta.es/api/core/bitstreams/c64568f7-2f03-4948-a3ec-fbdbd7c5de06/content'
PDF_SHA='cff922e2022fd3c0534d9a1fc98fe0bf10062efe469af8b805d88f91ca885e52'
# Paper p.15 figure 10 (top plot). Axes boundaries from calibrated PDF plot lines;
# horizontal: Ls 0..180 deg; vertical: LMST 24..0 h; color bar 60+..15 W/m².
SCALE=5; X0=67.2;X1=232.2;YT=97.95;YB=200.15

def paper(path):
 if hashlib.sha256(path.read_bytes()).hexdigest()!=PDF_SHA:raise ValueError('Different article rendition; figure coordinates not interchangeable')
 doc=fitz.open(path); pix=doc[14].get_pixmap(matrix=fitz.Matrix(SCALE,SCALE));a=np.frombuffer(pix.samples,dtype=np.uint8).reshape((pix.height,pix.width,3)).astype(float)
 # Average interior of bar; remove fine horizontal tick on its edge. Exclude clipping ends.
 levels=np.linspace(15.7,59.3,219); bar=[]
 for w in levels:
  yp=round((YB-(w-15)/45*(YB-YT))*SCALE);bar.append(np.median(a[yp,round(238.5*SCALE):round(242.5*SCALE)],axis=0))
 bar=np.array(bar)
 def color(col):
  # Skip blank and axis gray. Don't invent values in a large white no-observation patch.
  if max(col)-min(col)<22 or min(col)>210:return None
  d=np.sqrt(np.sum((bar-col[None,:])**2,axis=1)); j=d.argmin();return float(levels[j]) if d[j]<=32 else None
 def hours(lslo,lshi):
  out=[]
  for n in range(48):
   t=(n+.5)/2;ls=lslo+(lshi-lslo)*t/24
   # ±0.60 deg (~1.4 sol) explicitly season-local, not exact-time observations.
   x=round((X0+(X1-X0)*ls/180)*SCALE); dx=round((X1-X0)*.6/180*SCALE)
   y=round((YB-(YB-YT)*t/24)*SCALE); dy=round((YB-YT)*.23/24*SCALE)
   # Do not sample the rasterized axes or JPEG boundary. Same 0.8-pt margin throughout.
   ys=[yy for yy in range(y-dy,y+dy+1) if YT*SCALE+4<yy<YB*SCALE-4]
   vals=[v for yy in ys for xx in range(x-dx,x+dx+1) if (v:=color(a[yy,xx])) is not None];npx=len(ys)*(2*dx+1)
   if len(vals)<npx*.5:out.append(None);continue
   low=float(np.min(vals))-1.5;hi=float(np.max(vals))+1.5
   out.append([round(t,3),round((low+hi)/2,3),round(low,3),round(hi,3),len(vals),npx])
  return out
 # Independent plotting geometry: figure 8c on p.13. Red vector '+' centers sorted
 # into min/mean/max by matching solar longitude (<0.18°); no skin or upwelling panel read.
 extrema=[]
 for dr in doc[12].get_drawings():
  if not (dr['color'] and dr['color'][0]>.7 and dr['color'][1]<.2 and 235<dr['rect'].x0<360 and dr['rect'].x1<360 and dr['rect'].y0>=224.89 and dr['rect'].y1<=313.45):continue
  for edge in dr['items']:
   if edge[0]!='l':continue
   v,u=edge[1:];
   if abs(u.y-v.y)>.01 or abs(abs(u.x-v.x)-1.414)>.04:continue
   x=(v.x+u.x)/2;extrema.append(((x-235.81082)/(358.23083-235.81082)*180,(313.44211-v.y)/(313.44211-224.89714)*100))
 def fig8(lo,hi):
  vals=[v for l,v in extrema if lo-.3<=l<=hi+.3];return {'count':len(vals),'minW':round(min(vals),2),'maxW':round(max(vals),2)} if vals else {'count':0}
 return hours,fig8

def main():
 ap=argparse.ArgumentParser();ap.add_argument('paper',type=Path);ap.add_argument('--ls',default=HERE/'seasons.json',type=Path);args=ap.parse_args();hours,fig8=paper(args.paper);seasons=json.loads(args.ls.read_text());out={}
 for sol,(lo,hi) in seasons.items():out[sol]={'startLsDeg':lo,'stopLsDeg':hi,'radW':hours(lo,hi),'figure8Extrema':fig8(lo,hi)}
 (HERE/'published-envelope.json').write_text(json.dumps({'schema':1,'paper':ARTICLE,'sha256':PDF_SHA,'units':['LMSTHour','midEnvelopeWm2','minEnvelopeWm2','maxEnvelopeWm2','validPixelSamples','attemptedPixelSamples'],'sols':out},separators=(',',':'))+'\n')
if __name__=='__main__':main()
