#!/usr/bin/env python3
"""Independent Phoenix geometric solar elevation over observed 20 minute bins, not atmospheric forcing."""
import argparse,csv,json,math
from pathlib import Path
import numpy as np
from phoenix import hours,stats
def calc(rows,index):
 # Use source index orbit Ls and true start time. Linear interpolation in short campaign is timing only.
 src=[(int(r['FILE_NAME'][2:5])+hours(r['LOCAL_TRUE_SOLAR_TIME'])/24,float(r['Ls']))for r in index if 'RML' in r['FILE_NAME'] and 49<=int(r['FILE_NAME'][2:5])<=119]
 src.sort();xx,yy=map(np.asarray,zip(*src));la=math.radians(68.22);tilt=math.radians(25.19)
 out=[]
 for r in rows:
  lt=r['ltstHour'];t=r['sol']+lt/24
  ls=float(np.interp(t,xx,yy));dec=math.asin(math.sin(tilt)*math.sin(math.radians(ls)));h=math.radians((lt-12)*15)
  z=math.degrees(math.asin(math.sin(la)*math.sin(dec)+math.cos(la)*math.cos(dec)*math.cos(h)))
  # Margin 3deg separates definite geometric periods from low-Sun horizon (terrain/refraction unmodeled).
  phase='sunAbove3deg' if z>3 else 'sunBelowMinus3deg' if z<-3 else 'twilightOrLowSun'
  out.append(dict(sol=r['sol'],bin=r['bin'],phase=phase,lsDeg=ls,solarElevationDeg=z,windMS=r['windMS'],topMinusLowK=(r['airTopK']-r['airLowK']) if r['airTopK'] is not None and r['airLowK'] is not None else None,airTopK=r['airK']))
 groups=[]
 for name in ['sunAbove3deg','sunBelowMinus3deg','twilightOrLowSun']:
  rr=[x for x in out if x['phase']==name]
  groups.append(dict(phase=name,bins=len(rr),wind=stats([x['windMS']for x in rr]),mastTopMinusLowK=stats([x['topMinusLowK']for x in rr]),air=stats([x['airTopK']for x in rr])))
 return dict(schema='q19-phoenix-solar-context-v1',role='Geometric approximate solar elevation from observed index Ls; local topography/refraction not included. Clock 00–06 does not mean night at high latitude. Mast gradient contaminated by lander heating, not inversion depth.',latDeg=68.22,obliquityDeg=25.19,groups=groups,rows=[[r['sol'],r['bin'],round(r['solarElevationDeg'],4),r['phase']]for r in out])
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('met',type=Path);p.add_argument('index',type=Path);p.add_argument('out',type=Path);a=p.parse_args()
 ans=calc(json.loads(a.met.read_text())['rows'],list(csv.DictReader(a.index.open())))
 a.out.write_text(json.dumps(ans,separators=(',',':'),allow_nan=False)+'\n')
