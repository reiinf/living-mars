#!/usr/bin/env python3
"""Independent Phoenix MET/Telltale local-time reduction; actual observations, no data infilling."""
import argparse,csv,hashlib,json,math,xml.etree.ElementTree as ET
from pathlib import Path
from collections import defaultdict
from datetime import datetime
import statistics as S
import numpy as np
SOL=88775.244
TARGET=set(range(50,90))|set(range(100,120))
DEV=set(range(50,60))|set(range(70,80))|set(range(100,110))
NS={'p':'http://pds.nasa.gov/pds4/pds/v1'}
def digest(b):return hashlib.sha256(b).hexdigest()
def hours(t):
 if ':' not in t:return float(t)*24. # documented fractional sol representation in index; verified label
 h,m,s=map(float,t.split(':'));return h+m/60+s/3600
def dt(s):return datetime.fromisoformat(s.replace('Z','+00:00'))
def assess(s):return 'development' if s in DEV else 'heldout'
def key(absTst):
 # true local day offset, carry at TST midnight, not originating file's LMST sol.
 sol=math.floor(absTst);bin=min(71,max(0,int((absTst-sol)*72)))
 return sol,bin
def stats(v):
 q=[x for x in v if x is not None and math.isfinite(x)]
 if not q:return None
 return dict(n=len(q),median=float(S.median(q)),min=min(q),max=max(q),p10=float(np.quantile(q,.1)),p90=float(np.quantile(q,.9)))
def meteorology(cache,manifest,windonly=False):
 m={x['file']:x for x in manifest['files']}
 check=lambda p: digest(p.read_bytes())==m[p.name]['sha256']
 windpath=cache/'TELLTALE.TAB'; lab=cache/'TELLTALE.xml'
 if not check(windpath) or not check(lab):raise ValueError('wind source sha')
 tree=ET.parse(lab);fields=[x.findtext('p:name',namespaces=NS) for x in tree.findall('.//p:Field_Delimited',NS)]
 if not fields:fields=[x.findtext('p:name',namespaces=NS) for x in tree.findall('.//p:Field_Character',NS)]
 assert fields[:8]==['SOL','LTST','LMST','V','DV+','DV-','DIR','DDIR'],fields
 wr=list(csv.reader(windpath.open()));assert len(wr)==int(tree.findtext('.//p:Table_Delimited/p:records',default='7437',namespaces=NS))==7437
 w=defaultdict(list);outside=0;bad=0;wrapped=0
 for rr in wr:
  u=list(map(float,rr[:9]));sol=int(u[0]);f=u[1];t=sol+f
  # local mean time encoded as absolute mission sols; verify EOT <1h
  if not (abs(u[2]-t)<1/24.):raise ValueError('LTST / LMST mismatch')
  if not (0<=f<1):wrapped+=1
  sev,b=key(t)
  if sev not in TARGET:outside+=1;continue
  if not (0<=u[3]<=30 and 0<=u[4] and 0<=u[5] and 0<=u[6]<=360 and 0<=u[7]<=180):bad+=1;continue
  w[(sev,b)].append((t,u[3],u[4],u[5],u[6],u[7]))
 if windonly:
  return w,dict(archiveRows=len(wr),excludedOtherSols=outside,invalid=bad,carriedAcrossTrueMidnightAllArchiveRows=wrapped)
 # MET low-resolution products include 512-second means. TST at start and LMST convert to mid-window using local Mars-sol clock, with EOT interpolated over mission timeline.
 ind=list(csv.DictReader((cache/'met-index.csv').open()))
 starts={i['FILE_NAME']:i for i in ind if 'RML' in i['FILE_NAME'] and 49<=int(i['FILE_NAME'][2:5])<=119}
 anchors=[]
 for n,i in starts.items():
  s=int(n[2:5]);lm=hours(i['LOCAL_MEAN_SOLAR_TIME']);lt=hours(i['LOCAL_TRUE_SOLAR_TIME']);diff=(lt-lm+12)%24-12
  anchors.append((s+lm/24,diff/24,dt(i['START_TIME'])))
 anchors.sort()
 # verify date/sol convention against UTC between adjacent sessions
 errors=[abs((b[2]-a[2]).total_seconds()-(b[0]-a[0])*SOL) for a,b in zip(anchors,anchors[1:])]
 if max(errors)>5:raise ValueError('index sols disagree UTC '+str(max(errors)))
 xx=np.array([v[0] for v in anchors]);yy=np.array([v[1] for v in anchors])
 met=defaultdict(list);missing=[];count=0;rejected=0;maxStartShift=0.;recordCount=0;dataErrors=[]
 for n,i in starts.items():
  # use exact available label and data as certified; unavailable data explicit
  l=n.replace('.TAB','.xml')
  if not ('sha256' in m.get(n,{}) and 'sha256' in m.get(l,{})):
   missing.append(n);continue
  for f in [n,l]:
   if not check(cache/f):raise ValueError(f+' SHA')
  tree=ET.parse(cache/l);f=[r.findtext('p:name',namespaces=NS) for r in tree.findall('.//p:Field_Character',NS)]
  assert f[:6]==['DURATION','AVERAGE_PRESSURE','STANDARD_DEVIATION_PRESSURE','MINIMUM_PRESSURE','MAXIMUM_PRESSURE','250_AVERAGE_TEMPERATURE'] and f[9]=='500_AVERAGE_TEMPERATURE' and f[13]=='1000_AVERAGE_TEMPERATURE'
  assert tree.findtext('.//p:File_Area_Observational/p:File/p:file_name',namespaces=NS)==n
  assert (cache/n).stat().st_size==int(tree.findtext('.//p:File_Area_Observational/p:File/p:file_size',namespaces=NS))
  raw=[[float(y) for y in row] for row in csv.reader((cache/n).open()) if row]
  expected=int(tree.findtext('.//p:Table_Character/p:records',namespaces=NS))
  if len(raw)!=expected:raise ValueError(n+' row count')
  s=int(n[2:5]);lm=hours(i['LOCAL_MEAN_SOLAR_TIME']);xx0=s+lm/24
  if raw and abs(raw[-1][0]-(dt(i['STOP_TIME'])-dt(i['START_TIME'])).total_seconds())>520:
   dataErrors.append(dict(file=n,why='duration vs UTC mismatch'));continue
  count+=1;recordCount+=len(raw)
  for a in raw:
   assert len(a)==22
   # label Duration end; 256 2s frame averages means midpoint DURATION -255s.
   lmst=xx0+(a[0]-255)/SOL;off=float(np.interp(lmst,xx,yy));t=lmst+off
   s1,b=key(t)
   if s1 not in TARGET:continue
   def valid(me,sd,low,hi,bounds):
    return me if bounds[0]<=low<=me<=hi<=bounds[1] and sd>=0 and all(math.isfinite(v) for v in (me,sd,low,hi)) else None
   p0=valid(*a[1:5],(500,1200));ts=[valid(*a[j:j+4],(140,320)) for j in (5,9,13)]
   if all(x is None for x in [p0,*ts]):rejected+=1;continue
   met[(s1,b)].append((t,p0,*ts,a[2] if p0 is not None else None,a[14] if ts[-1] is not None else None))
 windrows=[]
 for (s,b) in sorted(set(w)|set(met)):
  wm=w[(s,b)];mm=met[(s,b)]; center=b*20+10
  def med(m,j):
   z=stats([r[j] for r in m]);return z['median'] if z else None
  wp=stats([r[1] for r in wm]);lo=stats([max(0,r[1]-r[3]) for r in wm]);hi=stats([r[1]+r[2] for r in wm])
  # circular vector *toward* direction from meteorological bearing, not average raw bearing.
  good=[r for r in wm if r[5]<180]
  ux=stats([-r[1]*math.sin(math.radians(r[4])) for r in good]);uy=stats([-r[1]*math.cos(math.radians(r[4])) for r in good])
  windrows.append(dict(site='Phoenix',sol=s,bin=b,ltstHour=center/60,split=assess(s),windMS=med(wm,1),windStats=wp,windReportedLowerMS=lo,windReportedUpperMS=hi,windEastTowardMedianMS=ux['median'] if ux else None,windNorthTowardMedianMS=uy['median'] if uy else None,windN=len(wm),
   airK=med(mm,4),pPa=med(mm,1),airTopK=med(mm,4),airMidK=med(mm,3),airLowK=med(mm,2),groundK=None,pPaUncorrected=True,airTopBlockSD=med(mm,6),pressureBlockSD=med(mm,5),metN=len(mm),
   airTimeSpanHours=[min((r[0]-s)*24 for r in mm),max((r[0]-s)*24 for r in mm)] if mm else None,windTimeSpanHours=[min((r[0]-s)*24 for r in wm),max((r[0]-s)*24 for r in wm)] if wm else None))
 return dict(schema='q19-phoenix-met-20min-v1',periodSolSec=SOL,binMinutesLTST=20,role='Actual independent local forcing context; pressure is RML, not RMC heater-corrected. Top mast air not ground or TECP thermistor. No missing-value replacement.',metProducts=count,metSourceRows=recordCount,metProductsMissing=missing,metTimingIssues=dataErrors,utcVsMeanSolarTimeMaxMismatchSec=max(errors),metAllPhysicalRejected=rejected,windArchiveRows=len(wr),windExcludedOtherSols=outside,windInvalid=bad,windCarryAcrossTrueMidnight=wrapped,rows=windrows)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('cache',type=Path);p.add_argument('manifest',type=Path);p.add_argument('out',type=Path);a=p.parse_args()
 ans=meteorology(a.cache,json.loads(a.manifest.read_text()))
 a.out.write_text(json.dumps(ans,separators=(',',':'),allow_nan=False)+'\n')
