"""Read official recalibrated TECP PDS4 data and retain exact independent quantities."""
import csv,hashlib,xml.etree.ElementTree as ET,json,collections,math
from fetch import ROOT,WORK,PHX
from common import *
# Main published campaign classification, not a fictional constant height. Exact operational
# time-dependent geometry is not in this curated product; only simple heights proven in Table 1 / Fig6.
SOIL={46,47,54,55,69,70,71,86,98,103,104,111,119,122,123,124,149,150}
MIX={69,71,111,119} # mixed potential; retain conservative range not assignment
# For sol55 measurements include soil needles and sensor 3cm above ground, table1 and Fischer §3.3.
def height(s,h):
 if s==55:return .03,[.03,.03],'needles-in-ground; RH above ground'
 if s==56 and 5.5<=h<=8.5:return .8,[.8,.8],'air; Fischer Fig6 and Zent Table1'
 if s in SOIL:return None,[0,2.2],'insertion campaign; exact per-row height unavailable'
 return None,[0,2.2],'air; movable arm, exact per-row height unavailable'
def read():
 p=WORK/'phoenix.csv';l=WORK/'phoenix.xml';raw=p.read_bytes();xml=l.read_bytes();root=ET.fromstring(xml)
 labfields=[a.findtext('{*}name') for a in root.findall('.//{*}Table_Delimited/{*}Record_Delimited/{*}Field_Delimited')]
 expected=['Sol Number','LTST','Board Temperature','Frost Point Temperature','Water Vapor Pressure','Uncertainty in Water Vapor Pressure','Volume Mixing Ratio','Relative Humidity at TECP Board']
 assert labfields==expected,(labfields,expected)
 n=int(root.findtext('.//{*}Table_Delimited/{*}records'));bins=collections.defaultdict(list);counts=collections.Counter();maxp=0;maxrh=0;maxmk=0
 for row in csv.reader(raw.decode('ascii').splitlines()):
  counts['raw']+=1;s=int(row[0]);h,t,fp,pH,pe,v,rh=map(float,row[1:]);assert len(row)==8 and 0<=h<24
  if not(180<=t<=263 and 170<=fp<=230 and 0<pH and 0<pe and 0<rh):counts['bad_or_outside_calibration']+=1;continue
  # Verify exact original Buck equation and relative ice humidity, not replacement of PDS data.
  maxp=max(maxp,abs(pH/sat_ice(fp)-1));maxrh=max(maxrh,abs(rh/(100*pH/sat_ice(t))-1));maxmk=max(maxmk,abs(pH/sat_mk(fp)-1))
  if s not in PHX_DEV+PHX_HELD:continue
  counts['selected']+=1;bins[s,binindex(h)].append((h,t,fp,pH,pe,v if v>0 else None,rh))
 assert counts['raw']==n and maxp<1e-4 and maxrh<.001
 out=[]
 for (s,b),samples in sorted(bins.items()):
  r=simple_row('Phoenix',s,b);k=['tSensorK','frostPointK','pH2OPa','pH2OErrorPa','vmrPpm','rhIcePctSensor']
  for i,key in enumerate(k,1):
   x=[(a[0],a[i]) for a in samples if a[i] is not None]
   if x:r[key]=med([a[1] for a in x]);r['n'][key]=len(x);r['qc'][key]='PDS_recalibrated_valid';r.setdefault('support',{})[key]=statrow(x)
  r['sensorHeightM'],r['sensorHeightRangeM'],r['sensorGeometry']=height(s,r['ltstHour']);r['tSensorErrorK']=.75 # max random instrument error Fischer §3.3, not sigma
  r['qc']['tSensorErrorK']='instrument_random_max_Fischer_not_full_uncertainty';r['qc']['tAirK']='not_reported';r['qc']['tSurfaceK']='not_reported';r['qc']['pPa']='not_reported_independent';r['qc']['vmrErrorPpm']='not_reported';r['qc']['ls']='Mars24_from_landing_sol_approx';r['humidityValid']=True;r['forcingValid']=False
  # Original author VMR divided by independent-author p leads to *implied* total P, not independent forcing.
  imp=[a[3]*1e6/a[5] for a in samples if a[5] is not None];r['impliedPressurePaDiagnostic']=med(imp)
  out.append({k:clean(v) for k,v in r.items()})
 coverage={str(s):len([r for r in out if r['sol']==s]) for s in sorted(PHX_DEV+PHX_HELD)}
 return dict(schema='q19-observations-v1',site='Phoenix',source={'url':PHX+'.csv','label':PHX+'.xml','bytes':len(raw),'sha256':hashlib.sha256(raw).hexdigest(),'labelSha256':hashlib.sha256(xml).hexdigest(),'records':n,'fields':labfields},counts=dict(counts),equationCheck={'maxRelativeBuckP':maxp,'maxRelativeBoardRH':maxrh,'maxRelativeMurphyKoopP':maxmk},coverageBinsBySol=coverage,rows=out)
if __name__=='__main__':
 j=read();(ROOT/'phoenix.json').write_text(json.dumps(j,separators=(',',':'),allow_nan=False)+'\n');print({k:v for k,v in j.items() if k!='rows'}); print('rows',len(j['rows']))
