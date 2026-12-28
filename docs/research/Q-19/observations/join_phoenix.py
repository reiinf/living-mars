import json,sys,hashlib,copy,math
from common import *
from fetch import ROOT
MET=next((p for p in (ROOT.parent/'map'/'phoenix-met.json', ROOT.parent/'mars-q19-map'/'phoenix-met.json') if p.exists()), ROOT.parent/'map'/'phoenix-met.json')
def join(phx,met):
 h={(r['sol'],binindex(r['ltstHour'])):r for r in phx['rows']};m={(r['sol'],r['bin']):r for r in met['rows'] if r['sol'] in PHX_DEV+PHX_HELD};out=[]
 for (s,b) in sorted(set(h)|set(m)):
  r=copy.deepcopy(h[(s,b)]) if (s,b) in h else simple_row('Phoenix',s,b)
  r['bin']=b;r['humidityValid']=(r.get('pH2OPa') is not None);r['forcingValid']=False;r['forcingStrict']=False;r['airForcingValid']=False
  if (s,b) in m:
   a=m[(s,b)];r.update(tAirK=a['airK'],pPa=a['pPa'],windMS=a['windMS'],tAirHeightM=2.,tAirMidK=a['airMidK'],tAirLowK=a['airLowK'],tAirBlockSD=a['airTopBlockSD'],pBlockSD=a['pressureBlockSD'],windReportedLowerMS=a['windReportedLowerMS'],windReportedUpperMS=a['windReportedUpperMS'],windEastTowardMedianMS=a['windEastTowardMedianMS'],windNorthTowardMedianMS=a['windNorthTowardMedianMS'])
   if a['pPa'] is not None:r['pErrorPa']=1.;r['qc']['pPa']='Phoenix_MET_RML_uncorrected_heater_cycle';r['qc']['pErrorPa']='approx_instrument_accuracy_NOT_full_uncertainty';r['n']['pPa']=a['metN']
   if a['airK'] is not None:r['qc']['tAirK']='Phoenix_MET_top_mast_about_2m';r['n']['tAirK']=a['metN']
   if a['windMS'] is not None:
    r['qc']['windMS']='Phoenix_Telltale_assorted_asymmetric_uncertainty';r['n']['windMS']=a['windN']
    if a['windEastTowardMedianMS'] is not None and a['windNorthTowardMedianMS'] is not None:
     # weather from-direction opposite measured toward-vector; median component vector diagnostic.
     r['windDirectionDeg']=(math.degrees(math.atan2(a['windEastTowardMedianMS'],a['windNorthTowardMedianMS']))+180)%360;r['qc']['windDirectionDeg']='bearing_from_median_toward_vector'
   r['metSupportHours']=a['airTimeSpanHours'];r['windSupportHours']=a['windTimeSpanHours'];r['airForcingValid']=r['tAirK'] is not None and r['pPa'] is not None
   # no independently observed surface temperature. Never upgrade air-as-skin to forcingValid.
  r['qc']['tSurfaceK']='no_observation';r['tSurfaceK']=None;r['tSurfaceErrorK']=None
  out.append({k:clean(v) for k,v in r.items()})
 return out
if __name__=='__main__':
 p=ROOT/'phoenix.json';m=MET if len(sys.argv)<2 else __import__('pathlib').Path(sys.argv[1]);h=json.loads(p.read_bytes());met=json.loads(m.read_bytes());rows=join(h,met);j=dict(schema='q19-observations-v1',site='Phoenix',source=h['source'],humidityFixtureSha256=hashlib.sha256(p.read_bytes()).hexdigest(),metFixtureSha256=hashlib.sha256(m.read_bytes()).hexdigest(),rows=rows)
 (ROOT/'phoenix-joined.json').write_text(json.dumps(j,separators=(',',':'),allow_nan=False)+'\n');print('rows',len(rows),'humidity',sum(r['humidityValid'] for r in rows),'airforcing',sum(r['airForcingValid'] for r in rows),'matched',sum(r['airForcingValid'] and r['humidityValid'] for r in rows))
