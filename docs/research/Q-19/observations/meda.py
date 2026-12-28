"""Reduce exact PDS day products in true solar-time bins with source-specific QC.
No embedding raw archives. Independently validate zenith label convention against Mars24.
"""
import bisect,csv,hashlib,io,pathlib,math,json,collections,statistics as st,concurrent.futures as cf,datetime as dt,xml.etree.ElementTree as ET
from fetch import ROOT,WORK,SOLS,MEDA,PRODUCTS,base
from common import *
FIELDS=dict(ATS='ATS',TIRS='TIRS')
FMI='https://fmi.b2share.csc.fi/records/1g98z-23k44/files/'
AUTHOR={'fmi-vmr60.txt':('Meda-HS_VMR_HRIM_CM_LTST-s60.txt?download=1','57303264383229325f73e576ca5b8495'),'fmi-rhair.txt':('Meda-HS_RH_Air_HRIM_LTST_MAV450s.txt?download=1','b13fa32a54b3ec63414557b00d59f91f')}

def value(r,k):
 try:x=float(r[k]);return x if math.isfinite(x) else None
 except (KeyError,ValueError,TypeError):return None

def valid(x,lo,hi):return x is not None and lo<=x<=hi

def moment(z):
 s,t=z['LTST'].split();return int(s),hhmmss(t),float(z['SCLK'])

def read_product(path):
 raw=path.read_bytes();l=path.with_suffix('.xml');a=l.read_bytes();x=ET.fromstring(a);val=lambda xk:x.findtext('.//{*}'+xk)
 n=int(x.findtext('.//{*}Table_Delimited/{*}records'));assert val('file_name')==path.name and val('md5_checksum')==hashlib.md5(raw).hexdigest()
 rows=list(csv.DictReader(io.StringIO(raw.decode('ascii'))));assert len(rows)==n
 sol=int(path.name[4:8]);lev,prod=path.name[19:].split('_',1);prod=prod.split('_')[0]
 src=dict(sol=sol,product=lev+'_'+prod,url=base(sol,lev)+path.name,label=base(sol,lev)+l.name,sha256=hashlib.sha256(raw).hexdigest(),labelSha256=hashlib.sha256(a).hexdigest(),md5=val('md5_checksum'),records=n,bytes=len(raw),startUtc=val('start_date_time'),stopUtc=val('stop_date_time'))
 return rows,src

def getpaths(s):
 out={}
 for lev,names in PRODUCTS.items():
  for name in names:
   a=sorted(WORK.glob(f'WE__{s:04}*{lev}_{name}_*P*.CSV'))
   if a:out[lev+'_'+name]=a[-1]
 return out

def nearest(seq,keys,x,tol=2):
 i=bisect.bisect_left(keys,x);n=[j for j in (i-1,i) if 0<=j<len(keys)]
 if not n:return None
 j=min(n,key=lambda j:abs(keys[j]-x));return seq[j] if abs(keys[j]-x)<=tol else None

def circ(v):
 s=sum(math.sin(math.radians(x)) for x in v);c=sum(math.cos(math.radians(x)) for x in v)
 return math.degrees(math.atan2(s,c))%360 if v else None

def read_author():
 sources=[];all={}
 for file,(name,md5) in AUTHOR.items():
  p=WORK/file
  if not p.exists():continue
  raw=p.read_bytes();assert hashlib.md5(raw).hexdigest()==md5
  rows=[]
  for line in raw.decode('utf-8-sig').splitlines():
   if not line or line.startswith('#'):continue
   s,t,x,e=line.split();s=int(float(s));h=hhmmss(t);x=float(x);e=float(e)
   if s in SOLS and 0<=h<24 and x>0 and e>0:rows.append((s,h,x,e))
  all[file]=rows;sources.append(dict(source='FMI author published data',url=FMI+name,sha256=hashlib.sha256(raw).hexdigest(),md5=md5,bytes=len(raw),nSelected=len(rows)))
 return all,sources

def extract_file(s):
 paths=getpaths(s);data={};sources=[];missing=[];count=collections.Counter();bins=collections.defaultdict(lambda: collections.defaultdict(list))
 for lev,names in PRODUCTS.items():
  for p in names:
   k=lev+'_'+p
   if k not in paths:missing.append((s,k));continue
   try:rr,src=read_product(paths[k]); data[k]=rr;sources.append(src);count['raw_'+k]+=len(rr)
   except Exception as e:missing.append((s,k,str(e)));continue
 # Use measured ancillary geometry and physically reconstruct actual zenith as independent check.
 geo=[];maxz=0;ls_by_sol={i:site_ls('Jezero',i)[0] for i in SOLS}
 for r in data.get('DER_ANCILLARY',[]):
  sol,h,clk=moment(r)
  if sol not in SOLS:continue
  z=value(r,'SOLAR_ZENITHAL_ANGLE');v=value(r,'ROVER_VELOCITY');ls=ls_by_sol[sol]
  if not valid(z,0,180):continue
  discrepancy=abs(z-(90-sun_el(18.44,ls,h)));maxz=max(discrepancy,maxz)
  # The PDS field is named zenith and values demonstrate zenith, despite descriptive text. 
  if discrepancy>1.5:count['geometry_inconsistent']+=1;continue
  geo.append((clk,z,v));bins[sol,binindex(h)]['zenith'].append((h,z))
 geo.sort();gkey=[x[0] for x in geo]
 pressure=[]
 for r in data.get('DER_PS',[]):
  sol,h,clk=moment(r)
  if sol not in SOLS:continue
  p=value(r,'PRESSURE');e=value(r,'PRESSURE_UNCERTAINTY')
  if valid(p,300,1200):
   e=e if valid(e,0,100) else None;pressure.append((clk,p,e));b=bins[sol,binindex(h)];b['pPa'].append((h,p));count['valid_pressure']+=1
   if e is not None:b['pErrorRawLabelConflict'].append((h,e)) # label says kelvin for pressure uncertainty; not a valid Pa sigma
 pressure.sort();pkey=[x[0] for x in pressure]
 # Qualified PDS HS VMR and pressure by near-concurrent SCLK; preserve nominal/uncertainty masks separately.
 # 345 included as diagnostic but regeneration sol335 + 10 sols conservative exclude 345 VMR.
 valid_humidity=[]
 for r in data.get('DER_RHS',[]):
  sol,h,clk=moment(r)
  if sol not in SOLS:continue
  b=bins[sol,binindex(h)];rh=value(r,'LOCAL_RELATIVE_HUMIDITY');rherr=value(r,'LOCAL_RELATIVE_HUMIDITY_UNCERTAINTY');t=value(r,'HUMIDITY_LOCAL_TEMP');te=value(r,'HUMIDITY_LOCAL_TEMP_UNCERTAINTY');vmr=value(r,'VOLUME_MIXING_RATIO');ve=value(r,'VOLUME_MIXING_RATIO_UNCERTAINTY')
  if valid(t,120,350):b['tSensorK'].append((h,t))
  if valid(te,0,10):b['tSensorErrorK'].append((h,te))
  g=nearest(geo,gkey,clk)
  if not g or g[1]<=91:count['rhs_not_confirmed_night']+=1;continue
  if sol in range(336,346):count['rhs_post_regeneration']+=1;continue
  if not(valid(rh,2.500001,160) and valid(t,120,350) and valid(vmr,1e-8,10000)):count['rhs_below_limit_or_missing']+=1;continue
  count['rhs_valid_night']+=1;b['vmrPpm'].append((h,vmr));b['rhIcePctSensor'].append((h,rh));valid_humidity.append((sol,h,clk,rh,t,vmr))
  if valid(rherr,0,100):b['rhErrorPctSensor'].append((h,rherr))
  if valid(ve,0,10000):b['vmrErrorPpm'].append((h,ve))
  p=nearest(pressure,pkey,clk)
  if p is None:count['rhs_no_concurrent_pressure']+=1;continue
  e=p[1]*vmr*1e-6;b['pH2OPa'].append((h,e));b['pFromRHIcePa'].append((h,sat_mk(t)*rh/100));count['rhs_pressure_matched']+=1
  if e>0:b['rhPressureRatio'].append((h,sat_mk(t)*rh/100/e))
  if ve is not None and valid(ve,0,10000):b['pH2OErrorPa'].append((h,p[1]*ve*1e-6));count['rhs_p_error_provided']+=1
  # Formal uncertainty propagation ONLY for co-reported RH and thermistor uncertainties,
  # separate from VMR uncertainties; RH/T covariance not supplied.
  if valid(rherr,0,100) and valid(te,0,10):
   e_rh=sat_mk(t)*rh/100;dln=5723.265/t**2+3.53068/t-.00728332
   b['pRHIceErrorPaDiagnostic'].append((h,e_rh*math.hypot(rherr/rh,dln*te)))
 # ATS min of mast 1..3 for physical night (Polkko §4), median day diagnostic. Never use HS board as air.
 for r in data.get('CAL_ATS',[]):
  sol,h,clk=moment(r)
  if sol not in SOLS:continue
  vv=[value(r,'ATS_LOCAL_TEMP'+str(i)) for i in (1,2,3)];vv=[x for x in vv if valid(x,120,350)]
  if len(vv)<2:continue
  g=nearest(geo,gkey,clk)
  if g is None or (g[2] is not None and abs(g[2])>.01):continue
  b=bins[sol,binindex(h)];b['tAirMedianK'].append((h,st.median(vv)));b['tAirMinK'].append((h,min(vv)));b['airMastSpreadK'].append((h,max(vv)-min(vv)))
  b['tAirK'].append((h,min(vv) if g[1]>91 else st.median(vv)));count['valid_ats']+=1
 # TIRS direct ground fields: ground footprint geometry. Dry window explicitly unrepresentative.
 for r in data.get('CAL_TIRS',[]):
  sol,h,clk=moment(r)
  if sol not in SOLS:continue
  x=value(r,'GROUND_TEMP');u=value(r,'GROUND_TEMP_UNCERTAINTY');b=bins[sol,binindex(h)]
  if not(valid(x,120,350) and valid(u,0,10) and r['ROVER_STILL']=='1' and r['ROVER_LOW_TILT']=='1'):continue
  # Shadow is not a field-of-view obstruction in night. During actual day require documented no shade.
  g=nearest(geo,gkey,clk)
  if g is None or (g[1]<89 and r['TIRS_GROUND_FOOTPRINT_NOT_IN_SHADOW']!='1'):continue
  if r['WHEEL_OUTSIDE_TIRS_DOWNWARD_LOOKING_FOV']=='0':count['tirs_known_wheel_obstruction']+=1;continue
  b['tSurfaceReportedK'].append((h,x));b['tSurfaceReportedErrorK'].append((h,u));count['tirs_reported_qc']+=1
  if sol in range(138,149):count['tirs_dry_nonrepresentative']+=1;continue
  b['tSurfaceK'].append((h,x));b['tSurfaceErrorK'].append((h,u));count['tirs_usable_conditional']+=1
  if r['WHEEL_OUTSIDE_TIRS_DOWNWARD_LOOKING_FOV']=='1':b['tSurfaceStrictK'].append((h,x));b['tSurfaceStrictErrorK'].append((h,u));count['tirs_strict_clear']+=1
  else:count['tirs_wheel_flag_missing']+=1
 for r in data.get('DER_WS',[]):
  sol,h,clk=moment(r)
  if sol not in SOLS or r['ROVER_STILL']!='1':continue
  v=value(r,'HORIZONTAL_WIND_SPEED');e=value(r,'HORIZONTAL_WIND_SPEED_UNCERTAINTY');d=value(r,'WIND_DIRECTION');de=value(r,'WIND_DIRECTION_UNCERTAINTY');b=bins[sol,binindex(h)]
  if valid(v,0,60):b['windMS'].append((h,v));count['wind_valid']+=1
  if valid(e,0,60) and valid(v,0,60):b['windErrorMS'].append((h,e))
  if valid(d,0,360) and valid(v,0,60):b['windDirectionDeg'].append((h,d))
  if valid(de,0,360) and valid(d,0,360):b['windDirectionErrorDeg'].append((h,de))
  if valid(v,0,60) and r['BOTH_BOOMS_USED_FOR_RETRIEVAL']=='1':b['windTwoBoomMS'].append((h,v));count['wind_two_boom']+=1
 return dict(bins=bins,sources=sources,missing=missing,count=count,maxz=maxz,valid_humidity=valid_humidity,pressure=pressure)

# Mean radius etc. Not using model data. All medians in occupied same-time buckets; exact author separate series.
def assemble():
 authors,asrc=read_author();allbins=collections.defaultdict(lambda:collections.defaultdict(list));sources=[];missing=[];counts=collections.Counter();maxz=0;valid_h=[];pp=[]
 with cf.ThreadPoolExecutor(4) as ex:
  for sol,res in zip(SOLS,ex.map(extract_file,SOLS)):
   print('PDS read',sol,res['count'],flush=True)
   for k,channels in res['bins'].items():
    for key,v in channels.items():allbins[k][key].extend(v)
   sources.extend(res['sources']);missing.extend(res['missing']);counts.update(res['count']);maxz=max(maxz,res['maxz']);valid_h.extend(res['valid_humidity']);pp.extend(res['pressure'])
 # Separate author FMI s60 values where exact PDS qualified night/HS matches within 2 seconds LTST;
 # don't substitute into PDS series, and don't transplant author's uncertainties.
 hh=collections.defaultdict(list)
 for s,h,clk,rh,t,v in valid_h:hh[s].append((h,clk,rh,t,v))
 hh={s:sorted(h) for s,h in hh.items()};hkeys={s:[a[0] for a in v] for s,v in hh.items()}
 pp=sorted(pp);pk=[a[0] for a in pp]
 for s,h,v,e in authors.get('fmi-vmr60.txt',[]):
  r=nearest(hh.get(s,[]),hkeys.get(s,[]),h,tol=2/3600)
  if r is None:continue
  p=nearest(pp,pk,r[1]);b=allbins[s,binindex(h)]
  b['authorVmrPpm'].append((h,v));b['authorVmrErrorPpm'].append((h,e));counts['author_vmr_matched']+=1
  if p:b['authorPH2OPa'].append((h,v*p[1]*1e-6));b['authorPH2OErrorPa'].append((h,e*p[1]*1e-6));counts['author_p_matched']+=1
 for s,h,rh,t in authors.get('fmi-rhair.txt',[]):
  r=nearest(hh.get(s,[]),hkeys.get(s,[]),h,tol=2/3600)
  if r is not None:allbins[s,binindex(h)]['authorRhAirPct'].append((h,rh));allbins[s,binindex(h)]['authorMastSmoothedK'].append((h,t));counts['author_rh_air_matched']+=1
 out=[]
 for (s,b),channels in sorted(allbins.items()):
  r=simple_row('Jezero',s,b);r['bin']=b;r['sensorHeightM']=1.5;r['sensorHeightRangeM']=[1.5,1.5];r['tAirHeightM']=1.45;r['sensorGeometry']='mast Pt1000 sensor, dust filter at 1.50m'
  r['support']={};r['humidityValid']=False;r['airForcingValid']=False;r['forcingValid']=False;r['forcingStrict']=False;r['source']='PDS MEDA';r['qc']['ls']='Mars24_from_landing_sol_approx';r['qc']['pErrorPa']='not_reported_or_label_unit_conflict_kelvin; no fabricated Pa uncertainty';r['qc']['tAirErrorK']='not_reported; mast spread not uncertainty';r['qc']['vmrErrorPpm']='not_reported_if_null';r['qc']['tSurfaceK']='ground_temperature_missing';r['qc']['tSurfaceStrictK']='unconfirmed_wheel_clearance'
  for key,vals in channels.items():
   if not vals:continue
   vv=[a[1] for a in vals];r[key]=circ(vv) if key=='windDirectionDeg' else med(vv);r['n'][key]=len(vals);r['support'][key]=statrow(vals)
  if 'zenith' in r:
   r['solarElevationDeg']=90-r['zenith'];r['phase']=phase(r['solarElevationDeg']);r['qc']['phase']='ancillary_zenith_crosschecked'
  if r['pH2OPa'] is not None:
   if r['phase']!='night':
    # Bin can straddle night threshold. Preserve partial sample info but do not use as primary humidity.
    r['pH2OPartialNightPa']=r['pH2OPa'];r['pH2OPa']=None;r['qc']['pH2OPa']='partial_night_bin_masked';r['vmrPpm']=None;r['rhIcePctSensor']=None
    for key in ('pH2OErrorPa','vmrErrorPpm','rhErrorPctSensor','authorVmrPpm','authorVmrErrorPpm','authorPH2OPa','authorPH2OErrorPa','authorRhAirPct','authorMastSmoothedK'):r[key]=None
   else:r['humidityValid']=True;r['qc']['pH2OPa']='night_VMR_to_p_with_concurrent_PS';r['qc']['vmrPpm']='PDS_derived_night_RH_above_2.5';r['qc']['rhIcePctSensor']='ice_reference_sensor_temperature'
  if r['pH2OErrorPa'] is not None:r['qc']['pH2OErrorPa']='PDS_VMR_error_scaled_by_P_partial_covariance_unknown'
  elif r['pH2OPa'] is not None:r['qc']['pH2OErrorPa']='not_reported; separate author uncertainty when qualified'
  def sufficient(keys):
   a=[r['support'].get(k) for k in keys]
   return all(v is not None and v['n']>=30 and v['lastLTST']-v['firstLTST']>=30/3600 for v in a) and max(v['firstLTST'] for v in a)<min(v['lastLTST'] for v in a)
  if r['tAirK'] is not None:r['qc']['tAirK']='mast_min_night_median_day_RTG_residual';r['airForcingValid']=sufficient(('tAirK','pPa'))
  if r.get('tSurfaceReportedK') is not None and s in range(138,149):r['qc']['tSurfaceK']='dry_TIRS_spot_nonrepresentative_Polkko_Fig17';r['tSurfaceK']=None;r['tSurfaceErrorK']=None
  elif r['tSurfaceK'] is not None:
   r['qc']['tSurfaceK']='TIRS_calibrated_ground_brightness_proxy_known_obstructions_excluded_wheel_unknown_conditional';r['surfaceBrightnessNotKinetic']=True;r['forcingValid']=sufficient(('tAirK','pPa','tSurfaceK'));r['forcingStrict']=r['forcingValid'] and sufficient(('tAirK','pPa','tSurfaceStrictK'))
  if r.get('tSurfaceStrictK') is not None:r['qc']['tSurfaceStrictK']='TIRS_confirmed_clear_wheel'
  if r.get('windMS') is not None:r['qc']['windMS']='stationary_retrieval_one_or_both_booms_flag_preserved'
  if r.get('authorVmrPpm') is not None:r['qc']['authorVmrPpm']='FMI_independent_author_reduction_same_sensor_PDS_night_RHmatched_within_2s'
  out.append({k:clean(v) for k,v in r.items()})
 return dict(schema='q19-observations-v1',site='Jezero',sources=sources,authorSources=asrc,missing=missing,counts=dict(counts),maxZenithDifferenceDeg=maxz,rows=out)
if __name__=='__main__':
 j=assemble();tmp=ROOT/'meda.tmp';tmp.write_text(json.dumps(j,separators=(',',':'),allow_nan=False)+'\n');tmp.replace(ROOT/'meda.json');print('records',len(j['rows']),'humidity',sum(r['humidityValid'] for r in j['rows']),'ground',sum(r['forcingValid'] for r in j['rows']),'strictGround',sum(r['forcingStrict'] for r in j['rows']),'source files',len(j['sources']),'missing',len(j['missing']),'counts',j['counts'])
