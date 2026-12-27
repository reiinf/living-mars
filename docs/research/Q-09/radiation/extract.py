#!/usr/bin/env python3
import argparse,csv,hashlib,importlib.util,io,json,math,os,sys,concurrent.futures,xml.etree.ElementTree as ET
from pathlib import Path
HERE=Path(__file__).resolve().parent
Q7=next((x for x in [Path(os.getenv('MARS_Q7','/nonexistent')),HERE.parent.parent/'Q-07/meda',HERE.parent/'mars-live-0916/docs/research/Q-07/meda',HERE.parent/'living-mars/docs/research/Q-07/meda'] if (x/'extract.py').exists()),None)
Q8=next((x for x in [Path(os.getenv('MARS_Q8R','/nonexistent')),HERE.parent.parent/'Q-08/radiation',HERE.parent/'mars-live-0916/docs/research/Q-08/radiation'] if (x/'published.py').exists()),None)
assert Q7 and Q8,'Need Q07 and Q08 exact published code'
def module(k,file):
 spec=importlib.util.spec_from_file_location(k,file); m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
old=module('q7_pds_extract',Q7/'extract.py')
TRAIN=(184,185);TEST=(187,188);ALL=range(184,189)
JOBS=[(s,p) for s in ALL for p in (['DER_WS','CAL_RDS','CAL_ATS','DER_PS','DER_TIRS']+(['CAL_TIRS'] if s!=186 else []))]
def url_for(s,p,unused=0):
 base='data_calibrated_env' if p.startswith('CAL') else 'data_derived_env'; v=2 if p=='DER_WS' or (p=='CAL_ATS' and s>=187) else 3 if p in ['CAL_TIRS','DER_TIRS'] else 1
 name=('WE__%04d___________%s'%(s,p)).ljust(43,'_')+'P%02d'%v
 return old.ROOT+'/'+base+f'/sol_0180_0299/sol_{s:04}/'+name
old.url_for=url_for

def season(rt):
 def day(v):
  _,t=v.split('M');h,m,s=map(float,t.split(':'));return h+m/60+s/3600
 t0,t1=(day(rt.findtext('.//{*}'+k)) for k in ('start_local_mean_solar_time','stop_local_mean_solar_time'))
 l0,l1=(float(rt.findtext('.//{*}'+k)) for k in ('start_solar_longitude','stop_solar_longitude'))
 if t1<=t0:raise ValueError(('invalid time range',t0,t1))
 slope=(l1-l0)/(t1-t0);assert .01<slope<.04,(t0,t1,l0,l1,slope)
 return l0-t0*slope,l0+(24-t0)*slope

def elevation(row,sl0,sl1,t):
 _,clock=row['LTST'].split();h,m,s=map(float,clock.split(':'));lt=h+m/60+s/3600;a=math.radians; d=math.asin(math.sin(a(25.19))*math.sin(a(sl0+(sl1-sl0)*t/24)))
 return math.degrees(math.asin(math.sin(a(18.4))*math.sin(d)+math.cos(a(18.4))*math.cos(d)*math.cos(a(15*(lt-12)))))
def custom(s,p,cache,fetch):
 url=url_for(s,p);lb=old.get(cache,url+'.xml',fetch);raw=old.get(cache,url+'.CSV',fetch);rt=ET.fromstring(lb);find=lambda k:rt.findtext('.//{*}'+k)
 assert find('md5_checksum')==hashlib.md5(raw).hexdigest() and find('file_name')==url.rsplit('/',1)[1]+'.CSV'
 sl0,sl1=season(rt);units={f.findtext('{*}name'):f.findtext('{*}unit') for f in rt.findall('.//{*}Field_Delimited')};nread=0;counts={};flags={};bins={};bounds={}
 def count(k):counts[k]=counts.get(k,0)+1
 def agg(key,t,x):
  m=bins.setdefault(key,[[0,0,0,None,None] for _ in range(48)])[min(47,int(t*2))];m[0]+=t;m[1]+=x;m[2]+=1;m[3]=x if m[3] is None else min(m[3],x);m[4]=x if m[4] is None else max(m[4],x)
 def bound(k,x):
  if k not in bounds:bounds[k]=[x,x]
  else:bounds[k]=[min(bounds[k][0],x),max(bounds[k][1],x)]
 for row in csv.DictReader(io.StringIO(raw.decode('ascii'))):
  nread+=1;t=old.moment(row,s)
  if p=='DER_WS':
   assert units['HORIZONTAL_WIND_SPEED']=='meter/second'
   for key in ['ROVER_STILL','BOTH_BOOMS_USED_FOR_RETRIEVAL']:
    z=flags.setdefault(key,{});flag=row[key] or 'missing';z[flag]=z.get(flag,0)+1
   x=old.v(row,'HORIZONTAL_WIND_SPEED');u=old.v(row,'HORIZONTAL_WIND_SPEED_UNCERTAINTY')
   if old.good(row,'ROVER_STILL') and not row['BOTH_BOOMS_USED_FOR_RETRIEVAL'] and not row['HORIZONTAL_WIND_SPEED_UNCERTAINTY'] and old.valid(x,0,40):
    count('reportedUnknown');agg('windReportedUnknownMS',t,x);bound('windReportedUnknownMS',x)
   if not old.good(row,'ROVER_STILL','BOTH_BOOMS_USED_FOR_RETRIEVAL'):count('geometryRejected');continue
   if not old.valid(x,0,40):count('valueRejected');continue
   if not old.valid(u,0,max(2,.2*x)):count('uncertaintyRejected');continue
   count('accepted');agg('windMS',t,x);bound('windMS',x);agg('windSigma',t,u)
  elif p=='CAL_RDS':
   assert units['RDS_TOP_7']==units['RDS_TOP_7_HG']=='watt/m2'
   if not old.good(row,'ROVER_STILL') or row.get('ROVER_HGA_STILL')=='0':count('geometryRejected');continue
   el=elevation(row,sl0,sl1,t);lg=old.v(row,'RDS_TOP_7');hg=old.v(row,'RDS_TOP_7_HG')
   if el<-6:
    if old.valid(hg,-1,700):agg('nightHG',t,hg);agg('top7W',t,max(0,hg));count('nightHG');bound('nightHG',hg);bound('elevationNightHG',el);continue
    if old.valid(lg,-1,700):agg('nightLGFallback',t,lg)
   if old.valid(lg,-1,700):agg('top7W',t,max(0,lg));count('lowGain');continue
   count('valueRejected')
 assert nread==int(rt.findtext('.//{*}Table_Delimited/{*}records'))
 meta=dict(sol=s,product=p,url=url+'.CSV',sha256=hashlib.sha256(raw).hexdigest(),labelSha256=hashlib.sha256(lb).hexdigest(),version=find('version_id'),records=nread,startUtc=find('start_date_time'),stopUtc=find('stop_date_time'),counts=counts,flags=flags,bounds=bounds,startLsDeg=sl0,stopLsDeg=sl1)
 out={k:[None if z[2]<30 else [round(z[0]/z[2],6),round(z[1]/z[2],9),z[2],round(z[3],9),round(z[4],9)] for z in v] for k,v in bins.items()}
 return s,out,meta

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--cache',type=Path,required=True);ap.add_argument('--fetch',action='store_true');ap.add_argument('--paper',type=Path);a=ap.parse_args();a.cache.mkdir(parents=True,exist_ok=True)
 pins=HERE/'sources.json';oldpins={(x['sol'],x['product']):x for x in json.loads(pins.read_text())} if pins.exists() else {}
 def run(j):
  s,p=j
  if not a.fetch and not (a.cache/(url_for(s,p).split('/')[-1]+'.CSV')).is_file():return None
  if p in ['CAL_RDS','DER_WS']: sol,ch,meta=custom(s,p,a.cache,a.fetch)
  else:sol,ch,meta=old.proc((s,p,a.cache,a.fetch,False))
  if j in oldpins:assert all(meta[k]==oldpins[j][k] for k in ('sha256','labelSha256','url')),'Pinned sources changed, review before proceeding'
  print('checked',s,p,meta['records'],file=sys.stderr,flush=True);return sol,ch,meta
 with concurrent.futures.ThreadPoolExecutor(4) as ex: outputs=list(ex.map(run,JOBS))
 sols={};sources=[];seasons={};missing=[]
 for j,row in zip(JOBS,outputs):
  if row is None:missing.append(j);continue
  sol,ch,m=row;sols.setdefault(str(sol),{}).update(ch);sources.append(m)
  if m['product']=='CAL_RDS':seasons[sol]=[m['startLsDeg'],m['stopLsDeg']]
 (HERE/'bins.json').write_text(json.dumps(dict(schema=1,train=TRAIN,holdout=TEST,units=['meanLMSTHour','meanValue','n','min','max'],sols=sols,missing=missing),separators=(',',':'))+'\n');pins.write_text(json.dumps(sources,indent=2)+'\n')
 if a.paper and all(s in seasons for s in ALL):
  pub=module('q8pub',Q8/'published.py');hour,ext=pub.paper(a.paper)
  for s in [min(ALL)-1,max(ALL)+1]:
   near=min(ALL) if s<min(ALL) else max(ALL);delta=s-near;l,h=seasons[near];seasons[s]=[l+delta*(h-l),h+delta*(h-l)]
  out={s:dict(startLsDeg=l,stopLsDeg=h,radW=hour(l,h),figure8Extrema=ext(l,h)) for s,(l,h) in sorted(seasons.items())}
  (HERE/'published-envelope.json').write_text(json.dumps({'schema':1,'paper':pub.ARTICLE,'sha256':pub.PDF_SHA,'sols':out},separators=(',',':'))+'\n')
 print('missing',missing)
if __name__=='__main__':main()
