#!/usr/bin/env python3
"""Rebuild the reduction from checked uniquely-versioned PDS products. Cache outside repo. Python standard library."""
import time, functools, argparse, concurrent.futures, hashlib, importlib.util, json, os, re, sys, urllib.request, xml.etree.ElementTree as ET
from pathlib import Path
HERE=Path(__file__).resolve().parent
Q7=next((x for x in [HERE.parent.parent/'Q-07/meda',HERE.parent/'living-mars/docs/research/Q-07/meda',Path(os.getenv('MARS_Q7','/nonexistent'))] if (x/'extract.py').exists()),None)
if not Q7: raise SystemExit('Set MARS_Q7 to the existing Q-07/meda directory')
spec=importlib.util.spec_from_file_location('q7_pds_extract',Q7/'extract.py'); old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
TRAIN=(138,140); TEST=(143,145); ALL=range(138,146)
JOBS=[(s,p) for s in ALL for p in (['DER_TIRS','CAL_ATS','CAL_RDS','DER_PS']+(['CAL_TIRS'] if s in TRAIN+TEST else []))]
orig=old.url_for

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--cache',type=Path,required=True);ap.add_argument('--fetch',action='store_true');a=ap.parse_args();a.cache.mkdir(parents=True,exist_ok=True)
 pins=HERE/'sources.json'; pinned={ (r['sol'],r['product']):r for r in json.loads(pins.read_text())} if pins.exists() else {}
 @functools.lru_cache(maxsize=32)
 def listing_at(url):
  disk=a.cache/("index_"+url.split("/")[-4]+"_"+url.split("/")[-2]+".html")
  if disk.is_file():return disk.read_text()
  for attempt in range(5):
   try:
    val=urllib.request.urlopen(url,timeout=45).read().decode();disk.write_text(val);return val
   except Exception as e:
    print("retry directory",url,type(e).__name__,e,file=sys.stderr,flush=True)
    if attempt==4:raise
    time.sleep(2**attempt)
 def locate(job):
  s,p=job
  if job in pinned:return job,pinned[job]['url'][:-4]
  if not a.fetch:raise RuntimeError('No pinned sources; use --fetch')
  url=orig(s,p,1).rsplit('/',1)[0]+'/';listing=listing_at(url); names=set(re.findall(r'href="([^"/]*_'+p+r'_+P[0-9]+)\.xml"',listing)); assert len(names)==1,(job,names)
  return job,url+next(iter(names))
 names=dict(locate(job) for job in JOBS)
 old.url_for=lambda s,p,v:names[s,p]
 def run(job):
  s,p=job
  sol,channels,src=old.proc((s,p,a.cache,a.fetch,False)); raw=(a.cache/(src['url'].rsplit('/',1)[-1][:-4]+'.xml')).read_bytes(); rt=ET.fromstring(raw); history=[dict(date=i.findtext('{*}modification_date'),description=i.findtext('{*}description')) for i in rt.findall('.//{*}Modification_Detail')];src['lastModification']=history[-1];src['startLsDeg']=float(rt.findtext('.//{*}start_solar_longitude'));src['stopLsDeg']=float(rt.findtext('.//{*}stop_solar_longitude'))
  if p=='DER_TIRS' and (history[-1]['date']<'2022-11-06' or int(src['version'].split('.')[0])<3):raise ValueError(('possibly before LW recalibration',s,history))
  if job in pinned and (pinned[job]['sha256']!=src['sha256'] or pinned[job]['labelSha256']!=src['labelSha256']):raise ValueError('published version or label changed; review')
  print('checked',s,p,src['records'],file=sys.stderr,flush=True);return sol,channels,src
 with concurrent.futures.ThreadPoolExecutor(3) as ex: data=list(ex.map(run,JOBS))
 bins={}; sources=[]
 for s,c,src in data:bins.setdefault(str(s),{}).update(c);sources.append(src)
 (HERE/'bins.json').write_text(json.dumps(dict(schema=1,train=TRAIN,holdout=TEST,units=['meanLMSTHour','meanValue','n','min','max'],sols=bins),separators=(',',':'))+'\n');pins.write_text(json.dumps(sources,indent=2)+'\n')
if __name__=='__main__':main()
