#!/usr/bin/env python3
"""Read PDS MET reduced 512-second files and Telltale wind archive; do not infer missing products."""
import csv,concurrent.futures,hashlib,json,re,time
from pathlib import Path
from urllib.request import urlopen,Request
from urllib.error import URLError
import argparse
C='https://atmos.nmsu.edu/PDS/data/PDS4/PHX/'
I='https://pds-atmospheres.nmsu.edu/data_and_services/atmospheres_data/phoenix/Phoenix_met_data_reduced.csv'
def get(cache,name,url,tries=3):
 p=cache/name
 if not p.exists():
  for k in range(tries):
   try:
    with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=30)as r:
     b=r.read(8_000_001)
    if len(b)>8_000_000 or len(b)==0:raise ValueError('size')
    p.write_bytes(b);break
   except (URLError,TimeoutError,ValueError) as e:
    if k==tries-1:raise
    time.sleep(2**k)
 b=p.read_bytes()
 return dict(file=name,url=url,sha256=hashlib.sha256(b).hexdigest(),bytes=len(b))
def main():
 a=argparse.ArgumentParser();a.add_argument('cache',type=Path);a.add_argument('manifest',type=Path);p=a.parse_args();p.cache.mkdir(exist_ok=True,parents=True)
 md=[get(p.cache,'met-index.csv',I),get(p.cache,'TELLTALE.TAB',C+'tt_bundle/data-derived/TELLTALE.TAB'),get(p.cache,'TELLTALE.xml',C+'tt_bundle/data-derived/TELLTALE.xml')]
 ii=list(csv.DictReader((p.cache/'met-index.csv').open()))
 names=[r['FILE_NAME'] for r in ii if re.match(r'MS\d{3}RML',r['FILE_NAME']) and 49<=int(r['FILE_NAME'][2:5])<=119]
 # 49 included because many observing sessions continue into the following sol.
 jobs=[(n[:n.rfind('.')]+suffix,C+'met_bundle/data_reduced/RDR/'+n[:5]+'/'+n[:n.rfind('.')]+suffix) for n in names for suffix in ['.TAB','.xml']]
 def fetch(x):
  try:return get(p.cache,*x)
  except Exception as e:return dict(file=x[0],url=x[1],status='unavailable',error=str(e))
 with concurrent.futures.ThreadPoolExecutor(12)as t:
  for v in t.map(fetch,jobs):md.append(v);print(v['file'],v.get('status','OK'),flush=True)
 p.manifest.write_text(json.dumps({'indexRangeSol':[49,119],'files':md},indent=2)+'\n')
if __name__=='__main__':main()
