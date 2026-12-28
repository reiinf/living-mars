#!/usr/bin/env python3
'''Download publicly advertised scientific map/data products to a local working directory; no credentials; hard fail on HTTP/format errors.'''
from pathlib import Path
import urllib.request as U, urllib.parse as P
import argparse, concurrent.futures as C, time, os, json, hashlib, re, xml.etree.ElementTree as ET
H=Path(__file__).resolve().parent
MAP='https://ms-mars.mars.asu.edu/'
BASE='https://pds-geosciences.wustl.edu/mgs/mgs-m-tes-3-tsdr-v2'
LAY='crism_co2_frost_probability_ls_{}-{}'
sha=lambda x: hashlib.sha256(x).hexdigest()
def mapurl(layer,box,w,h,format='vicar'):
 return MAP+'?'+P.urlencode(dict(SERVICE='WMS',VERSION='1.1.1',REQUEST='GetMap',SRS='EPSG:4326',LAYERS=layer,STYLES='',FORMAT='image/'+format,BBOX=','.join(map(str,box)),WIDTH=w,HEIGHT=h),safe='/:,')
def urltes(v,k):return f'{BASE}/mgst_{v}/data/mars/{k}{v%1000:03d}01.tab'
def check_payload(x,magic):
 assert x.startswith(magic),f'bad product magic: {x[:60]!r}'
 if magic==b'LBLSIZE':
  header=x[:1200].decode('ascii','ignore'); num=lambda k:int(re.search(r'(?<![A-Z])'+k+r'\s*=\s*(\d+)',header)[1]);total=num('LBLSIZE')+(num('NL')*num('NB')+num('NLB'))*num('RECSIZE'); assert len(x)==total,(len(x),total)
 if magic==b'PDS_VERSION':
  header=x[:1800].decode('ascii','ignore');num=lambda k:int(re.search(r'^'+k+r'\s*=\s*(\d+)',header,re.M)[1]);assert len(x)==num('FILE_RECORDS')*num('RECORD_BYTES')

def fetch(d,name,url,magic):
 p=d/name
 if p.exists():
  try: check_payload(p.read_bytes(),magic);return p
  except (AssertionError,TypeError,AttributeError): pass
 for n in range(3):
  try:
   req=U.Request(url,headers={'Accept-Encoding':'identity','User-Agent':'LivingMars-scientific-validation/1.0'})
   with U.urlopen(req,timeout=140) as r:x=r.read()
   check_payload(x,magic)
   (d/(name+'.part')).write_bytes(x);os.replace(d/(name+'.part'),p);return p
  except Exception as e:
   if n==2:raise
   time.sleep(2**n)
def caplayer(d):
 q='?SERVICE=WMS&VERSION=1.1.1&REQUEST=GetCapabilities'; p=fetch(d,'cap.xml',MAP+q,b'<?xml');x=ET.parse(p);layers=[(n.findtext('Name'),n.findtext('Title')) for n in x.findall('.//Layer')];return layers
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('mode',choices=['probe','tes','crism','cap']);a.add_argument('--work',type=Path,default=H/'work');a.add_argument('--ppd',type=int,default=4);a.add_argument('--jobs',type=int,default=3);aa=a.parse_args();d=aa.work;d.mkdir(parents=True,exist_ok=True)
 if aa.mode=='cap':
  print([z for z in caplayer(d) if ('mola' in str(z[0]).lower() and ('elev' in str(z[0]).lower() or '128' in str(z[0])))][:25]);exit()
 if aa.mode=='tes':jobs=[(f'{k}{v}.tab',urltes(v,k),b'PDS_VERSION') for v in range(1290,1357,6) if v!=1332 for k in ('geo','bol')]
 elif aa.mode=='probe':jobs=[('example.vic',mapurl(LAY.format(90,100),[-180,-60,180,-50],360,10),b'LBLSIZE')]
 else:jobs=[(f'c_{ls:03}_{aa.ppd}ppd.vic',mapurl(LAY.format(ls,ls+10),[-180,-60,180,-50],360*aa.ppd,10*aa.ppd),b'LBLSIZE') for ls in range(0,360,10)]
 def run(j):
  try: p=fetch(d,*j);print(p.name,p.stat().st_size,flush=True)
  except Exception as e: print('ERROR',j[0],repr(e),flush=True);return False
  return True
 with C.ThreadPoolExecutor(aa.jobs) as ex: ok=all(list(ex.map(run,jobs)))
 if not ok:exit(1)
