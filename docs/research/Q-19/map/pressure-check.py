#!/usr/bin/env python3
"""Independent RMC corrected pressure check for first archived RMC session per locked 10-sol group; no merge."""
import argparse,csv,json,math,hashlib,xml.etree.ElementTree as ET
from pathlib import Path
from urllib.request import urlopen,Request
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from phoenix import NS,SOL,stats
HERE=Path(__file__).resolve().parent
BASE='https://atmos.nmsu.edu/PDS/data/PDS4/PHX/met_bundle/data_reduced/RDR/'
def run(cache,fetch=False,expected=None):
 idx=list(csv.DictReader((cache/'met-index.csv').open()))
 groups=[50,60,70,80,100,110]
 # Deterministic: first session in each group with both products.
 selected=[]
 for g in groups:
  avail=[i['FILE_NAME'] for i in idx if 'RMC' in i['FILE_NAME'] and g<=int(i['FILE_NAME'][2:5])<g+10 and any(j['FILE_NAME']==i['FILE_NAME'].replace('RMC','RML') for j in idx)]
  if avail:selected.append(sorted(avail)[0])
 jobs=[n.replace('.TAB',ext) for n in selected for ext in ('.TAB','.xml')]
 def get(n):
  p=cache/n;u=BASE+n[:5]+'/'+n
  if not p.exists() and fetch:
   with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=120)as r:b=r.read(8_000_001)
   if len(b)>8_000_000:raise ValueError(n+' oversize')
   p.write_bytes(b)
  b=p.read_bytes()
  h=hashlib.sha256(b).hexdigest()
  if expected and h!=expected[n]['sha256']:raise ValueError(n+' checksum')
  return dict(file=n,url=u,sha256=h,bytes=len(b))
 with ThreadPoolExecutor(4)as pool:manifest=list(pool.map(get,jobs))
 out=[];allz=[]
 for n in selected:
  l=n.replace('.TAB','.xml');xr=ET.parse(cache/l);f=[r.findtext('p:name',namespaces=NS) for r in xr.findall('.//p:Field_Character',NS)]
  assert f[:2]==['DURATION','PRESSURE'],f
  assert int(xr.findtext('.//p:File_Area_Observational/p:File/p:file_size',namespaces=NS))==(cache/n).stat().st_size
  r=np.loadtxt(cache/n,delimiter=',');l=np.loadtxt(cache/n.replace('RMC','RML'),delimiter=',')
  assert len(r)==int(xr.findtext('.//p:Table_Character/p:records',namespaces=NS))
  # Both RMC/RML share session START_UTC by exact filename stem. Aggregate same raw frame positions as RML. Banned=-1, preserve.
  delta=[];count=0;bad=0;times=[]
  for a in l:
   fl=r[(r[:,0]>=a[0]-510-1e-5)&(r[:,0]<=a[0]+1e-5)]
   if len(fl)!=256 or not np.all(np.abs(np.diff(fl[:,0])-2)<1e-5) or any((fl[:,1]<500)|(fl[:,1]>1200)):
    bad+=1;continue
   if not (500<=a[1]<=1200):bad+=1;continue
   y=float(fl[:,1].mean()-a[1]);delta.append(y);allz.append(y);times.append(a[0])
   count+=1
  out.append(dict(session=n,rmcRows=int(len(r)),rmlRows=int(len(l)),pairedComplete512sBlocks=count,missingOrInvalidBlocks=bad,correctedMinusUncorrectedPa=stats(delta),comparedDurationS=[min(times),max(times)] if times else None))
 return dict(schema='q19-phoenix-RMC-pressure-check-v1',role='Diagnostic paired correction subset; primary RML fixture unchanged',selectedGroups=groups,sources=manifest,comparison=out,allPa=stats(allz))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('cache',type=Path);p.add_argument('out',type=Path);p.add_argument('--fetch',action='store_true');p.add_argument('--reference',type=Path);a=p.parse_args()
 ref={r['file']:r for r in json.loads(a.reference.read_text())['sources']} if a.reference else None
 a.out.write_text(json.dumps(run(a.cache,a.fetch,ref),indent=2,allow_nan=False)+'\n')
