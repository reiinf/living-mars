#!/usr/bin/env python3
"""Deterministic metadata-only selection; no T values read from profile rows."""
import csv,hashlib,json,gzip
from pathlib import Path
from datetime import datetime
import math
here=Path(__file__).resolve().parent
key='Q12-MGS-RSS-holdout-v1'
H=lambda b:hashlib.sha256(b).hexdigest()
raw=(here/'working/801g09aa.ocs').read_bytes()
index=(here/'working/index.tab').read_bytes()
mapping={}
for r in csv.reader(index.decode('ascii').splitlines(),skipinitialspace=True):
 if len(r)==6 and r[2].strip().lower().endswith('.tps'):
  mapping[r[2].strip().lower()]=r[1].strip().lower().replace('.lbl','.tps')
meta={}
from collections import Counter
reject=Counter()
old_dates=[datetime(2003,5,15),datetime(2005,4,1)]
for r in csv.reader(raw.decode('ascii').splitlines(),skipinitialspace=True):
 if len(r)!=34:
  reject['columns']+=1;continue
 try:
  file=r[32].strip().lower();lat=float(r[7]);lon=float(r[9]);ls=float(r[14])%360
  lt=float(r[23]);sun=float(r[24]);year=int(r[13]);ps=float(r[17]);psig=float(r[18]);rows=int(r[33]);t=datetime.fromisoformat(r[2])
 except ValueError:reject['parse']+=1;continue
 if file in ['3135c15a.tps','5091l4ba.tps']or any(abs((t-d).total_seconds())<=10*86400 for d in old_dates):
  reject['previous_training_window']+=1;continue
 if not(-90<=lat<=90 and -180<=lon<=360 and 0<=float(r[14])<=360 and 0<=lt<=24 and 0<=sun<=180 and 100<=ps<=1400 and 0<psig<.1*ps and rows>=20 and file in mapping):
  reject['metadata_quality']+=1;continue
 ilat=0 if lat<-60 else 1 if lat<-20 else 2 if lat<20 else 3 if lat<60 else 4
 ilt=int((lt%24)//6);season=int(ls//90);k=f'{ilat}:{season}:{ilt}'
 m={'id':file,'path':mapping[file],'occultationUTC':r[2],'lat':lat,'lon':((lon+180)%360)-180,'ls':ls,'lt':lt%24,'sza':sun,'MY':year,'psPa':ps,'sigmaPsPa':psig,'radiusM':float(r[15]),'nRows':rows,'stratum':k}
 meta.setdefault(k,[]).append(m)
def rank(m):return H((key+'|'+m['id']).encode())
def delta(a,b):return abs(((a-b+180)%360)-180)
chosen=[]
for k,v in sorted(meta.items()):
 v.sort(key=rank)
 first=v[0];chosen.append(first)
 rest=v[1:]
 if rest:
  best=min(rest,key=lambda m:(not (m['MY']!=first['MY'] and delta(m['lon'],first['lon'])>60),not (m['MY']!=first['MY']),not(delta(m['lon'],first['lon'])>60),rank(m)))
  chosen.append(best)
D={'catalog':{'url':'https://atmos.nmsu.edu/PDS/data/mors_1101/ocs/801g09aa.ocs','sha256':H(raw),'rows':sum(1 for _ in raw.splitlines())},
'index':{'url':'https://atmos.nmsu.edu/PDS/data/mors_1101/index/index.tab','sha256':H(index),'rows':sum(1 for _ in index.splitlines())},
'selectionKey':key,'eligibleStrata':len(meta),'targetStrata':80,'metadataRejects':dict(reject),'countsByStratum':{k:len(v)for k,v in sorted(meta.items())},
'selected':chosen,'nChosen':len(chosen)}
(here/'selected.json').write_text(json.dumps(D,indent=2)+'\n')
print(json.dumps({k:v for k,v in D.items()if k not in ('selected','countsByStratum')},indent=2))
print('lat strata',Counter(x['stratum'].split(':')[0] for x in chosen))
print('season',Counter(x['stratum'].split(':')[1] for x in chosen))
print('local time',Counter(x['stratum'].split(':')[2] for x in chosen))
print('illum',Counter(('day'if x['sza']<85 else'night'if x['sza']>95 else'twilight')for x in chosen))

