#!/usr/bin/env python3
"""Public MGS RSS independent polar-night sample; metadata-only fixed selection."""
from pathlib import Path
import csv,math,json,hashlib,subprocess,concurrent.futures,datetime,os,tarfile,gzip,io
here=Path(__file__).resolve().parent
root=Path(os.environ.get('MARS_Q16_ROOT',here/'../mars-live-q15')).resolve()
if not (root/'docs/research/Q-12/audit/selected.json').exists():
 root=here.parents[3]
base='https://atmos.nmsu.edu/PDS/data/mors_1101/'
work=here/'working';work.mkdir(exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest()
catalog=('ocs/801g09aa.ocs','catalog.ocs','ed88ce34ba3a008990435b25880640ac1fd6304ea05fdb60183c422ba18e7a1a')
index=('index/index.tab','index.tab','8d641f1cc29335ae298e5a59fb192770259d25b842cb45d09f0a3e4f0161ad99')
def acquire(path,dest,sha=None):
 dest.parent.mkdir(exist_ok=True,parents=True)
 if not dest.exists():
  subprocess.run(['curl','-fsSL','--retry','2','--connect-timeout','10','--max-time','90',base+path,'-o',str(dest)+'.tmp'],check=True)
  Path(str(dest)+'.tmp').replace(dest)
 data=dest.read_bytes()
 if sha and H(data)!=sha:raise ValueError('unexpected public PDS digest '+path)
 return data
raw,idx=[acquire(p,work/f,h) for p,f,h in (catalog,index)]
old=json.loads((root/'docs/research/Q-12/audit/selected.json').read_text())
exclude={x['id'] for x in old['selected']}|{'3135c15a.tps','5091l4ba.tps'}
forbid=[datetime.datetime(2003,5,15),datetime.datetime(2005,4,1)]
mapping={}
for r in csv.reader(idx.decode().splitlines(),skipinitialspace=True):
 if len(r)==6 and r[2].strip().lower().endswith('.tps'):
  mapping[r[2].strip().lower()]=r[1].strip().lower().replace('.lbl','.tps')
meta={}
for r in csv.reader(raw.decode().splitlines(),skipinitialspace=True):
 if len(r)!=34:continue
 try:
  file=r[32].strip().lower();lat=float(r[7]);lon=float(r[9])%360;ls=float(r[14]);year=int(r[13]);sun=float(r[24]);ps=float(r[17]);psig=float(r[18]);rows=int(r[33]);t=datetime.datetime.fromisoformat(r[2]);lt=float(r[23])
 except ValueError:continue
 if file in exclude or any(abs((t-d).total_seconds())<=10*86400 for d in forbid):continue
 if not(66<=abs(lat)<=90 and 0<=ls<=360 and 0<=sun<=180 and sun>=95 and 0<=lt<=24 and 100<=ps<=1400 and 0<psig<.1*ps and rows>=20 and file in mapping):continue
 dec=math.degrees(math.asin(math.sin(math.radians(25.2))*math.sin(math.radians(ls))))
 if lat*dec>=0 or abs(lat)<=90-abs(dec):continue
 k=f'{year}:{"S" if lat<0 else "N"}:{min(85,int(abs(lat)//5)*5)}:{int(ls//20)*20}'
 m={'id':file,'path':mapping[file],'utc':r[2],'lat':lat,'eastLon':lon,'ls':ls,'lt':lt,'sza':sun,'MY':year,'psPa':ps,'sigmaPsPa':psig,'radiusM':float(r[15]),'nRows':rows,'stratum':k}
 meta.setdefault(k,[]).append(m)
chosen=[]
for k,v in sorted(meta.items()):
 v.sort(key=lambda x:H(('Q16-POLAR-DARK-RO-v1|'+x['id']).encode()))
 picks=[]
 # Prefer different 120-degree longitude sectors, then deterministic fill.
 for x in v:
  if len({int(y['eastLon']//120) for y in picks}|{int(x['eastLon']//120)})>len(picks):
   picks.append(x)
  if len(picks)==3:break
 for x in v:
  if len(picks)==3:break
  if x not in picks:picks.append(x)
 chosen.extend(picks)
print('catalog eligible',sum(map(len,meta.values())),'groups',len(meta),'selected',len(chosen),flush=True)
def fetch(m):
 try:
  data=acquire(m['path'],work/m['id'])
  return {**m,'sha256':H(data),'bytes':len(data)}
 except Exception as e:return {**m,'error':str(e)}
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:res=list(ex.map(fetch,chosen))
if any('error' in r for r in res):raise RuntimeError('missing selected samples: '+str([x['id'] for x in res if 'error'in x]))
manifest={'catalog':{'url':base+catalog[0],'sha256':catalog[2]},'index':{'url':base+index[0],'sha256':index[2]},'pinnedPriorSelectionSHA256':H((root/'docs/research/Q-12/audit/selected.json').read_bytes()),'countsByStratum':{k:len(v)for k,v in sorted(meta.items())},'profiles':res}
(here/'ro-manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
# Portable exact whole files, no archive paths from untrusted input.
with open(here/'ro-samples.tar.gz','wb') as fp:
 with gzip.GzipFile(fileobj=fp,mode='wb',mtime=0,filename='') as gz:
  with tarfile.open(fileobj=gz,mode='w',format=tarfile.USTAR_FORMAT) as tar:
   for m in res:
    data=(work/m['id']).read_bytes()
    info=tarfile.TarInfo(m['id']);info.size=len(data);info.mtime=0;info.mode=0o644
    tar.addfile(info,io.BytesIO(data))
print('archive',H((here/'ro-samples.tar.gz').read_bytes()),(here/'ro-samples.tar.gz').stat().st_size)
