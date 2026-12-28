"""Fetch bounded primary PDS products. Verify labels before accepting numeric data."""
import csv,hashlib,io,pathlib,re,subprocess,concurrent.futures as cf,time,xml.etree.ElementTree as ET,json,sys
ROOT=pathlib.Path(__file__).parent
WORK=ROOT/'work';WORK.mkdir(exist_ok=True)
PHX='https://pds-geosciences.wustl.edu/phx/phx-m-meca-4-nirdr-v1/phxmec_1xxx/data_tecp_rhs/phx_tecp_rhs_recalibration_2019_curated'
MEDA='https://atmos.nmsu.edu/PDS/data/PDS4/Mars2020/mars2020_meda/'
SOLS=list(range(138,149))+list(range(290,301))+[345,346]
PRODUCTS={'CAL':['ATS','TIRS'],'DER':['RHS','PS','WS','ANCILLARY']}
def get(url,p):
 if p.exists() and p.stat().st_size>0:return p.read_bytes()
 tmp=p.with_suffix(p.suffix+'.tmp')
 for n in range(3):
  r=subprocess.run(['curl','-fsSL','--connect-timeout','20','--max-time','120',url,'-o',str(tmp)],capture_output=True)
  if r.returncode==0 and tmp.exists() and tmp.stat().st_size>0:
   data=tmp.read_bytes()
   if not data.lstrip().startswith((b'<!DOCTYPE html',b'<html')) or p.suffix=='.html':tmp.replace(p);return data
  time.sleep(1+n)
 raise RuntimeError(f'failed {url}: {r.stderr.decode(errors="replace")}')
def base(sol,lev):
 b,e=(90,179) if sol<180 else (180,299) if sol<300 else (300,419)
 return f'{MEDA}data_{"calibrated" if lev=="CAL" else "derived"}_env/sol_{b:04}_{e:04}/sol_{sol:04}/'
def inventory(sol,lev):
 u=base(sol,lev);l=get(u,WORK/f'list-{sol}-{lev}.html').decode(); out=[]
 for p in PRODUCTS[lev]:
  pattern=r'href="(WE__'+f'{sol:04}'+r'_+'+lev+'_'+p+r'_+P(\d+)\.xml)"'
  found=re.findall(pattern,l,re.I)
  if found:
   name,ver=max(found,key=lambda z:int(z[1]));out.append((sol,lev,p,u,name))
  else:print(f'not available {sol} {lev}_{p}',flush=True)
 return out

def job(t):
 sol,lev,prod,url,name=t;meta={'sol':sol,'product':lev+'_'+prod,'url':url+name[:-4]+'.CSV','labelUrl':url+name}
 try:
  a=get(url+name,WORK/name);root=ET.fromstring(a);val=lambda x:root.findtext('.//{*}'+x)
  file=val('file_name');n=int(root.findtext('.//{*}Table_Delimited/{*}records'));md5=val('md5_checksum');p=WORK/file
  raw=get(url+file,p)
  if hashlib.md5(raw).hexdigest()!=md5:
   # never promote a partial wget cache to a valid source. Redownload once.
   tmp=p.with_suffix('.bad');p.replace(tmp);raw=get(url+file,p)
  if hashlib.md5(raw).hexdigest()!=md5:raise ValueError('MD5 label mismatch')
  assert raw.count(b'\n') in (n+1,n), (file,n,raw.count(b'\n'))
  meta.update(file=file,label=name,n=n,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),md5=md5,labelSha256=hashlib.sha256(a).hexdigest(),startUtc=val('start_date_time'),stopUtc=val('stop_date_time'))
 except Exception as e:meta['error']=str(e)
 print(meta,flush=True);return meta
if __name__=='__main__':
 if sys.argv[1:]==['phoenix']:
  raw=get(PHX+'.csv',WORK/'phoenix.csv');a=get(PHX+'.xml',WORK/'phoenix.xml');root=ET.fromstring(a);n=int(root.findtext('.//{*}Table_Delimited/{*}records'));assert len(raw.splitlines())==n
  print(n,hashlib.sha256(raw).hexdigest())
 else:
  sols=SOLS if not sys.argv[1:] else list(map(int,sys.argv[1:]))
  with cf.ThreadPoolExecutor(12) as ex:
   jobs=[]
   for f in ex.map(lambda t:inventory(*t),[(s,l) for s in sols for l in PRODUCTS]):jobs.extend(f)
  # Prioritize pressure, humidity and geometry; don't wait all files to use verified ones.
  jobs.sort(key=lambda t:(t[0],['RHS','PS','ATS','TIRS','WS','ANCILLARY'].index(t[2])))
  with cf.ThreadPoolExecutor(12) as ex:
   for z in ex.map(job,jobs):
    with open(WORK/'inventory.jsonl','a') as f:f.write(json.dumps(z)+'\n')
