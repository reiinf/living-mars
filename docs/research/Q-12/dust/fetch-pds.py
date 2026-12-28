"""Opt-in fetch of ONLY the predeclared public MY26 sample, no credentials. No network needed by simulation."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import urllib.request, time
ROOT='https://atmos.nmsu.edu/PDS/data/PDS4/mgs_tes_atmos_dust-ice/data_IR_Dust_Optical_Depth_Maps/MY26'
HERE=Path(__file__).resolve().parent/'pds'
SOYS=tuple(sorted(set(range(14,669,28))|{135,163,168,381,382,383}))
def get(k):
 sol,ext=k; name=f'TES_CDODMAP_IR_MY26_SOY{sol:03}.{ext}'; url=f'{ROOT}/month_{sol//56+1:02}/{name}'; out=HERE/name
 if out.exists(): return name, out.stat().st_size
 for host in ['atmos.nmsu.edu','pds-atmospheres.nmsu.edu']*2:
  try:
   req=urllib.request.Request(url.replace('atmos.nmsu.edu',host),headers={'User-Agent':'Mars-Q12 independent research sample'})
   with urllib.request.urlopen(req,timeout=20) as r:b=r.read()
   if ext=='dat' and (not b.startswith(b'LON LAT CDODNUM') or len(b)<200000):raise ValueError('bad or partial map')
   if ext=='txt' and not b.startswith(b'START_DATE_TIME'):raise ValueError('bad ancillary')
   if ext=='xml' and b.find(b'CDOD at 9.3 micron')<0:raise ValueError('bad label')
   out.write_bytes(b);return name,len(b)
  except Exception as e:err=e
 return name,str(err)
if __name__=='__main__':
 HERE.mkdir(exist_ok=True)
 with ThreadPoolExecutor(max_workers=8) as x:
  for name,n in x.map(get,[(sol,ext) for sol in SOYS for ext in ['dat','txt']]+[(168,'xml')]):print(name,n,flush=True)
