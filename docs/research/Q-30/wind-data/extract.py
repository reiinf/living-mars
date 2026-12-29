"""Reproduce near-surface observational controls from the NASA PDS archives.
Network only if --fetch supplied; raw files kept outside the git package.
"""
import argparse, csv, hashlib, json, math, statistics, urllib.request
from pathlib import Path
from collections import defaultdict, Counter
import numpy as np
URLS = {
 'vl_tbin.dat': 'https://pdsatmospheres.nmsu.edu/PDS/data/vl_1001/data/vl_tbin.dat',
 'vl_tbin.lbl': 'https://atmos.nmsu.edu/PDS/data/vl_1001/data/vl_tbin.lbl',
 'meda36.csv': 'https://atmos.nmsu.edu/PDS/data/PDS4/Mars2020/mars2020_meda/data_derived_env/sol_0000_0089/sol_0036/WE__0036___________DER_WS__________________P02.CSV',
 'meda81.csv': 'https://atmos.nmsu.edu/PDS/data/PDS4/Mars2020/mars2020_meda/data_derived_env/sol_0000_0089/sol_0081/WE__0081___________DER_WS__________________P02.CSV',
 'meda135.csv': 'https://atmos.nmsu.edu/PDS/data/PDS4/Mars2020/mars2020_meda/data_derived_env/sol_0090_0179/sol_0135/WE__0135___________DER_WS__________________P03.CSV',
}
a=argparse.ArgumentParser();a.add_argument('raw',type=Path);a.add_argument('--fetch',action='store_true');p=a.parse_args();p.raw.mkdir(parents=True,exist_ok=True)
if p.fetch:
 for fn,url in URLS.items():
  with urllib.request.urlopen(url,timeout=60) as r: (p.raw/fn).write_bytes(r.read())
raw={fn:dict(url=url,sha256=hashlib.sha256((p.raw/fn).read_bytes()).hexdigest(),bytes=(p.raw/fn).stat().st_size) for fn,url in URLS.items()}
R=defaultdict(list); flags=Counter()
for l in (p.raw/'vl_tbin.dat').read_text().splitlines():
 assert len(l)==147
 sc=l[:4].strip(); fl=l[61:64].strip();flags[sc,fl]+=1
 if fl or not int(l[27:32]): continue
 ls=float(l[6:14]); yr=int(l[4:6]); sol=int(l[14:19]); hour=int(l[19:22]); u,v,s=[float(l[a:b]) for a,b in [(37,43),(49,55),(64,70)]]
 if not 0<=s<100: continue
 assert sc in ('VL1','VL2') and 0<=ls<360
 R[sc,yr,int(ls//90),7<=hour<=19].append((u,v,s))
def stats(a):
 a=np.array(a);return dict(n=len(a),mean=a.mean(axis=0).tolist(),speed_p10_p50_p90=np.quantile(a[:,-1],[.1,.5,.9]).tolist())
groups=[dict(site=sc,mission_year=yr,ls_min=q*90,day_bin=day,**stats(a)) for (sc,yr,q,day),a in sorted(R.items())]
heldouts=[]
for (sc,yr,q,day),a in sorted(R.items()):
 if yr!=2 or (sc,1,q,day) not in R:continue
 b=np.array(R[sc,1,q,day]);target=np.array(a)
 approx=b.mean(axis=0); baseline=np.mean(np.concatenate([v for k,v in R.items() if k[:2]==(sc,1)]),axis=0)
 rmse=lambda pr: float(np.sqrt(np.mean(np.sum((target[:,:2]-pr[:2])**2,axis=1))))
 heldouts.append(dict(site=sc,ls_min=q*90,day_bin=day,n=len(a),vector_rmse_seasonal=rmse(approx),vector_rmse_annual=rmse(baseline),vector_rmse_zero=rmse(np.zeros(3)),vector_rmse_reversed=rmse(-approx)))
cross_site=[]
for day in (False,True):
 train=np.array(R["VL1",1,1,day]);target=np.array(R["VL2",1,1,day]);pred=train.mean(axis=0)[:2]
 rmse=lambda pr: float(np.sqrt(np.mean(np.sum((target[:,:2]-pr)**2,axis=1))))
 cross_site.append(dict(train="VL1",test="VL2",mission_year=1,ls_min=90,day_bin=day,n=len(target),rmse_transfer=rmse(pred),rmse_zero=rmse(np.zeros(2))))
meda=[]
for sol,ls in [(36,23.16),(81,44.21),(135,68.67)]:
 with (p.raw/f'meda{sol}.csv').open() as f:
  x=list(csv.DictReader(f))
 chosen=defaultdict(list)
 for r in x:
  s=float(r['HORIZONTAL_WIND_SPEED'])
  if r['ROVER_STILL']!='1' or not 0<=s<999999999:continue
  # Absolute LTST sol can differ from LMST file sol, take its own clock hour.
  hr=int(r['LTST'].split()[1].split(':')[0])
  chosen[6<=hr<18].append(s)
 for day,a in sorted(chosen.items()):
  meda.append(dict(sol=sol,ls_midpoint=ls,day=day,rows_total=len(x),n=len(a),mean_speed=float(np.mean(a)),speed_p10_p50_p90=np.quantile(a,[.1,.5,.9]).tolist(),fraction_gt_10=float(np.mean(np.array(a)>10))))
print(json.dumps(dict(raw=raw,viking=groups,viking_flags=[{'site':k[0],'flag':k[1],'n':v} for k,v in sorted(flags.items())],heldout=heldouts,cross_site=cross_site,meda=meda),indent=2))
