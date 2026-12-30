"""Pressure/temperature and wind tidal benchmark, not a pressure-gradient inversion."""
import argparse,hashlib,json,math,urllib.request
from pathlib import Path
from collections import defaultdict
import numpy as np
URLS={'vl_tbin.dat':'https://pdsatmospheres.nmsu.edu/PDS/data/vl_1001/data/vl_tbin.dat','vl_tbin.lbl':'https://atmos.nmsu.edu/PDS/data/vl_1001/data/vl_tbin.lbl'}
ap=argparse.ArgumentParser();ap.add_argument('raw',type=Path);ap.add_argument('--fetch',action='store_true');ap.add_argument('--min-bins',type=int,default=12);args=ap.parse_args();args.raw.mkdir(parents=True,exist_ok=True)
if args.fetch:
 for f,u in URLS.items():
  with urllib.request.urlopen(u,timeout=60) as r:(args.raw/f).write_bytes(r.read())
S=defaultdict(list)
for l in (args.raw/'vl_tbin.dat').read_text().splitlines():
 assert len(l)==147
 sc=l[:4].strip(); yr=int(l[4:6]); ls=float(l[6:14]); sol=int(l[14:19]); ix=int(l[19:22])
 u,v,w=float(l[37:43]),float(l[49:55]),float(l[64:70]); p=float(l[76:82])*100; t=float(l[85:92])
 assert 1<=ix<=25
 if l[82:85].strip() or l[99:102].strip() or int(l[32:37])<=0 or int(l[27:32])<=0 or not 100<t<350 or not 100<p<1500:continue
 # Retain clean PP+TT; wind separately if quality allows.
 wgood=not l[61:64].strip() and 0<=w<100 and abs(u)<100 and abs(v)<100
 S[sc,yr,sol].append((ls,ix,p,t,u if wgood else np.nan,v if wgood else np.nan))
def harm(ix):
 phi=2*np.pi*(ix-.5)/25
 return np.stack([np.cos(phi),np.sin(phi),np.cos(2*phi),np.sin(2*phi)],axis=-1)
D=defaultdict(list)
for (sc,yr,sol),rows in sorted(S.items()):
 if len(rows)<args.min_bins or min(sum(i*25/4 < r[1] <= (i+1)*25/4 for r in rows) for i in range(4)) < 2:continue
 a=np.array(rows)
 # choose solar quadrant of median Ls, grouping each whole sol independently
 q=int(np.median(a[:,0])//90); z=a[:,2:4]-a[:,2:4].mean(0); X=harm(a[:,1]);X-=X.mean(0)
 D[sc,yr,q].append((sol,a,z,X))
def fit(X,Y):return np.linalg.lstsq(X,Y,rcond=None)[0]
def rmse(a,b):return float(np.sqrt(np.mean((a-b)**2)))
def amps(b):
 return [{'amplitude':float(np.hypot(*b[i:i+2])),'peak_local_hour_relative_24h':float(np.arctan2(b[i+1],b[i])%(2*np.pi)/(2*np.pi)*24/(i//2+1))} for i in [0,2]]
groups=[]; tests=[]
for k,ss in sorted(D.items()):
 X=np.concatenate([s[3] for s in ss]);y=np.concatenate([s[2] for s in ss]); b=fit(X,y)
 groups.append(dict(site=k[0],year=k[1],ls_min=k[2]*90,n_sols=len(ss),n_bins=len(y),sols=[ss[0][0],ss[-1][0]],pressure_Pa=amps(b[:,0]),temperature_K=amps(b[:,1]),pressure_rmse=rmse(X@b[:,0],y[:,0]),temperature_rmse=rmse(X@b[:,1],y[:,1])))
 if k[1]!=2 or (k[0],1,k[2]) not in D:continue
 tr=D[k[0],1,k[2]];Xt=np.concatenate([s[3] for s in tr]);yt=np.concatenate([s[2] for s in tr]); pcoef=fit(Xt,yt[:,0]);bt=fit(yt[:,1,None],yt[:,0])[0]
 # temporal-only local pressure control at same station; conditional on observed test T and sol mean
 tests.append(dict(site=k[0],ls_min=k[2]*90,train_sols=len(tr),test_sols=len(ss),test_bins=len(y),harmonic_Pa_rmse=rmse(X@pcoef,y[:,0]),temperature_only_Pa_rmse=rmse(bt*y[:,1],y[:,0]),same_sol_mean_only_Pa_rmse=rmse(np.zeros(len(y)),y[:,0]),one_cycle_Pa_rmse=rmse(X[:,:2]@fit(Xt[:,:2],yt[:,0]),y[:,0]),fit_pressure_Pa_per_K=float(bt),pressure_range_p10_p50_p90_Pa=np.quantile([np.ptp(s[1][:,2]) for s in ss],[.1,.5,.9]).tolist()))
# pressure/temperature anomalies and actual measured contemporaneous wind vector: conditional empirical model
# each complete sol uses all available clean wind points, remove daily wind mean; no recovery of gradient.
def wind_rows(ss):
 X=[];Y=[];H=[]
 for sol,a,z,h in ss:
  m=np.isfinite(a[:,4:6]).all(1)
  if m.sum()<args.min_bins or min(np.sum(m&(i*25/4<a[:,1])&(a[:,1]<=(i+1)*25/4)) for i in range(4))<2:continue
  # demean over paired wind bins
  yy=a[m,4:6]; xx=z[m]; hh=h[m];Y.append(yy-yy.mean(0));X.append(xx-xx.mean(0));H.append(hh-hh.mean(0))
 return tuple(map(np.concatenate,[X,Y,H])) if X else (np.empty((0,2)),np.empty((0,2)),np.empty((0,4)))
wind=[]
for k,ss in sorted(D.items()):
 if k[1]!=2 or (k[0],1,k[2]) not in D:continue
 X,Y,H=wind_rows(ss); Xt,Yt,Ht=wind_rows(D[k[0],1,k[2]])
 if not len(X) or not len(Xt):continue
 er=lambda p:float(np.sqrt(np.mean(np.sum((p-Y)**2,axis=1))))
 wind.append(dict(site=k[0],ls_min=k[2]*90,train_bins=len(Xt),test_bins=len(X),pt_anomaly_vector_rmse=er(X@fit(Xt,Yt)),solar_harmonic_vector_rmse=er(H@fit(Ht,Yt)),zero_anomaly_vector_rmse=er(np.zeros_like(Y))))
# Strict coverage independent within-year time block control.
block=[]
for k,ss0 in sorted(D.items()):
 if k[0]!='VL2' or k[1]!=1:continue
 ss=[s for s in ss0 if len(s[1])>=20]; split=2*len(ss)//3
 if split<10 or len(ss)-split<10:continue
 tr,ts=ss[:split],ss[split:];Xt=np.concatenate([s[3] for s in tr]);yt=np.concatenate([s[2] for s in tr]);X=np.concatenate([s[3] for s in ts]);y=np.concatenate([s[2] for s in ts]);pcoef=fit(Xt,yt[:,0]);bt=fit(yt[:,1,None],yt[:,0])[0]
 block.append(dict(site=k[0],year=k[1],ls_min=k[2]*90,train_sols=len(tr),test_sols=len(ts),train_sol_range=[tr[0][0],tr[-1][0]],test_sol_range=[ts[0][0],ts[-1][0]],test_bins=len(y),harmonic_Pa_rmse=rmse(X@pcoef,y[:,0]),temperature_only_Pa_rmse=rmse(bt*y[:,1],y[:,0]),same_sol_mean_only_Pa_rmse=rmse(np.zeros(len(y)),y[:,0]),one_cycle_Pa_rmse=rmse(X[:,:2]@fit(Xt[:,:2],yt[:,0]),y[:,0])))
def pooled(rows,fields):
 return {} if not rows else {f:math.sqrt(sum(r["test_bins"]*r[f]**2 for r in rows)/sum(r["test_bins"] for r in rows)) for f in fields}
pooled_pressure=pooled(tests,['harmonic_Pa_rmse','temperature_only_Pa_rmse','same_sol_mean_only_Pa_rmse','one_cycle_Pa_rmse'])
pooled_wind=pooled(wind,['pt_anomaly_vector_rmse','solar_harmonic_vector_rmse','zero_anomaly_vector_rmse'])
print(json.dumps(dict(min_bins=args.min_bins,strict_within_year_block=block,strict_block_pooled_pressure=pooled(block,['harmonic_Pa_rmse','temperature_only_Pa_rmse','same_sol_mean_only_Pa_rmse','one_cycle_Pa_rmse']),pooled_pressure=pooled_pressure,pooled_wind=pooled_wind,raw={f:{'url':u,'bytes':(args.raw/f).stat().st_size,'sha256':hashlib.sha256((args.raw/f).read_bytes()).hexdigest()} for f,u in URLS.items()},groups=groups,pressure_tests=tests,wind_anomaly_tests=wind),indent=2))
