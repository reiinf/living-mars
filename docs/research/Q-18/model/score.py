#!/usr/bin/env python3
"""Temperature-only Q18 scoring: no new phase/mass series read. No fitted offsets/clock shifts."""
from pathlib import Path
import math, json, gzip, hashlib, argparse
import numpy as np
from collections import defaultdict
HERE=Path(__file__).parent
H=24.;DAY=86400.;SOL=88775.;C316=1.438776877*316
sha=lambda b:hashlib.sha256(b).hexdigest()
ROOT=next((x for x in [HERE.joinpath('../../../../docs/research/Q-17').resolve(),HERE.parent/'mars-live-q17/docs/research/Q-17'] if (x/'observations/tes.json').exists()),None)
def array(path,shape,expected):
 b=gzip.decompress(path.read_bytes())
 if sha(b)!=expected: raise ValueError(f'Raw SHA mismatch: {path}')
 return np.frombuffer(b,dtype='<u2').reshape(shape).astype(float)/100
def circ(x):return (x+180)%360-180
def sgroup(lt):return 'day-clock' if 6<=lt<18 else 'night-clock'
def mcs_brightness(T,e):return C316/math.log1p(math.expm1(C316/T)/e)
def interp_locator(ls,ix,lt,ls_vec):
 # Model Ls stored at Earth-day center = day + .5. Basis is clock geometry only.
 # Recover actual absolute local hour; each adjacent sample gets its own Earth-day bin.
 us=np.unwrap(np.array(ls_vec)*math.pi/180)*180/math.pi
 x=ls+360*round((float(np.mean(us))-ls)/360)
 if x<us[0]:x+=360
 if x>us[-1]:
  if x-us[-1]>1.: x-=360
  else:x=us[-1]
 if x<us[0] or x>us[-1]:return None
 phase=float(np.interp(x,us,np.arange(len(us))+.5)); off=24*(ix%12+.5)/12
 center=24*phase*DAY/SOL+off
 abslt=lt+24*round((center-lt)/24)
 for t in (abslt,abslt+24,abslt-24):
  h0=math.floor(t+1e-10);h1=h0+1; f=max(0.,t-h0)
  t0=(h0-off)*SOL/(24*DAY);t1=(h1-off)*SOL/(24*DAY)
  d0,d1=math.floor(t0+1e-10),math.floor(t1+1e-10)
  if min(d0,d1)<0 or max(d0,d1)>=len(us):continue
  tmatch=t0+(t1-t0)*f; match=float(np.interp(tmatch,np.arange(len(us))+.5,us));err=abs(circ(match-ls))
  if err>1:continue
  return ((d0,ix,h0%24),(d1,ix,h1%24),f,err,tmatch,match%360)
 return None
def sample(a,loc):
 p,q,f,*_=loc
 if a[p]<=0 or a[q]<=0:return None
 return float(a[p]*(1-f)+a[q]*f)
def sample_brightness(a,loc,kind):
 p,q,f,*_=loc
 if a[p]<=0 or a[q]<=0:return None
 if kind=='MCS':
  u=(1-f)/math.expm1(C316/a[p])+f/math.expm1(C316/a[q]); return C316/math.log1p(1/u)
 return ((1-f)*a[p]**4+f*a[q]**4)**.25
def canonical(sensor,raw,r):
 return dict(id=sha((sensor+json.dumps(raw,sort_keys=True,separators=(',',':'))).encode())[:20],sensor=sensor,**r)
def tes_rows():
 if ROOT is None:raise ValueError('Q17 observations missing')
 raw=(ROOT/'observations/tes.json').read_bytes()
 if sha(raw)!='0c9fd4c9d6a575e10f0fa9bb331520b6d89eff94eeed23d717cc08ee2693a339':raise ValueError('Q17 TES fixture changed')
 obj=json.loads(raw)
 for r in obj['rows']:
  yield canonical('TES',r,dict(year=r['my'],lat0=r['lat0'],lon0E=r['lon0E'],Ls=r['LsMean'],LT=r['LtMean'],Tb=r['TbK'],nPass=r['nPass'],sourceBlock=str(r['v']),role='development',support=r['nGeometry'],LsSpan=[r['LsMin'],r['LsMax']],LTSpan=[r['LtMin'],r['LtMax']]))
def mcs_rows(path):
 # Explicit source schema mapping; no inference of longitude sign or sector order.
 obj=json.loads(path.read_text())
 for r in obj['rows']:
  if not 0<=r['sector']<24:raise ValueError('bad MCS sector')
  # The source aggregation order is northern belt FIRST. Preserve explicit geography.
  lat0=-55 if r['sector']<12 else -60;lon0=(r['sector']%12)*30
  if not (lat0-1e-6<=r['latMean']<lat0+5+1e-6 and lon0-1e-6<=r['lonMean']<lon0+30+1e-6 and r['lsBin']<=r['LsMean']<r['lsBin']+10 and r['my'] in (32,35)):
   raise ValueError('MCS geometry, bin or year inconsistent with declared sector')
  primary=r['selection']=='warm' and r['view']=='nadir' and r['nPass']>=2
  if r['selection']=='warm' and not primary and not (r['view']=='oblique' and r['nPass']>=2): continue
  if r['selection']=='allqc' and r['view'] not in ('nadir','oblique'):raise ValueError('unknown MCS view')
  yield canonical('MCS',r,dict(year=r['my'],lat0=lat0,lon0E=lon0,Ls=r['LsMean'],LT=r['LTMean'],Tb=r['T'],nPass=r['nPass'],sourceBlock=str(r['lsBin']),role=('holdout' if r['my']==32 else 'reserve-MY'+str(r['my'])) if primary else (('diagnostic-oblique-warm' if r['selection']=='warm' else 'diagnostic-'+r['view'])+'-MY'+str(r['my'])),support=r['n'],nDates=r['nDates'],phase=r['phase'],sourceView=r['view'],sourceSelection=r['selection']))

def summarize(rr,values,groups):
 if not rr:return None
 d=np.array(values)-np.array([r['Tb'] for r in rr]);units=defaultdict(list)
 for r,v in zip(rr,d):units[groups(r)].append(float(v))
 vals=np.array([np.sqrt(np.mean(np.square(v))) for v in units.values()])
 return dict(n=len(rr),blocks=len(units),passes=sum(r['nPass'] for r in rr),bias=float(d.mean()),mae=float(np.mean(abs(d))),rmse=float(np.sqrt(np.mean(d*d))),balancedRMSE=float(np.mean(vals)),blockRMSE={str(k):float(np.sqrt(np.mean(np.square(v)))) for k,v in sorted(units.items())})
def fit_rows(rows,caseNames):
 gtime=lambda r: r.get('phase',sgroup(r['LT']))
 summary={}
 for role in ['development','holdout','reserve-MY35']+sorted({r['role'] for r in rows if r['role'].startswith('diagnostic-')}):
  rr=[r for r in rows if r['role']==role and r['matched']]
  if not rr:summary[role]={'n':0,'cases':{}};continue
  width=90 if role=='development' else 30
  group=lambda r:(int(r['Ls']//width)*width,r['lat0'],gtime(r))
  phases=defaultdict(set)
  for r in rr:phases[(r['lat0'],r['lon0E'],int(r['Ls']//10))].add(gtime(r))
  xx={'n':len(rr),'nSectors':len({(r['lat0'],r['lon0E']) for r in rr}),'nPairedCellBins':sum(len(v)>=2 for v in phases.values()),'nPrimaryBlocks':len(set(int(r['Ls']//width) for r in rr)),'maxLsError':max(r['match']['LsError'] for r in rr),'cases':{}}
  for name in caseNames:
   out={}
   for eps in [1.,.95]:
    e='eps'+str(eps); vv=[r['pred'][name][e] for r in rr]
    a=summarize(rr,vv,group);a['byBelt']={str(b):summarize([r for r in rr if r['lat0']==b],[v for r,v in zip(rr,vv) if r['lat0']==b],group) for b in sorted(set(r['lat0'] for r in rr))}
    a['byTime']={sg:summarize([r for r in rr if gtime(r)==sg],[v for r,v in zip(rr,vv) if gtime(r)==sg],group) for sg in sorted(set(gtime(r) for r in rr))}
    a['leaveOneSeason']={str(s):summarize([r for r in rr if int(r['Ls']//width)*width!=s],[v for r,v in zip(rr,vv) if int(r['Ls']//width)*width!=s],group) for s in sorted(set(int(r['Ls']//width)*width for r in rr))}
    out[e]=a
   out['operatorScoreShiftK']=abs(out['eps1.0']['balancedRMSE']-out['eps0.95']['balancedRMSE'])
   xx['cases'][name]=out
  xx['rankings']={e:sorted([k for k in caseNames if k!='PQ19Conditional'],key=lambda k:xx['cases'][k][e]['balancedRMSE']) for e in ['eps1.0','eps0.95']}
  summary[role]=xx
 return summary
def run(work,obs,out,reserve=None):
 index=json.loads((work/'temperature-index.json').read_text());shape=index['meta']['shape'];ls=index['meta']['Ls'];assert shape[0]==len(ls)
 cases={};skip=[]
 for k,c in index['checks'].items():
  if c['cfg']['n']==1:skip.append(k);continue
  a=array(work/(k+'.temp.u16le.gz'),shape,c['temperatureRawSHA']);bol=mc=a
  if c['cfg']['kind']=='pq19':
   mc=array(work/(k+'.B316.u16le.gz'),shape,c['B316RawSHA']);bol=array(work/(k+'.Bbolo.u16le.gz'),shape,c['BboloRawSHA'])
  cases[k]=(a,mc,bol)
 rows=list(tes_rows())+(list(mcs_rows(obs)) if obs else [])+(list(mcs_rows(reserve)) if reserve else [])
 for r in rows:
  if not (-60<=r['lat0']<-50 and r['lon0E'] in list(range(0,360,30)) and 0<=r['LT']<24 and 100<r['Tb']<350):
   raise ValueError('Source geometry or temperature invalid: '+str(r))
  ix=int((r['lat0']+60)/5)*12+int(r['lon0E']/30);loc=interp_locator(r['Ls'],ix,r['LT'],ls);r['matched']=False
  if loc is None:r['reason']='no time/season support';continue
  p,q,f,e,tmatch,match=loc;r['match']={'p':p,'q':q,'f':f,'LsError':e,'actualEarthDay':tmatch,'LsInterpolated':match}
  vals={}
  for n,(a,mc,bol) in cases.items():
   t=sample(a,loc);source=sample_brightness(mc if r['sensor']=='MCS' else bol,loc,r['sensor']) if n=='PQ19Conditional' else t
   if t is None or source is None:break
   ee=mcs_brightness(source,.95) if r['sensor']=='MCS' else source*.95**.25
   vals[n]={'Ts':round(t,4),'eps1.0':round(source,4),'eps0.95':round(ee,4)}
  if len(vals)!=len(cases):r['reason']='incomplete common model samples';continue
  r['matched']=True;r['pred']=vals
 rr=fit_rows(rows,list(cases));output={'method':'No fitted time or brightness offsets. Common matched rows; actual adjacent physical-sol hour interpolation, weighted equal heat-RMSE groups by Ls season block × belt × local clock day/night. PQ19 map shares MCS inversion lineage, scores diagnostic not independent holdout. ε=.95 and1 emitted-only proxy; reflection, channel response, atmospheric uncertainty and true footprint representativeness not closed.','indexSHA':sha((work/'temperature-index.json').read_bytes()),'sourceMcsSha':sha(obs.read_bytes()) if obs else None,'sourceReserveSha':sha(reserve.read_bytes()) if reserve else None,'excludedDailyCases':skip,'nRows':len(rows),'unmatched':sum(not r['matched'] for r in rows),'summary':rr}
 out.mkdir(parents=True,exist_ok=True)
 payload=(json.dumps(rows,separators=(',',':'),allow_nan=False)+'\n').encode()
 (out/'temperature-pairs.json.gz').write_bytes(gzip.compress(payload,mtime=0));output['pairRawSHA']=sha(payload)
 result=(json.dumps(output,separators=(',',':'),allow_nan=False)+'\n').encode()
 (out/'temperature-scores.json.gz').write_bytes(gzip.compress(result,mtime=0))
 # Keep a compact summary with no huge per-block repetition; detail in gz.
 brief={'method':output['method'],'detailRawSHA':sha(result),'pairRawSHA':output['pairRawSHA'],'nRows':output['nRows'],'unmatched':output['unmatched'],'sourceMcsSha':output['sourceMcsSha'],'sourceReserveSha':output['sourceReserveSha'],'roles':{}}
 for role,v in rr.items():
  zz={k:z for k,z in v.items() if k not in ('cases','rankings')};zz['metrics']={}
  for e,ranks in v.get('rankings',{}).items():
   vals=[(n,v['cases'][n][e]['balancedRMSE']) for n in ranks]
   zz['metrics'][e]={'leaderboard':[[k,round(x,6)]for k,x in vals],'within2K':[k for k,x in vals if x<=vals[0][1]+2.], 'PQ19_diagnostic':v['cases']['PQ19Conditional'][e]['balancedRMSE'] if 'PQ19Conditional' in v['cases'] else None}
  brief['roles'][role]=zz
 (out/'summary.json').write_text(json.dumps(brief,indent=2,allow_nan=False)+'\n')
 
 print([(k,v['n'],[(n,round(v['cases'][n]['eps1.0']['balancedRMSE'],2)) for n in v.get('rankings',{}).get('eps1.0',[])[:6]]) for k,v in rr.items()])
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--work',type=Path,default=HERE/'work');p.add_argument('--mcs',type=Path);p.add_argument('--mcs-reserve',type=Path);p.add_argument('--out',type=Path,default=HERE);args=p.parse_args();run(args.work,args.mcs,args.out,args.mcs_reserve)
