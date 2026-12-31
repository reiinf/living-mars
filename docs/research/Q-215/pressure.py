"""Hydrostatic pressure attribution at accepted endpoints (not measured station pressure).
Air includes suspended solid; net ground CO2 exchange changes global mass.
Latitude-band pressure is not a Viking site's actual pressure: longitudinal/terrain effects absent.
"""
from pathlib import Path
import sys,json,numpy as np
P=Path(__file__).parent.resolve();sys.path.insert(0,str(P.parent/'Q-165'));from cached import q129 as q

def run():
 j=json.loads((P/'continue-index.json').read_text());peaks=[];counts=0;worst=0.;peakPair=None;previous=None;zonal={};sums=np.zeros(3);extrema=[]
 n=q.lat>0;ss=q.lat<0; ix=lambda k:j['keys'].index(k)
 for c in j['chunks']:
  with np.load(P/c['file'],allow_pickle=False) as a:
   f=c.get('entryPrefix','');s=a[f+'states'];rec=a[f+'records'];stats=a[f+'stats']
  zon=q.q.G*s[:,:,[0,1,2,4,5,6]].sum(axis=2);p=zon@q.W
  if previous is not None:assert np.array_equal(previous,s[0]);counts+=1
  previous=s[-1].copy()
  assert abs(p[-1]-c['metrics']['P'])<1e-10;counts+=1
  # Atmos solid remains loaded; only ground exchange removes it.
  residual=np.diff(p)+q.q.G*(stats[:,ix('surfaceDm')]+stats[:,ix('groundSnow')]);worst=max(worst,float(np.max(abs(residual))));assert np.max(abs(residual))<1e-9;counts+=len(residual)
  # Hemisphere net stock attribution, not regional pressure attribution.
  dn=np.diff(s[:,:,9]@np.where(n,q.W,0));ds=np.diff(s[:,:,9]@np.where(ss,q.W,0))
  res=np.diff(p)+q.q.G*(dn+ds);assert np.max(abs(res))<1e-9;counts+=len(res)
  sums+=np.array([-q.q.G*dn.sum(),-q.q.G*ds.sum(),np.diff(p).sum()])
  extrema.append(dict(sol=c['sol'],endPressurePa=float(p[-1]),northGroundStockContributionPa=float(-q.q.G*dn.sum()),southGroundStockContributionPa=float(-q.q.G*ds.sum()),totalPa=float(p[-1]-p[0]),netSurfaceKgM2=float(stats[:,ix('surfaceDm')].sum()),grossSnowKgM2=float(stats[:,ix('groundSnow')].sum())))
  i=int(np.argmax(p));r=rec[i-1]if i else rec[0]
  peak=dict(P=float(p[i]),sol=c['sol'],endpoint=i,step=int(r[4])+int(i!=0),t=float(r[0]+r[1])if i else float(r[0]),activeForcingLs=float(q.END[int(r[2])]),beforePa=float(p[i-1])if i else None,afterPa=float(p[i+1])if i<len(p)-1 else None)
  if not peaks or peak['P']>max(z['P']for z in peaks):peakPair=(s[max(0,i-1):min(len(s),i+2)].copy(),p[max(0,i-1):min(len(p),i+2)].copy())
  peaks.append(peak)
  for i,r in enumerate(rec):
   if r[3]-r[1]<=1e-7:
    k=int(r[2]);zonal[k]=(float(q.END[k]),zon[i+1].copy(),float(p[i+1]))
 assert abs(sums[:2].sum()-sums[2])<1e-8;counts+=1
 # Aggregate complete sols excluding the transition sol: global pressure
 # slope before/after last-north exhaustion, pure conservation attribution.
 peak=max(peaks,key=lambda z:z['P']);caps=json.loads((P/'caps.json').read_text())
 northBare=[z for z in caps['firstHistoricalAndFirstCurrentTransitionsForEachBandDirection']if z['Q']==215 and z['latitude']==85 and not z['positiveAfter']]
 regimes=[]
 if northBare:
  edge=northBare[0]['sol']
  for label,rr in [('beforeWholeSols',[a for a in extrema if a['sol']<edge]),('afterWholeSols',[a for a in extrema if a['sol']>edge])]:
   if not rr:continue
   nsol=len(rr);regimes.append(dict(regime=label,sols=[a['sol']for a in rr],n=nsol,globalPaPerSol=sum(a['totalPa']for a in rr)/nsol,northContributionPaPerSol=sum(a['northGroundStockContributionPa']for a in rr)/nsol,southContributionPaPerSol=sum(a['southGroundStockContributionPa']for a in rr)/nsol))
   a=regimes[-1];assert abs(a['globalPaPerSol']-a['northContributionPaPerSol']-a['southContributionPaPerSol'])<1e-8;counts+=1
 # Explicitly compare against the already-published post-north-exhaustion
 # Q209 interval, not a fictional new transition. Q215 itself starts bare.
 priorRegimes=json.loads((P.parent/'Q-209/pressure.json').read_text())['regimes']
 for old in priorRegimes:
  if old['regime']=='afterWholeSols':regimes.append(dict(old,regime='Q209AfterWholeSols'))
 if not northBare:
  nsol=len(extrema);a=dict(regime='Q215WholeSols',sols=[x['sol']for x in extrema],n=nsol,globalPaPerSol=float(sums[2]/nsol),northContributionPaPerSol=float(sums[0]/nsol),southContributionPaPerSol=float(sums[1]/nsol));assert abs(a['globalPaPerSol']-a['northContributionPaPerSol']-a['southContributionPaPerSol'])<1e-8;checks=1;counts+=checks;regimes.append(a)
 np.savez_compressed(P/'pressure-peak.npz',states=peakPair[0],pressure=peakPair[1])
 # Include preceding Q209 actual endpoint samples to locate turnover between
 # 65–70 and 70–75, retaining exactly the original calendar and state.
 priorpath=P.parent/'Q-209';prior=json.loads((priorpath/'continue-index.json').read_text())
 for c in prior['chunks']:
  with np.load(priorpath/c['file'],allow_pickle=False) as a:
   f=c.get('entryPrefix','');states=a[f+'states'];rec=a[f+'records']
  zz=q.q.G*states[:,:,[0,1,2,4,5,6]].sum(axis=2)
  for i,r in enumerate(rec):
   if r[3]-r[1]<=1e-7:
    k=int(r[2]);assert k not in zonal;counts+=1;zonal[k]=(float(q.END[k]),zz[i+1].copy(),float(zz[i+1]@q.W))
 # Reconstruct each complete bin from exact macro endpoints, no interpolation.
 # Nearest band centers to actual latitude only (published station coordinates
 # 22.27N and 47.64N planetocentric); zero terrain/site/longitude adjustment, not validation.
 sites={'VL1':22.27,'VL2':47.64};obs=json.loads((P/'observations.json').read_text());rows=[]
 for row in obs['rows']:
  lo,hi=row['LsRange'];ii=np.flatnonzero((q.END>=lo)&(q.END<hi))
  if not all(int(i) in zonal for i in ii):continue
  pp=np.array([zonal[int(i)][2]for i in ii]);zz=np.stack([zonal[int(i)][1]for i in ii]);assert abs(np.median(pp)-row['correctedGlobalMedianPa'])<1e-10;counts+=1
  sr={}
  for k,lat in sites.items():
   b=int(np.argmin(abs(q.lat-lat)));p0=float(np.median(zz[:,b]));sr[k]=dict(stationLatitude=lat,modelBand=float(q.lat[b]),bandMedianPa=p0,localObserved=row['sites'].get(k))
  rows.append(dict(LsRange=[lo,hi],macroCount=len(ii),globalMedianPa=float(np.median(pp)),nearestBandOnly=sr))
 for a in rows:
  for k in sites:
   ss0=a['nearestBandOnly'][k];base=rows[0]['nearestBandOnly'][k];ss0['relativeFirstAvailableBin']=ss0['bandMedianPa']/base['bandMedianPa']-1
   if ss0['localObserved'] and base['localObserved']:ss0['VikingRelativeFirstAvailableBin']=ss0['localObserved']['localMedian']/base['localObserved']['localMedian']-1
 out=dict(scope='all accepted endpoints, exact ground exchange ledger; no within-step or observed pressure peak claim, attribution describes mass conservation, not sole local causality',checks=counts,maxGroundExchangePressureResidualPa=worst,peak=peak,north85Exhaustion=northBare,hemisphereNorthNetGroundContributionPa=float(sums[0]),hemisphereSouthNetGroundContributionPa=float(sums[1]),globalNetPressurePa=float(sums[2]),regimes=regimes,solPeaks=peaks,solAttribution=extrema,nearestBandComparisons=rows,stationCoordinateSource='https://science.nasa.gov/mission/viking/')
 (P/'pressure.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(out['checks'],out['maxGroundExchangePressureResidualPa'],out['peak'],out['globalNetPressurePa'],out['north85Exhaustion'],rows)
if __name__=='__main__':run()
