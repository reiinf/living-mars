"""Independent hydrostatic pressure maximum from all actual accepted states."""
from pathlib import Path
import sys,json,numpy as np
P=Path(__file__).parent.resolve();sys.path.insert(0,str(P.parent/'Q-165'));from cached import q129 as q

def run():
 j=json.loads((P/'continue-index.json').read_text());peaks=[];counts=0;worst=0.;peakPair=None
 for c in j['chunks']:
  a=np.load(P/c['file'],allow_pickle=False);f=c.get('entryPrefix','');s=a[f+'states'];rec=a[f+'records'];stats=a[f+'stats'];p=q.q.G*(s[:,:,[0,1,2,4,5,6]].sum(axis=2)@q.W)
  assert abs(p[-1]-c['metrics']['P'])<1e-10;counts+=1
  # Atmospheric solid participates in pressure loading; only ground exchange removes it.
  residual=np.diff(p)+q.q.G*(stats[:,j['keys'].index('surfaceDm')]+stats[:,j['keys'].index('groundSnow')]);worst=max(worst,float(np.max(abs(residual))));assert np.max(abs(residual))<1e-9;counts+=len(residual)
  i=int(np.argmax(p));r=rec[i-1]if i else rec[0]
  peak=dict(P=float(p[i]),sol=c['sol'],endpoint=i,step=int(r[4])+int(i!=0),t=float(r[0]+r[1])if i else float(r[0]),activeForcingLs=float(q.END[int(r[2])]),beforePa=float(p[i-1])if i else None,afterPa=float(p[i+1])if i<len(p)-1 else None)
  if not peaks or peak['P']>max(z['P']for z in peaks):peakPair=(s[max(0,i-1):min(len(s),i+2)].copy(),p[max(0,i-1):min(len(p),i+2)].copy())
  peaks.append(peak)
 peak=max(peaks,key=lambda z:z['P']);caps=json.loads((P/'caps.json').read_text());northBare=next(z for z in caps['firstHistoricalAndFirstCurrentTransitionsForEachBandDirection']if z['Q']==203 and z['latitude']==75 and not z['positiveAfter']);assert northBare['step']==peak['step'] and northBare['t']==peak['t'];counts+=2
 np.savez_compressed(P/'pressure-peak.npz',states=peakPair[0],pressure=peakPair[1]);out=dict(scope='all accepted endpoints, exact ground exchange ledger; no within-step or observed pressure peak claim, coincidence not a proof of sole causality',checks=counts,maxGroundExchangePressureResidualPa=worst,peak=peak,coincidesWith75NorthBareEndpoint=True,solPeaks=peaks);(P/'pressure.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(out['checks'],out['maxGroundExchangePressureResidualPa'],out['peak'])
if __name__=='__main__':run()
