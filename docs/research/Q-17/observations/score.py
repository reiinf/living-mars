#!/usr/bin/env python3
'''Proxy comparisons, not measured-mass calibration. Optional model path keeps observation extraction independent.'''
import json,gzip,hashlib,math,argparse,statistics as st
from pathlib import Path
import numpy as np
from get import H,sha
from crism import writej

def MA(x):return float(np.mean(abs(np.array(x)))) if len(x) else None
def RMS(x):return float(np.sqrt(np.mean(np.array(x)**2))) if len(x) else None
def wrap(a):return (a+180)%360-180
def sec(r):return int((r['lat0']+60)/5)*12+int(r['lon0E']/30)
def frost(m,rr,thr,minBlocks=30):
 c={k:m['cases'][k] for k in ('C1','Cmean','C3')};Ls=np.array(m['Ls']); obs=[];cols={k:[] for k in c};cases=list(c);keys=[]
 for r in rr:
  if r['nSubcells']<minBlocks or r['pMean'] is None:continue
  ix=sec(r); assert m['sectors'][ix]['lonEastDeg']==r['lon0E']+15 and m['sectors'][ix]['bandIndex']==(r['lat0']+90)//5
  jj=np.where((Ls>=r['Ls0']) & (Ls<r['Ls1']))[0];vals={};
  for k in cases:
   x=[c[k]['m15'][j][ix] for j in jj if c[k]['m15'][j][ix] is not None];vals[k]=sum(v>thr for v in x)/len(x) if x else None
  if any(v is None for v in vals.values()):continue
  obs.append(r['pMean']);keys.append((r['lat0'],r['Ls0']));
  for k in cases:cols[k].append(vals[k]);
 o=np.array(obs);n=len(obs);groups={}
 for i,k in enumerate(keys):groups.setdefault(k,[]).append(i)
 def anchor(vals,include):
  pieces=[]
  for k,j in groups.items():
   if len(j)>=include:
    x=np.array(vals)[j];pieces+=list(x-np.mean(x))
  return np.array(pieces)
 oz=anchor(o,4);out={}
 for k in cases:
  p=np.array(cols[k]);diff=p-o;z=anchor(p,4);out[k]=dict(N=n,mae=MA(diff),bias=float(np.mean(diff)),rmse=RMS(diff),centeredN=len(oz),centeredRMS=RMS(z-oz),obsLonRMS=RMS(oz),predLonRMS=RMS(z),constantProxy=k in ('C0','I0','C2'))
 return out

def thermal(m,rows):
 # PDS actual Ls continuous, solar hour in +-1 around requested hour. Nearest model day that *really crosses* the hour, +/-1.0 Ls. No phase shift or warming correction. Daily static variants retain daily diagnostic (not a local-time fit).
 L=np.array(m['Ls']); cases=m['cases'];out={};geom=[];eligible=[]
 for r in rows:
  ix=sec(r);key='T%02d'%r['localHour']; ds=abs(wrap(L-r['LsMean'])); js=np.argsort(ds);found=None
  for j in js:
   if ds[j]>1.:break
   vv={k:z[key][j][ix] for k,z in cases.items()};
   if all(v is not None for v in vv.values()):found=(ds[j],vv);break
  if found is None:continue
  geom.append(float(found[0]));eligible.append((r,found[1]));
 for hr in [2,14]:
  sets=[(r,p) for r,p in eligible if r['localHour']==hr];stat={};obs=np.array([r['TbK'] for r,p in sets]);
  for k in cases:
   pred=np.array([p[k] for r,p in sets]);d=pred-obs;stat[k]=dict(biasK=float(d.mean()),maeK=MA(d),rmseK=RMS(d),physicallyTimeResolved=k in ('C1','C3','Cmean'))
  out[str(hr)]=dict(n=len(sets),passes=sum(r['nPass'] for r,p in sets),footprints=sum(r['nGeometry'] for r,p in sets),observedTbK=dict(min=float(obs.min()),median=float(np.median(obs)),max=float(obs.max())),cells=stat,ltRange=[min(r['LtMin'] for r,p in sets),max(r['LtMax'] for r,p in sets)])
 return dict(hours=out,nAllRows=len(rows),nMatched=len(geom),maxPairDistanceLs=max(geom),medianPairDistanceLs=float(np.median(geom)),matching='Nearest shared available day <=1° Ls from observed mean, correct cell and LTST support. Equal per volume-sector-hour bin; no use of Eq(temperature) to identify CO₂. Brightness-vs-kinetic and coarse area/time support make this indicative only.')
def nat(rr,native):
 d={(r['lat0'],r['lon0E'],r['Ls0']):r for r in rr};values=[];wide=[]; ns=nr=0;seasonal={}
 for n in native['rows']:
  r=d[n['lat0'],n['lon0E'],n['Ls0']];ns+=n['nSampled'];nr+=n['nValid'];p=n['pMean'];q=r['pMean'];
  if p is None or q is None:continue
  values.append(p-q);wide.append(q);seasonal.setdefault(n['Ls0'],[]).append(p-q)
 same=[(r['pMean'],r['coarseSameStripMean']) for r in native['rows'] if r['pMean'] is not None and r.get('coarseSameStripMean') is not None];errs=[a-b for a,b in same];
 return dict(sameStripN=len(errs),sameStripMAE=MA(errs),sameStripRMSE=RMS(errs),sameStripMaxAbs=None if not errs else float(max(map(abs,errs))),plane='Native central-meridian 1° strip versus 8ppd full 30° sector (both conditional on observed); this mixes geographic sampling and display resampling, not independent retrieval accuracy.',nMatched=len(values),nSampledCells=len(native['rows']),nativeValid=nr,nativeSampled=ns,mae=MA(values),rmse=RMS(values),byLs={str(k):{'n':len(x),'mae':MA(x)} for k,x in seasonal.items()})
def build(z):
 raw=gzip.decompress(z.model.read_bytes());m=json.loads(raw);cr=json.loads((z.root/'crism.json').read_text());rr=cr['rows'];te=json.loads((z.root/'tes.json').read_text());nr=z.root/'crism-native.json';nf=json.loads(nr.read_text()) if nr.exists() else None
 o=dict(modelRawSHA=sha(raw),sourceIndependence='CRISM not used in Q17 construction. TES may overlap creation of TES-derived static physical maps. Binary proxy compares climatological likelihood of detectable frost with modeled fraction of bin days having any frost above a stated numerical threshold; no retrieval-mass conversion, no spectral error bar, no global-area coverage.',CRISM=dict(totalRows=len(rr),validRows=sum(r['pMean'] is not None for r in rr),supportQualifiedRows=sum(r['nSubcells']>=30 for r in rr),totalSentRasters=len(cr['pins']),nMappedWMSPixels=sum(r['nValid'] for r in rr),nRequestedPixels=sum(r['nSampled'] for r in rr),thresholds={str(x):frost(m,rr,x) for x in (0,.1,1,10)}),TES=thermal(m,te['rows']),native=nat(rr,nf) if nf else None)
 o['coverageSensitivity']={'description':'Post-hoc sensitivity: number of nonempty 1° blocks, no refitting; >1 kg/m² threshold fixed. Not substituted for registered cutoff=30.','blockCutoffs':{str(k):frost(m,rr,1,minBlocks=k) for k in (15,30,60,90)}}
 full=z.root/'crism-full-native.json'
 if full.exists():
  n=json.loads(full.read_text());fr=n['rows']; ref={(r['lat0'],r['lon0E'],r['Ls0']):r for r in rr};errs=[a['pMean']-ref[a['lat0'],a['lon0E'],a['Ls0']]['pMean'] for a in fr if a['pMean'] is not None and ref[a['lat0'],a['lon0E'],a['Ls0']]['pMean'] is not None];commonKeys={ (r['lat0'],r['lon0E'],r['Ls0']) for r in fr if r['nSubcells']>=30 and ref[r['lat0'],r['lon0E'],r['Ls0']]['nSubcells']>=30 };common64=[r for r in fr if (r['lat0'],r['lon0E'],r['Ls0']) in commonKeys];common8=[ref[r['lat0'],r['lon0E'],r['Ls0']] for r in common64];o['fullNative']=dict(seasons=n['seasons'],commonQualifiedN=len(commonKeys),scoreOnIdenticalQualifiedSectors={'native64':frost(m,common64,1),'wms8':frost(m,common8,1)},nValidPixels=sum(r['nValid'] for r in fr),nSampledPixels=sum(r['nSampled'] for r in fr),sameSectorN=len(errs),sameSectorMAE=MA(errs),sameSectorRMSE=RMS(errs),allThresholds={str(x):frost(m,fr,x) for x in (0,.1,1,10)})
 return o
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=H);p.add_argument('--model',type=Path,default=H.parent/'model'/'sector-daily.json.gz' if (H.parent/'model').exists() else H.parent/'mars-q17-model'/'sector-daily.json.gz');p.add_argument('--out',type=Path,default=H/'scores.json');z=p.parse_args();d=build(z);writej(z.out,d);print('1 kg/m² reach',[(k,v['N'],round(v['mae'],4),round(v['centeredRMS'],4)) for k,v in d['CRISM']['thresholds']['1'].items()]);print('TES',[(h,v['n'],[(k,round(v['cells'][k]['maeK'],1),round(v['cells'][k]['biasK'],1)) for k in ('C1','C3','Cmean')]) for h,v in d['TES']['hours'].items()]);print('native',d['native'])
