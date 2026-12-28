#!/usr/bin/env python3
'''ASU public VICAR numeric maps -> compact derived conditional probabilities; raw maps not rehosted.'''
from pathlib import Path
import argparse, re, hashlib, json, concurrent.futures as C, xml.etree.ElementTree as ET, math
import numpy as np
from get import H, LAY, MAP, mapurl, fetch, sha

def vic(p,w,h):
 raw=p.read_bytes();hdr=raw[:min(2048,len(raw))].decode('ascii','ignore');cl=lambda key:re.search(r'(?<!\w)'+key+r"\s*=\s*('?[^\s']+'?)",hdr)[1].strip("'")
 L=int(cl('LBLSIZE'));assert (cl('FORMAT'),cl('ORG'),int(cl('NL')),int(cl('NS')),int(cl('NB')),int(cl('NBB')),int(cl('NLB'))) in [('REAL','BSQ',h,w,1,0,0),('HALF','BSQ',h,w,1,0,0),('FULL','BSQ',h,w,1,0,0)]
 typ=('<' if cl('REALFMT')=='RIEEE' else '>')+'f4' if cl('FORMAT')=='REAL' else ('<' if cl('INTFMT')=='LOW' else '>')+('i2' if cl('FORMAT')=='HALF' else 'i4');assert int(cl('RECSIZE'))==np.dtype(typ).itemsize*w and len(raw)==L+h*int(cl('RECSIZE'))
 a=np.frombuffer(raw[L:],dtype=typ).reshape(h,w);return a,sha(raw[L:])
def orient(d):
 r={};src={}
 for key,box in [('HellasE',[67,-43,72,-38]),('controlW',[-72,-43,-67,-38]),('OlympusW',[-135,16,-131,20]),('controlE',[131,16,135,20])]:
  u=mapurl('MOLA_128ppd_topo',box,16,16);p=fetch(d,'anchor_'+key+'.vic',u,b'LBLSIZE');a,h=vic(p,16,16);good=a[(a>-20000)&(a<30000)];r[key]=float(np.median(good));src[key]=[box,h]
 assert r['HellasE']< -4000 and r['HellasE']<r['controlW'] and r['OlympusW']>10000 and r['OlympusW']>r['controlE'],r
 return dict(sourceLayer='MOLA_128ppd_topo',medianElevationM=r,payloads=src,meaning='Hellas low in +E, Olympus high in −E. Numeric tests reject reversed/sign-shifted longitude, latitude or S/N mapping.')
def writej(path,value):path.write_text(json.dumps(value,ensure_ascii=False,allow_nan=False,separators=(',',':'))+'\n')
def pixel_stats(a,ltop,ppd):
 assert a.ndim==2; rows,cols=a.shape; valid=np.isfinite(a)&(a>=0)&(a<=1); # any other finite value must be declared no-data (-9999, allow float storage)
 assert np.all(valid | ~np.isfinite(a) | (a==-9999)),np.unique(a[~valid])[:8]
 lats=ltop-(np.arange(rows)+.5)/ppd; weights=np.broadcast_to(np.cos(np.deg2rad(lats))[:,None],a.shape); n=int(valid.sum()); x=np.where(valid,a,0);ws=np.where(valid,weights,0);tot=float(ws.sum()); mu=None if not n else float((x*ws).sum()/tot)
 # Equal-area fraction of represented sample sites; denominator includes missing. Ranges as within-sample heterogeneity, not independent retrieval errors.
 blocks=[]; covered=0
 for j in range(0,rows,ppd):
  for i in range(0,cols,ppd):
   z=ws[j:j+ppd,i:i+ppd];t=float(z.sum());
   if t>0: blocks.append(float((x[j:j+ppd,i:i+ppd]*z).sum()/t))
 return dict(nValid=n,nSampled=rows*cols,nSubcells=len(blocks),nPossibleSubcells=(rows//ppd)*(cols//ppd),supportFraction=round(tot/float(weights.sum()),8),pMean=None if mu is None else round(mu,8),subcellSD=None if len(blocks)<2 else round(float(np.std(blocks,ddof=1)),8))
def metadata(d):
 x=ET.parse(d/'cap.xml');selected={l.findtext('Name'):l for l in x.findall('.//Layer') if l.findtext('Name','').startswith('crism_co2_frost_probability_ls_')};assert len(selected)==36
 for ls in range(0,360,10):
  l=selected[LAY.format(ls,ls+10)];ks=[n.text for n in l.findall('./KeywordList/Keyword')];assert all(k in ks for k in ('numeric','maxPPD:64','NullValue:-9999.0')) and '3pm' in l.findtext('Abstract')
 return dict(url=MAP+'?SERVICE=WMS&VERSION=1.1.1&REQUEST=GetCapabilities',layerPattern=LAY,sourceDOI='10.3847/PSJ/adef07',spectralInstrumentDOI='10.1016/j.icarus.2023.115612',units='probability, 0 to 1',nodata=-9999,nativePPD=64,MY='multiple pooled mission years; pixel MY not preserved in map',time='daytime ~15h local solar time; per-pixel local time is not in this map',source='CRISM CO2 ice spectral indicator; H2O-only is not the measured quantity',scope='Estimated likelihood of some detectable frost within observed spatiotemporal pixels, not kg/m², planimetric ice-covered area, or independent Bernoulli identically distributed measurements.')
def coarse(d,ppd,anchor):
 rows=[];pins=[];box=[-180,-60,180,-50]
 for ls in range(0,360,10):
  w=360*ppd;h=10*ppd;p=d/f'c_{ls:03}_{ppd}ppd.vic';a,s=vic(p,w,h);pins.append(dict(ls=ls,shape=[h,w],dataSHA256=s,url=mapurl(LAY.format(ls,ls+10),box,w,h)))
  for lat in (-60,-55):
   j=(-50-(lat+5))*ppd
   for e in range(0,360,30):
    xx=(e+180)%360 *ppd;v=a[j:j+5*ppd,xx:xx+30*ppd]; rows.append(dict(lat0=lat,lat1=lat+5,lon0E=e,lon1E=e+30,Ls0=ls,Ls1=ls+10,localHour=15,**pixel_stats(v,lat+5,ppd)))
 return dict(source=metadata(d),projection=anchor,rasterPPD=ppd,supportDefinition='sampled/aggregated WMS numeric pixels at requested resolution; area weighting cos(lat); no-data excluded. Block count=nonempty 1° squares, SD unweighted across represented block conditional means, not retrieval uncertainty.',pins=pins,rows=rows)
def native(d,lslist,workers):
 def one(args):
  ls,e=args; center=(e+15+180)%360-180; box=[center-.5,-60,center+.5,-50];w,h=64,640;u=mapurl(LAY.format(ls,ls+10),box,w,h);p=fetch(d,f'n_{ls:03}_{e:03}.vic',u,b'LBLSIZE');a,hh=vic(p,w,h); out=[]
  for lat in (-60,-55):
   j=(-50-(lat+5))*64; v=a[j:j+320];c8,_=vic(d/f'c_{ls:03}_8ppd.vic',2880,80);i8=int((center-.5+180)*8);j8=(-50-(lat+5))*8;c8=c8[j8:j8+40,i8:i8+8];same=pixel_stats(c8,lat+5,8);out.append(dict(coarseSameStripMean=same['pMean'],coarseSameStripValid=same['nValid'],coarseSameStripSampled=same['nSampled'],lat0=lat,lat1=lat+5,lon0E=e,lon1E=e+30,Ls0=ls,Ls1=ls+10,localHour=15,**pixel_stats(v,lat+5,64)))
  return (dict(url=u,ls=ls,lon0E=e,dataSHA256=hh),out)
 with C.ThreadPoolExecutor(workers) as pool:ans=list(pool.map(one,[(ls,e) for ls in lslist for e in range(0,360,30)]))
 return dict(nativePPD=64,scope='Central 1° in each 30° sector; only sampled meridians, not unbiased entire-sector coverage. No source map reused.',pins=[a for a,_ in ans],rows=[t for _,rr in ans for t in rr])
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('mode',choices=['coarse','native','orient']);p.add_argument('--work',type=Path,default=H/'work');p.add_argument('--out',type=Path);p.add_argument('--ppd',type=int,default=8);p.add_argument('--jobs',type=int,default=4);p.add_argument('--seasons',default='all');z=p.parse_args();d=z.work
 if z.mode=='orient':out=orient(d)
 elif z.mode=='native':out=native(d,range(0,360,10) if z.seasons=='all' else [int(y) for y in z.seasons.split(',')],z.jobs)
 else:out=coarse(d,z.ppd,json.loads((H/'orientation.json').read_text()))
 writej(z.out or H/(('orientation' if z.mode=='orient' else 'crism' if z.mode=='coarse' else 'crism-native')+'.json'),out); print(z.mode,len(out.get('rows',[])),flush=True)
