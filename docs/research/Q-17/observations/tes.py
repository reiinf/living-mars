#!/usr/bin/env python3
'''Reduce public PDS paired GEO/BOL to fresh independent-ish regional thermal-proxy observations. No frost species inference.'''
from pathlib import Path
import argparse, re, hashlib, json, statistics as st, math
import numpy as np
from get import H, BASE, urltes, sha

def label(p,size):
 b=p.read_bytes();s=b[:2800].decode('ascii','ignore');prop=lambda k:re.search(r'^\s*'+re.escape(k)+r'\s*=\s*(.*?)\s*$',s,re.M)[1].strip('"');n=int(prop('LABEL_RECORDS'));assert prop('PDS_VERSION_ID')=='PDS3' and prop('DATA_SET_ID')=='MGS-M-TES-3-TSDR-V2.0' and prop('RECORD_TYPE')=='FIXED_LENGTH' and int(prop('RECORD_BYTES'))==size and n+1==int(prop('^TABLE')) and len(b)==size*int(prop('FILE_RECORDS')) and (len(b)//size-n)==int(prop('ROWS'))
 return b[n*size:],{k:prop(k) for k in ('PRODUCT_ID','START_TIME','STOP_TIME','START_ORBIT_NUMBER','STOP_ORBIT_NUMBER','ROWS','^STRUCTURE')}|{'bytes':len(b),'sha256':sha(b)}
def dtype(defs,size):return np.dtype(dict(names=[r[0] for r in defs],formats=[r[1] for r in defs],offsets=[r[2]-1 for r in defs],itemsize=size))
G=dtype([('clock','>u4',1),('det','u1',5),('lon','>u2',6),('lat','>i2',8),('emi','>u2',12),('Ls','>u2',18),('Wsun','>u2',24),('alt','>u2',30),('LT','>u2',34)],43)
B=dtype([('clock','>u4',1),('det','u1',5),('t','>u2',23),('cal','S2',27),('quality','>u2',29)],30)
VOLS=[v for v in range(1290,1357,6) if v!=1332]
rnd=lambda a,d=4: round(float(a),d)
def extract(d):
 rows=[];pins=[];counts=[];deltaLT=[];qvals={}
 for v in VOLS:
  gb,gl=label(d/f'geo{v}.tab',43);bb,bl=label(d/f'bol{v}.tab',30);g=np.frombuffer(gb,dtype=G);b=np.frombuffer(bb,dtype=B); assert gl['PRODUCT_ID']==bl['PRODUCT_ID'] and '2002-04-18'<=gl['START_TIME']<gl['STOP_TIME']<'2004-03-05',gl
  g=g[(g['det']==3)&(g['lat']>=-6000)&(g['lat']< -5000)&(g['emi']<=1000)&(g['alt']==0)&(g['lon']<36000)&(g['Ls']<36000)&(((g['LT']>=1000)&(g['LT']<3000))|((g['LT']>=13000)&(g['LT']<15000)))]; b=b[b['det']==3]; ub,ib,nb=np.unique(b['clock'],return_index=True,return_counts=True); ug,ig,ng=np.unique(g['clock'],return_index=True,return_counts=True);iG=ig[ng==1];iB=ib[nb==1];keys,ii,jj=np.intersect1d(g['clock'][iG],b['clock'][iB],assume_unique=True,return_indices=True);g1=g[iG[ii]];b1=b[iB[jj]]
  # The raw PDS unsigned field has no per-pixel standard error. Bounds reject default 0000 / special high values; temperature is never used to pick frost detections.
  valid=(b1['t']>=8000)&(b1['t']<=40000);g1=g1[valid];b1=b1[valid]; assert np.array_equal(g1['clock'],b1['clock']); C=len(g1); groups={}
  for x,y in zip(g1,b1):
   lt=int(x['LT'])/1000; west=int(x['lon'])/100; east=(-west)%360; lat=int(x['lat'])/100; ls=int(x['Ls'])/100; ltTrue=(12+(int(x['Wsun'])/100-west)/15)%24; delta=((lt-ltTrue+12)%24)-12;deltaLT.append(float(delta)); k=(int(math.floor(lat/5))*5,int(east//30)*30,int(ls//10)*10,2 if lt<3 else 14); groups.setdefault(k,[]).append((int(x['clock']),int(y['t'])/100,lt,ls)); cal=bytes(y['cal']).decode('ascii');qvals[cal]=qvals.get(cal,0)+1
  nPass=0
  for (lat,lon,ls,hr),recs in sorted(groups.items()):
   passes=[]
   for rec in sorted(recs):
    if not passes or rec[0]-passes[-1][-1][0]>120:passes.append([])
    passes[-1].append(rec)
   pp=[st.median(r[1] for r in run) for run in passes]; flat=[r[1] for r in recs];total=len(recs); nPass+=len(passes)
   rows.append(dict(v=v,my=26,lat0=lat,lat1=lat+5,lon0E=lon,lon1E=lon+30,Ls0=ls,Ls1=ls+10,localHour=hr,nPass=len(pp),nGeometry=total,TbK=rnd(st.median(pp)),q10PassK=rnd(np.quantile(pp,.1)),q90PassK=rnd(np.quantile(pp,.9)),minPixelK=rnd(min(flat)),maxPixelK=rnd(max(flat)),LtMin=rnd(min(r[2] for r in recs)),LtMean=rnd(st.mean(st.mean(r[2] for r in run) for run in passes)),LtMax=rnd(max(r[2] for r in recs)),LsMean=rnd(st.mean(st.mean(r[3] for r in run) for run in passes)),LsMin=rnd(min(r[3] for r in recs)),LsMax=rnd(max(r[3] for r in recs))))
  pins.append(dict(v=v,g=gl|{'url':urltes(v,'geo')},b=bl|{'url':urltes(v,'bol')}));counts.append(dict(v=v,selectedGeometry=len(g),uniqueMatched=len(keys),Tvalid=C,withinSectorPasses=nPass))
 return dict(source='MGS-M-TES-3-TSDR-V2.0 GEO and BOL tables; MY26',calendar='https://ode.rsl.wustl.edu/mars/pagehelp/Content/Web_Interface/Data_Products_Search_Tab/Search_Page.htm',sourceDOI='10.1029/2000JE001370',brightness='PDS BOLOMETRIC_BRIGHTNESS_TEMP [K], raw scaling 0.01 K (encoding granularity, not uncertainty). Thermal bolometer 5.1–150 µm; emissivity, aerosol, subpixel slope and ice contamination not independently removed. This is not CO₂/H₂O composition or a direct measurement of kinetic temperature.',geometry='Planetocentric lat and positive WEST source longitude converted to EAST; MGS GEO local solar hour verified from subsolar longitude to precision below. No fit to pattern. Pass medians, not individual footprints as independent measurements. Gaps are missing observations.',uncertainty='No observation-level formal absolute Tb uncertainty in this table. q10/q90 are between-pass descriptive spread (equal for nPass=1), not a 1σ retrieval error or indication of instrument precision. Surface-T vs orbit Tb is a diagnostic only.',independence='Time-variable observations. Distinct from Q13/14 product pairs; prechecked overlap 1332 excluded. TES instrument also supplied the independent static albedo/TI maps, so not guaranteed disjoint underlying acquisitions or calibration.',columnsDef='10° Ls bins for readable records; model times compared to actual mean Ls for each V/sector rather than to an annual mean. All times half-open 01–03/13–15 h. nGeometry counts unique detector-3 footprints; pass defined by <=120 spacecraft seconds gap within cell.',maxAbsGeometryLTDisagreementHours=rnd(max(abs(z) for z in deltaLT),6),medianAbsGeometryLTDisagreementHours=rnd(st.median(abs(z) for z in deltaLT),6),thermalCalibrationVersions=qvals,pins=pins,counts=counts,rows=rows)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--work',type=Path,default=H/'work');p.add_argument('--out',type=Path,default=H/'tes.json');a=p.parse_args();d=extract(a.work);a.out.write_text(json.dumps(d,ensure_ascii=False,allow_nan=False,separators=(',',':'))+'\n');print({k:d[k] for k in ('maxAbsGeometryLTDisagreementHours','thermalCalibrationVersions')},len(d['rows']),sum(r['nGeometry'] for r in d['rows']))
