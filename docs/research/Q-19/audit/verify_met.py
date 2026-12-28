#!/usr/bin/env python3
"""Independent Phoenix MET/Wind label+time support verification; pure Python independent interpolation and medians."""
import argparse,bisect,csv,hashlib,json,math,statistics as st,xml.etree.ElementTree as ET
from collections import defaultdict,Counter
from pathlib import Path
SOL=88775.244;TARGET=set(range(50,90))|set(range(100,120));DEV=set(range(50,60))|set(range(70,80))|set(range(100,110))
def sha(b):return hashlib.sha256(b).hexdigest()
def hours(x):
    if ':' not in x:return float(x)*24
    a,b,c=map(float,x.split(':'));return a+b/60+c/3600

def linear(points,x):
    i=bisect.bisect_left(points,(x,-float('inf')))
    if not i:return points[0][1]
    if i==len(points):return points[-1][1]
    (a,c),(b,d)=points[i-1:i+1];return c+(x-a)*(d-c)/(b-a)
def key(x):
    s=math.floor(x);return (s,min(71,max(0,math.floor((x-s)*72))))
def med(v):
    x=[a for a in v if a is not None];return st.median(x) if x else None

def verify(cache,manifest,fixture,humidity):
    meta=json.loads(manifest.read_bytes());src={r['file']:r for r in meta['files']};ref=json.loads(fixture.read_bytes());idx=list(csv.DictReader((cache/'met-index.csv').open()))
    assert sha((cache/'met-index.csv').read_bytes())==src['met-index.csv']['sha256']
    rows=[r for r in idx if 'RML' in r['FILE_NAME'] and 49<=int(r['FILE_NAME'][2:5])<=119];anchors=[]
    for r in rows:
        h,t=hours(r['LOCAL_MEAN_SOLAR_TIME']),hours(r['LOCAL_TRUE_SOLAR_TIME']);anchors.append((int(r['FILE_NAME'][2:5])+h/24, math.remainder(t-h,24)/24))
    anchors.sort();met=defaultdict(list);wind=defaultdict(list);N=0;products=0;missing=[]
    for r in rows:
        name=r['FILE_NAME'];label=name.replace('.TAB','.xml')
        if 'sha256' not in src.get(name,{}) or 'sha256' not in src.get(label,{}):missing.append(name);continue
        raw=(cache/name).read_bytes();lbl=(cache/label).read_bytes();assert sha(raw)==src[name]['sha256'] and sha(lbl)==src[label]['sha256'];tree=ET.fromstring(lbl)
        idxs={x.findtext('{*}name'):(int(x.findtext('{*}field_number'))-1,x.findtext('{*}unit')) for x in tree.findall('.//{*}Field_Character')}
        pidx,pu=idxs['AVERAGE_PRESSURE'];assert pu=='Pa';tidxs=[idxs[str(h)+'_AVERAGE_TEMPERATURE'][0] for h in [250,500,1000]];assert all(idxs[str(h)+'_AVERAGE_TEMPERATURE'][1]=='KELVIN' for h in [250,500,1000]);rows0=[list(map(float,x)) for x in csv.reader(raw.decode('ascii').splitlines()) if x];assert len(rows0)==int(tree.findtext('.//{*}Table_Character/{*}records'));assert len(raw)==int(tree.findtext('.//{*}File_Area_Observational/{*}File/{*}file_size'));products+=1;N+=len(rows0)
        base=int(name[2:5])+hours(r['LOCAL_MEAN_SOLAR_TIME'])/24
        for q in rows0:
            h=base+(q[idxs['DURATION'][0]]-255)/SOL;t=h+linear(anchors,h);k=key(t)
            if k[0] not in TARGET:continue
            def valid(i,bnd):
                x,sd,lo,hi=q[i:i+4];return x if bnd[0]<=lo<=x<=hi<=bnd[1] and sd>=0 and all(math.isfinite(z) for z in [x,sd,lo,hi]) else None
            pressure=valid(pidx,(500,1200));temp=[valid(i,(140,320)) for i in tidxs]
            if pressure is None and all(x is None for x in temp):continue
            met[k].append((t,pressure,*temp))
    for f in ['TELLTALE.TAB','TELLTALE.xml']:assert sha((cache/f).read_bytes())==src[f]['sha256']
    tree=ET.parse(cache/'TELLTALE.xml');f0=[x.findtext('{*}name') for x in tree.findall('.//{*}Field_Delimited')];f0=f0 or [x.findtext('{*}name') for x in tree.findall('.//{*}Field_Character')];assert f0[:8]==['SOL','LTST','LMST','V','DV+','DV-','DIR','DDIR'];R=list(csv.reader((cache/'TELLTALE.TAB').open()));assert len(R)==7437
    for r in R:
        u=list(map(float,r[:9]));t=int(u[0])+u[1];k=key(t)
        if k[0] not in TARGET:continue
        if not (0<=u[3]<=30 and 0<=u[4]<=30 and 0<=u[5]<=30 and 0<=u[6]<=360 and 0<=u[7]<=180):continue
        wind[k].append((t,u[3],u[4],u[5],u[6],u[7]))
    assert N==ref['metSourceRows'] and products==ref['metProducts'] and missing==ref['metProductsMissing'];table={(r['sol'],r['bin']):r for r in ref['rows']};assert table.keys()==set(met)|set(wind)
    err=0.
    for k,r in table.items():
        w=wind[k];m=met[k];assert r['windN']==len(w) and r['metN']==len(m);assert r['groundK'] is None
        vals={'windMS':med(a[1] for a in w),'pPa':med(a[1] for a in m),'airLowK':med(a[2] for a in m),'airMidK':med(a[3] for a in m),'airTopK':med(a[4] for a in m),'airK':med(a[4] for a in m)}
        for n,v in vals.items():
            if v is None or r[n] is None:assert v==r[n];continue
            err=max(err,abs(v-r[n]));assert abs(v-r[n])<1e-8,(k,n,v,r[n])
    H=json.loads(humidity.read_bytes())['rows'];join=defaultdict(list)
    for r in H:
        k=(r['sol'],int(r['ltstHour']*3));m=table.get(k)
        if not m or m['airK'] is None or m['pPa'] is None:continue
        v=r['support']['pH2OPa'];a=m['airTimeSpanHours'];gap=max(a[0]-v['lastLTST'],v['firstLTST']-a[1],0)*60;p0=r['impliedPressurePaDiagnostic'];d=None if p0 is None else m['pPa']-p0
        join[r['split']].append((gap,d,r['tSensorK']-m['airK'],r['sol']))
    summaries={}
    for k,v in join.items():
        d=[a[1] for a in v if a[1] is not None];t=[a[2] for a in v];summaries[k]={'same20MinBins':len(v),'actuallyOverlappingTimestampSpans':sum(x[0]==0 for x in v),'gapAbove5LTMin':sum(x[0]>5 for x in v),'maxGapLTMin':max(x[0] for x in v),'RMLminusAuthorImpliedPressurePa':[min(d),st.median(d),max(d)],'boardMinusMastAirK':[min(t),st.median(t),max(t)],'sols':len({x[3] for x in v})}
    return {'products':products,'sourceRows':N,'windRecords':len(R),'aggregatedBins':len(table),'maxMatchedMedDiff':err,'humidityMetJoin':summaries,'manifestSHA256':sha(manifest.read_bytes()),'fixtureSHA256':sha(fixture.read_bytes()),'humiditySHA256':sha(humidity.read_bytes()),'note':'Meteorological mast values refer to heights above lander deck and RML pressure uncorrected; no ground value. Same 20min bin is not necessarily overlapping instrument sampling.'}
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('cache',type=Path);p.add_argument('manifest',type=Path);p.add_argument('fixture',type=Path);p.add_argument('humidity',type=Path);p.add_argument('out',type=Path);a=p.parse_args();a.out.write_text(json.dumps(verify(a.cache,a.manifest,a.fixture,a.humidity),indent=2,sort_keys=True,allow_nan=False)+'\n')
