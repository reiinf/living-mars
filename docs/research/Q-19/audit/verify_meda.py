#!/usr/bin/env python3
"""Independent PDS MEDA packet integrity and humidity+pressure time/QC reduction.
Read original CSV for RHS, PS, actual solar-geometry; verify all other source packets labels+hash.
No author SCM or meteorological fits. No raw outputs written."""
import argparse,bisect,csv,hashlib,io,json,math,statistics as st,xml.etree.ElementTree as ET
from collections import defaultdict,Counter
from pathlib import Path
from urllib.parse import urlparse
from identifiability import sat_ice
SOLS=set(range(138,149))|set(range(290,301))|{345,346}
def sha(b):return hashlib.sha256(b).hexdigest()
def val(x):
    try:v=float(x);return v if math.isfinite(v) else None
    except (ValueError,TypeError):return None

def when(r):
    a,b=r['LTST'].split();h,m,s=map(float,b.split(':'));return int(a),h+m/60+s/3600,float(r['SCLK'])
def nearest(a,keys,t):
    j=bisect.bisect_left(keys,t);c=[i for i in [j-1,j]if 0<=i<len(a)]
    if not c:return None
    i=min(c,key=lambda x:abs(keys[x]-t));return a[i] if abs(keys[i]-t)<=2 else None

def inrange(x,lo,hi):return x is not None and lo<=x<=hi

def audit(work,fixture):
    x=json.loads(fixture.read_bytes());by=defaultdict(dict);rawcounts=Counter();group=defaultdict(lambda:defaultdict(list));count=Counter();allRecords=0
    for s in x['sources']:
        f=Path(urlparse(s['url']).path).name;lf=Path(urlparse(s['label']).path).name;raw=(work/f).read_bytes();lbl=(work/lf).read_bytes();assert sha(raw)==s['sha256'] and sha(lbl)==s['labelSha256'] and hashlib.md5(raw).hexdigest()==s['md5']
        root=ET.fromstring(lbl);assert root.findtext('.//{*}file_name')==f and root.findtext('.//{*}md5_checksum')==s['md5'];n=int(root.findtext('.//{*}Table_Delimited/{*}records'));assert n==s['records'] and s['bytes']==len(raw) and raw.count(b'\n') in {n,n+1}
        cols=[(t.findtext('{*}name'),t.findtext('{*}unit')) for t in root.findall('.//{*}Field_Delimited')];head=raw.split(b'\n',1)[0].decode('ascii').strip().split(',');aliases={'LOCAL_TEMP_UNCERTAINTY':'HUMIDITY_LOCAL_TEMP_UNCERTAINTY','VOLUME_MIXING_RATION_UNCERTAINTY':'VOLUME_MIXING_RATIO_UNCERTAINTY','PRESSURE UNCERTAINTY':'PRESSURE_UNCERTAINTY'};assert [aliases.get(z[0],z[0]) for z in cols]==head,(f,cols,head)
        rawcounts['raw_'+s['product']]+=n;allRecords+=n
        if s['product'] in ('DER_RHS','DER_PS','DER_ANCILLARY'):by[s['sol']][s['product']]=f
        if s['product']=='DER_PS':assert dict(cols)['PRESSURE']=='pascal';assert dict(cols).get('PRESSURE_UNCERTAINTY',dict(cols).get('PRESSURE UNCERTAINTY'))=='kelvin'  # metadata conflict, not a pressure sigma
        if s['product']=='CAL_TIRS':assert dict(cols)['GROUND_TEMP']=='kelvin';assert any('brightness' in (t.findtext('{*}description') or '') for t in root.findall('.//{*}Field_Delimited') if t.findtext('{*}name')=='GROUND_TEMP')
        if s['product']=='DER_RHS':assert dict(cols)['VOLUME_MIXING_RATIO']=='ppm' and dict(cols)['HUMIDITY_LOCAL_TEMP']=='kelvin'
    for k,v in rawcounts.items():assert v==x['counts'][k]
    # Source assembler uses a ±1.5° independent solar ephemeris guard, with no excluded source geometry
    # in this fixture: re-read actual zenith/geometry rather than copying computed aggregate phase.
    assert x['maxZenithDifferenceDeg']<=1.5 and x['counts'].get('geometry_inconsistent',0)==0
    for sourceSol,d in sorted(by.items()):
        geo=[];ps=[]
        if 'DER_ANCILLARY' in d:
            with (work/d['DER_ANCILLARY']).open(newline='') as f:
                for r in csv.DictReader(f):
                    sol,h,t=when(r);z=val(r['SOLAR_ZENITHAL_ANGLE'])
                    if sol in SOLS and inrange(z,0,180):geo.append((t,z))
        if 'DER_PS' in d:
            with (work/d['DER_PS']).open(newline='') as f:
                for r in csv.DictReader(f):
                    sol,h,t=when(r);v=val(r['PRESSURE'])
                    if sol not in SOLS or not inrange(v,300,1200):continue
                    ps.append((t,v));count['valid_pressure']+=1
        geo.sort();ps.sort();gt=[t[0]for t in geo];pt=[t[0]for t in ps]
        if 'DER_RHS' not in d:continue
        with (work/d['DER_RHS']).open(newline='') as f:
            for r in csv.DictReader(f):
                sol,h,t=when(r)
                if sol not in SOLS:continue
                g=nearest(geo,gt,t)
                if g is None or g[1]<=91:count['rhs_not_confirmed_night']+=1;continue
                if sol in range(336,346):count['rhs_post_regeneration']+=1;continue
                rh,T,v=(val(r[n])for n in ('LOCAL_RELATIVE_HUMIDITY','HUMIDITY_LOCAL_TEMP','VOLUME_MIXING_RATIO'));ve=val(r['VOLUME_MIXING_RATIO_UNCERTAINTY'])
                if not(inrange(rh,2.500001,160)and inrange(T,120,350)and inrange(v,1e-8,10000)):count['rhs_below_limit_or_missing']+=1;continue
                count['rhs_valid_night']+=1;k=(sol,math.floor(h*3));m=group[k];m['vmrPpm'].append(v);m['rhIcePctSensor'].append(rh)
                p=nearest(ps,pt,t)
                if p is None:count['rhs_no_concurrent_pressure']+=1;continue
                pv=p[1]*v*1e-6;m['pH2OPa'].append(pv);m['pFromRHIcePa'].append(rh/100*sat_ice(T));count['rhs_pressure_matched']+=1
                if inrange(ve,0,10000):m['pH2OErrorPa'].append(p[1]*ve*1e-6);count['rhs_p_error_provided']+=1
    for k,v in count.items():assert v==x['counts'].get(k,0),(k,v,x['counts'].get(k,0))
    table={(r['sol'],r.get('bin',math.floor(r['ltstHour']*3))):r for r in x['rows']};err=0.;nMatchedRows=0
    for k,a in group.items():
        r=table[k];nMatchedRows+=1
        for f,v in a.items():
            assert len(v)==r['n'][f],(k,f,len(v),r['n'][f]);b=r[f]
            if b is None:
                assert r['qc']['pH2OPa']=='partial_night_bin_masked';assert abs(r['support'][f]['min']-min(v))<5.1e-8 and abs(r['support'][f]['max']-max(v))<5.1e-8
                if f=='pH2OPa':b=r['pH2OPartialNightPa']
                else:continue
            d=abs(b-st.median(v));err=max(err,d);assert d<5.1e-8,(k,f,b,st.median(v),d)
    observed=[r for r in x['rows']if r['humidityValid']];assert all((r['sol'],r['bin'])in group for r in observed if r['pH2OPa'] is not None)
    summary=Counter();pErr=Counter();gaps=[]
    for r in x['rows']:
        if r['sol'] in range(138,149):assert r['tSurfaceK'] is None
        if not r['humidityValid']:continue
        key='dry' if r['sol']<200 else 'wet' if r['sol']<320 else 'reserve'
        summary[key+'_humidity']+=1;summary[key+'_air']+=r['airForcingValid'];summary[key+'_surfaceProxy']+=r['forcingValid'];summary[key+'_surfaceStrict']+=r['forcingStrict'];pErr[key+'_sourcePerror']+=r['pH2OErrorPa'] is not None;pErr[key+'_authorPerror']+=r.get('authorPH2OErrorPa') is not None
        q=r.get('support',{});h=q.get('pH2OPa');a=q.get('tAirK');t=q.get('tSurfaceK')
        if not h or not a:continue
        gap=lambda v:max(v['firstLTST']-h['lastLTST'],h['firstLTST']-v['lastLTST'],0)*60
        gaps.append({'air':gap(a),'surface':gap(t) if t else None})
    author={}
    for s in x['authorSources']:
        f='fmi-vmr60.txt' if 'VMR_' in s['url'] else 'fmi-rhair.txt';raw=(work/f).read_bytes();assert sha(raw)==s['sha256'] and hashlib.md5(raw).hexdigest()==s['md5'];author[f]=s['nSelected']
    return {'fixtureSHA256':sha(fixture.read_bytes()),'sourcePackets':len(x['sources']),'missing':x['missing'],'allProductRecords':allRecords,'humidityQCCounts':dict(count),'rawCountVerified':dict(rawcounts),'matchedHumidityBins':nMatchedRows,'maxGroupedMedianDelta':err,'observedSupport':dict(summary),'uncertaintySupport':dict(pErr),'maxAirTimestampGapLTMin':max(v['air']for v in gaps) if gaps else None,'maxSurfaceTimestampGapLTMin':max((v['surface']for v in gaps if v['surface'] is not None),default=None),'authorSameSensorFilesPinned':author,'note':'No independent daytime humidity or kinetic surface T. Ground brightness not equivalent to exact thermometric T; wheel-clearance missing means not strict. Authors derivative data same HS sensor; no independent instrument validation.'}
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('work',type=Path);p.add_argument('fixture',type=Path);p.add_argument('out',type=Path);a=p.parse_args();a.out.write_text(json.dumps(audit(a.work,a.fixture),indent=2,sort_keys=True,allow_nan=False)+'\n')
