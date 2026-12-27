#!/usr/bin/env python3
"""Independent checks of archived MEDA source files (standard library only).
Usage: python meda-source.py /path/to/../radiation/sources.json /raw/cache
Requires archived original raw CSV/XML, not packaged in runtime or release.
"""
import sys,json,hashlib,csv,xml.etree.ElementTree as ET,statistics
from pathlib import Path
sources,cache=map(Path,sys.argv[1:]);s=json.loads(sources.read_text());wind={};midnight={};sha=lambda b:hashlib.sha256(b).hexdigest();assert len(s)==29
units_checked=0;products=0
for p in s:
    f=cache/Path(p['url']).name;label=f.with_suffix('.xml');b=f.read_bytes();x=label.read_bytes();assert sha(b)==p['sha256'];assert sha(x)==p['labelSha256']
    root=ET.fromstring(x);assert root.findtext('.//{*}md5_checksum')==hashlib.md5(b).hexdigest()
    assert root.findtext('.//{*}file_name')==f.name;products+=1
    if p['product'] not in ['DER_WS','CAL_RDS']:continue
    fields={i.findtext('{*}name'):i.findtext('{*}unit') for i in root.findall('.//{*}Field_Delimited')}
    with f.open(newline='') as stream:
      rows=csv.DictReader(stream)
      if p['product']=='DER_WS':
        assert fields['HORIZONTAL_WIND_SPEED']=='meter/second';units_checked+=1
        n=unknown=valid=0;vs=[]
        for r in rows:
          n+=1
          if not r['BOTH_BOOMS_USED_FOR_RETRIEVAL'].strip() and not r['HORIZONTAL_WIND_SPEED_UNCERTAINTY'].strip():unknown+=1
          speed=float(r['HORIZONTAL_WIND_SPEED']) if r['HORIZONTAL_WIND_SPEED'] else float('nan')
          if r['ROVER_STILL']=='1' and 0<=speed<=40:valid+=1;vs.append(speed)
        assert n==unknown==p['records'];assert valid==p['counts']['reportedUnknown'];wind[p['sol']]={'rows':n,'bothMissing':unknown,'unqualifiedReported':valid,'minMS':min(vs),'maxMS':max(vs)}
      else:
        assert fields['RDS_TOP_7_HG']==fields['RDS_TOP_7']=='watt/m2';units_checked+=2
        n=0;v=[]
        for r in rows:
          n+=1;h,m,ss=map(float,r['LTST'].split()[-1].split(':'));t=h+m/60+ss/3600
          if not (t<.5 or t>=23.5) or r['ROVER_STILL']!='1' or r['ROVER_HGA_STILL']=='0' or not r['RDS_TOP_7_HG']:continue
          q=float(r['RDS_TOP_7_HG']);
          if -1<=q<=700:v.append(q)
        assert n==p['records']
        midnight[p['sol']]={'LTSTwindow':'23:30–00:30','validHighGainRows':len(v),'meanWm2':statistics.mean(v) if v else None,'minWm2':min(v) if v else None,'maxWm2':max(v) if v else None}
assert sum(x['rows'] for x in wind.values())==163079
assert all(x['meanWm2']<.001 for k,x in midnight.items() if k in [185,187,188])
print(json.dumps({'productsHashesAndPDSMD5Verified':products,'unitsChecked':units_checked,'wind':wind,'trueSolarMidnightRawHighGain':midnight,'note':'No geometry/uncertainty-qualified wind; this independent midnight window does not reconstruct missing light hours'},indent=2))
