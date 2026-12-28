#!/usr/bin/env python3
"""Compact previous-day surface state lookup, exactly from published Q13 spectral CSV.
Regenerate Q13 paired run to recover original CSV; no new state evolution."""
from pathlib import Path
import argparse, csv, gzip, hashlib, io, json, math, os, subprocess
H=Path(__file__).resolve().parent
sha=lambda b:hashlib.sha256(b).hexdigest()
SOURCE='e510fb0ce803fb3ab4eebd3ff3b2bf8088f8539153a92fb51815d4fcb318e63b'
def run(p):
    b=p.read_bytes()
    if p.suffix=='.gz':b=gzip.decompress(b)
    if sha(b)!=SOURCE:raise ValueError('Q13 spectral CSV source SHA differs')
    rows=[list(map(float,x)) for x in list(csv.reader(io.StringIO(b.decode())))[1:]]
    assert len(rows)==687 and all(len(r)==147 for r in rows)
    data=json.loads(subprocess.check_output(['python3',str(H/'join-dust.py')]))
    def dist(a,b):return abs((a-b+540)%360-180)
    keys={}
    for z in data['rows']:
        j=min(range(len(rows)),key=lambda i:dist(rows[i][1],z['Ls']))
        assert j>0 and dist(rows[j][1],z['Ls'])<.4
        i=min(35,max(0,math.floor((z['lat']+90)/5)));r=rows[j-1];g=-87.5+5*i
        key=f'{z["v"]}:{z["geoRow"]}'
        keys[key]={'latBandCenter':g,'currentDay':int(rows[j][0]),'currentLs':rows[j][1],
            'openingDay':int(r[0]),'openingLs':r[1],'openingPressureMbar':r[2],
            'openingCO2iceKgM2':r[3+4*i+3],'bareA45':(.2 if g>0 else .3) if abs(g)>=50 else .23,'frostA':.39 if g>0 else .51}
    return {'sourceUncompressedSHA256':SOURCE,'method':'Observed geometry nearest Q13 spectral last-year CSV row; previous row is opening frost/pressure; same frozen condition in all optics branches. CSV is rounded 1e-6 and no local observed frost claim.','tesRowsSHA':data['tesSHA'],'dustRowsSHA':data['sourceSHA'],'rows':keys}
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('csv',type=Path);p=a.parse_args();print(json.dumps(run(p.csv),indent=2))

