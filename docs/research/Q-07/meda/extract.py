#!/usr/bin/env python3
"""Retrieve pinned NASA PDS products. Cache archives outside the published project.
Run: python3 extract.py --fetch [--cache /tmp/meda27] ; or --screen for 4 optics checks.
The shipped reduction is usable offline; cache is for replay from primary products."""
import argparse, csv, hashlib, io, json, math, sys, time, urllib.request, xml.etree.ElementTree as ET
from pathlib import Path
from statistics import median
from concurrent.futures import ThreadPoolExecutor
ROOT='https://atmos.nmsu.edu/PDS/data/PDS4/Mars2020/mars2020_meda'
HERE=Path(__file__).resolve().parent
TRAIN=(30,31); VALID=(34,35); SEQ=tuple(range(30,36)); SCREEN=(138,140,143,145)
VERS={'CAL_RDS':1,'CAL_ATS':1,'DER_TIRS':4,'CAL_TIRS':4,'DER_PS':1}
def url_for(sol,prod,version):
    base='calibrated' if prod.startswith('CAL') else 'derived'
    bucket=sol//90*90
    name=('WE__%04d___________%s'%(sol,prod)).ljust(43,'_')+'P%02d'%version
    return f'{ROOT}/data_{base}_env/sol_{bucket:04}_{bucket+89:04}/sol_{sol:04}/{name}'
def get(cache,url,fetch):
    path=cache/url.split('/')[-1]
    if path.exists():return path.read_bytes()
    if not fetch:raise FileNotFoundError(path)
    for n in range(4):
        try:
            with urllib.request.urlopen(url,timeout=60) as res: data=res.read()
            if data.startswith(b'<html') or data.startswith(b'<!DOCTYPE HTML'): raise ValueError('HTML instead of product')
            path.write_bytes(data); return data
        except Exception as e:
            if n==3:raise
            time.sleep(1+n)
def v(r,key):
    try:
        x=float(r[key]); return x if math.isfinite(x) else None
    except (KeyError,ValueError,TypeError):return None
def valid(x,lo,hi):return x is not None and lo<=x<=hi
def good(r,*flags):return all(r.get(k)=='1' for k in flags)
def moment(r,sol):
    day,t=r['LMST'].split('M')
    if int(day)!=sol: raise ValueError(f'wrong LMST sol {day} vs {sol}')
    h,m,s=map(float,t.split(':'));return h+m/60+s/3600
def proc(args):
    sol,prod,cache,fetch,screen=args
    version=VERS[prod]
    # Explicit archive product versions verified against NASA PDS labels.
    if prod=='CAL_RDS':version={31:2,32:2,33:3,34:2}.get(sol,1)
    if prod=='DER_TIRS' and sol in SCREEN:version=3
    url=url_for(sol,prod,version)
    xml=get(cache,url+'.xml',fetch)
    raw=get(cache,url+'.CSV',fetch)
    root=ET.fromstring(xml); find=lambda term:root.findtext('.//{*}'+term)
    n_expected=int(root.findtext('.//{*}Table_Delimited/{*}records')); assert hashlib.md5(raw).hexdigest()==find('md5_checksum'), 'PDS file integrity'; t0=find('start_date_time');t1=find('stop_date_time')
    if find('file_name')!=url.split('/')[-1]+'.CSV':raise ValueError('label mismatch')
    bins={}; counts={}; flags={}; nread=0
    lim=48
    def add(key,t,x):
        j=min(47,int(t*2))
        if key not in bins:bins[key]=[[0.,0.,0,None,None] for i in range(lim)]
        b=bins[key][j];b[0]+=t;b[1]+=x;b[2]+=1
        b[3]=x if b[3] is None else min(b[3],x);b[4]=x if b[4] is None else max(b[4],x)
    def count(k):counts[k]=counts.get(k,0)+1
    for r in csv.DictReader(io.StringIO(raw.decode('ascii'))):
        nread+=1;t=moment(r,sol)
        if prod in ('CAL_TIRS','DER_TIRS'):
            for key in ['ROVER_STILL','ROVER_LOW_TILT','RSM_HEAD_OUTSIDE_TIRS_UPWARD_LOOKING_FOV','WHEEL_OUTSIDE_TIRS_DOWNWARD_LOOKING_FOV','SUN_OUTSIDE_TIRS_FOV','TIRS_GROUND_FOOTPRINT_NOT_IN_SHADOW','ROVER_HGA_OFF','SKYCAM_OFF']:
                z=flags.setdefault(key,{});flag=r[key] or 'missing'; z[flag]=z.get(flag,0)+1
            base=good(r,'ROVER_STILL','ROVER_LOW_TILT')
            if screen:
                # Selection accesses only geometry and local time, never numeric target/forcing.
                if base and good(r,'SUN_OUTSIDE_TIRS_FOV','RSM_HEAD_OUTSIDE_TIRS_UPWARD_LOOKING_FOV'):add('sky-clear',t,1.)
                if base and good(r,'WHEEL_OUTSIDE_TIRS_DOWNWARD_LOOKING_FOV','TIRS_GROUND_FOOTPRINT_NOT_IN_SHADOW'):add('ground-clear',t,1.)
                if base and good(r,'SUN_OUTSIDE_TIRS_FOV','RSM_HEAD_OUTSIDE_TIRS_UPWARD_LOOKING_FOV','WHEEL_OUTSIDE_TIRS_DOWNWARD_LOOKING_FOV','TIRS_GROUND_FOOTPRINT_NOT_IN_SHADOW'):add('both-clear',t,1.)
                continue
            if prod=='CAL_TIRS':
                x=v(r,'GROUND_TEMP'); u=v(r,'GROUND_TEMP_UNCERTAINTY')
                if base and valid(x,120,350) and valid(u,0,10) and good(r,'TIRS_GROUND_FOOTPRINT_NOT_IN_SHADOW') and r.get('WHEEL_OUTSIDE_TIRS_DOWNWARD_LOOKING_FOV')!='0':
                    add('groundK',t,x)
                    if good(r,'WHEEL_OUTSIDE_TIRS_DOWNWARD_LOOKING_FOV'):count('strictTarget')
            else:
                x=v(r,'DOWNWARD_LW_IRRADIANCE');u=v(r,'DOWNWARD_LW_IRRADIANCE_UNCERTAINTY')
                if base and good(r,'SUN_OUTSIDE_TIRS_FOV') and valid(x,0,250) and valid(u,0,25):
                    add('skyReportedW',t,x)
                    if good(r,'RSM_HEAD_OUTSIDE_TIRS_UPWARD_LOOKING_FOV'):add('skyStrictW',t,x)
        elif prod=='CAL_RDS':
            x=v(r,'RDS_TOP_7')
            if good(r,'ROVER_STILL') and r.get('ROVER_HGA_STILL')!='0' and valid(x,-1,700):
                add('top7W',t,max(0.,x))
                if good(r,'ROVER_HGA_STILL'):count('rdsConfirmedHgaStill')
        elif prod=='CAL_ATS':
            x=[v(r,'ATS_LOCAL_TEMP'+str(i)) for i in (1,2,3)];x=[a for a in x if valid(a,120,350)]
            if len(x)>=2:add('airK',t,median(x))
        elif prod=='DER_PS':
            x=v(r,'PRESSURE');u=v(r,'PRESSURE_UNCERTAINTY')
            if valid(x,300,1200) and (u is None or valid(u,0,100)):
                add('pPa',t,x)
                count('pressureSigmaMissing' if u is None else 'pressureSigmaReported')
    if nread!=n_expected:raise ValueError(('record count',sol,prod,nread,n_expected))
    for k in bins:
        bins[k]=[None if b[2]<30 else [round(b[0]/b[2],6),round(b[1]/b[2],6),b[2],round(b[3],6),round(b[4],6)] for b in bins[k]]
    meta=dict(sol=sol,product=prod,url=url+'.CSV',sha256=hashlib.sha256(raw).hexdigest(),
              labelSha256=hashlib.sha256(xml).hexdigest(),records=nread,startUtc=t0,stopUtc=t1,
              lid=find('logical_identifier'),version=find('version_id'),counts=counts,flags=flags)
    return sol,bins,meta
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--cache',type=Path,default=Path('/tmp/mars-meda-27'));ap.add_argument('--fetch',action='store_true');ap.add_argument('--screen',action='store_true')
    a=ap.parse_args();a.cache.mkdir(parents=True,exist_ok=True)
    jobs=[(s,p,a.cache,a.fetch,a.screen) for s in (SCREEN if a.screen else SEQ) for p in (['DER_TIRS'] if a.screen else ['DER_TIRS','CAL_ATS','CAL_RDS','DER_PS']+(['CAL_TIRS'] if s in TRAIN+VALID else []))]
    def run(t):
        out=proc(t);print('read',t[:2],file=sys.stderr,flush=True);return out
    with ThreadPoolExecutor(4) as ex: out=list(ex.map(run,jobs))
    bins={};sources=[]
    for sol,channels,src in out:
        bins.setdefault(str(sol),{}).update(channels);sources.append(src)
    if a.screen:
        data={s:{key:len({i//2 for i,v in enumerate(ch.get(key,[])) if v is not None}) for key in ['sky-clear','ground-clear','both-clear']} for s,ch in bins.items()}
        result=dict(sols=SCREEN,hoursWithAtLeast30Rows=data,sources=sources)
        (HERE/'screen.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        (HERE/'bins.json').write_text(json.dumps(dict(schema=1,train=TRAIN,holdout=VALID,units=['meanLMSTHour','meanValue','n','min','max'],sols=bins),separators=(',',':'))+'\n')
        (HERE/'sources.json').write_text(json.dumps(sources,indent=2)+'\n')
if __name__=='__main__':main()

