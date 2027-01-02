#!/usr/bin/env python3
"""Read only measured InSight (not MSL or MCD) from the author Fig.1 left panel.
This decoding adapter was written after the preregistered station.leino() and data identity were fixed.
"""
from pathlib import Path
import argparse, csv, hashlib, io, json
import numpy as np
import station
HERE=Path(__file__).parent
EXPECT='94fbb6fe975c10a974842c58ca159eb886745b3f8baf736d7fda43fb9209ad94'
META={'product':'Leino et al. (2023), doi:10.1029/2023JE007957, FMI B2SHARE fig1_left_panel_data.csv v3','catalog':'https://fmi.b2share.csc.fi/records/7pv44-1aw64','license':'CC BY 4.0','source_columns':['Ls (InSight)','Sol-averaged pressure (InSight)'],'units':['deg','Pa'],'MY':'35, from original figure caption; not a PDS year index','sha256':EXPECT,'md5_catalog':'12ee54362356b4c71bfebd86f1f5e2ec','primary_Lange_test':'NOT RUN: authenticated primary data bytes not available; no quantitative result on that product'}
def read(path):
    b=path.read_bytes()
    if hashlib.sha256(b).hexdigest()!=EXPECT or hashlib.md5(b).hexdigest()!=META['md5_catalog']: raise ValueError('not the verified author file v3')
    rows=csv.DictReader(io.StringIO(b.decode('utf-8-sig')))
    if any(rows.fieldnames.count(col)!=1 for col in META['source_columns']):raise ValueError('ambiguous observed InSight column')
    l=[];p=[]
    for row in rows:
        a,h=(row[n].strip() for n in META['source_columns'])
        if not a and not h:continue
        if not a or not h:raise ValueError('mismatched phase/pressure')
        l.append(float(a));p.append(float(h))
    if len(l)!=555:raise ValueError('source row count mismatch')
    return np.array(l),np.array(p)
def run(path):
    ang,pressure=read(path);prediction=np.loadtxt(HERE/'prediction.csv',skiprows=1,delimiter=',')
    try:out=station.leino(np.arange(len(ang)),ang,pressure,prediction)
    except station.CoverageError as e:out={'decision':'insufficient data','reason':str(e)}
    # Unique row ordinal, not a calendar sol or a fresh raw-telemetry QC check.
    return {'source':META,'receipt_sha256':hashlib.sha256((HERE/'PREREG.sha256').read_bytes()).hexdigest(),**out}
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('csv',type=Path);args=a.parse_args()
    print(json.dumps(run(args.csv),indent=2,allow_nan=False))
