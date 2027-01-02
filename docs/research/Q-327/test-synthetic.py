#!/usr/bin/env python3
"""Synthetic tests only. Never read or search station data. Test negative controls and uncertainty enclosures."""
import hashlib, json
from pathlib import Path
import numpy as np
import station
P=Path(__file__).parent
for l in (P/'PREREG.sha256').read_text().splitlines():
    expected,name=l.split()
    assert hashlib.sha256((P/name).read_bytes()).hexdigest()==expected,(name,'freeze changed')
pred=np.loadtxt(P/'prediction.csv',delimiter=',',skiprows=1)
ls=np.arange(.25,360.,.5);sol=np.arange(len(ls));pressure=np.interp(ls,pred[:,0],pred[:,1],period=360)
out=station.leino(sol,ls,pressure,pred);score=out['scores']['dynamic_height']
assert score['nominal_pass'] and score['normalized_RMSE']<1e-12
assert score['status_with_published_error_envelope']=='unresolved' # a perfect nominal fit is not a robust +/-24 Pa fit
bad=station.leino(sol,ls,pressure[::-1],pred)
assert not bad['scores']['dynamic_height']['nominal_pass']
for test,ex in [(lambda:station.leino(sol,np.mod(ls+20,360),pressure,pred),ValueError),
    (lambda:station.leino(sol[ls<250],ls[ls<250],pressure[ls<250],pred),station.CoverageError),
    (lambda:station.leino(np.zeros_like(sol),ls,pressure,pred),ValueError),
    (lambda:station.leino(sol,ls,np.ones(len(ls))*700,pred),station.CoverageError)]:
    try:test()
    except ex:pass
    else:raise AssertionError('missing negative control')
phase=np.arange(300,750,.25)%360; t=np.column_stack([phase,np.interp(phase,pred[:,0],pred[:,1],period=360),np.ones(len(phase))*4])
ids,ob,mc,cells,meta=station.extract(t,pred)
assert len(ids)==36 and meta['MY35_rows_before_validity']==1440
assert all(len(a)==10 for a in cells)
assert abs(np.mean((ob[:,2]-ob[:,1])/2)-6.9)<1e-10
for f in [lambda:station.extract(t[:1490],pred),lambda:station.extract(t[::-1],pred),lambda:station.extract(t[~((t[:,0]>60)&(t[:,0]<110))],pred)]:
    try:f()
    except station.CoverageError:pass
    else:raise AssertionError('missing chronology/coverage refusal')
# Random deterministic numerical witnesses: every perturbed metric must be within its conservative
# analytic envelope. This does not turn a systematic stress bound into a sampling confidence level.
rng=np.random.default_rng(327); nominal=station.score(ids,ob,mc[:,0],mc[:,2]);limits=nominal['criterion_intervals'];m=mc[:,0]/mc[:,0].mean();z=mc[:,2]/mc[:,2].mean()
for _ in range(120):
    raw=rng.uniform(ob[:,1],ob[:,2]); o=raw/raw.mean();fm=10*ids[m.argmin()]+5; fo=10*ids[o.argmin()]+5
    vv={'vs_flat_mse_reduction':np.mean((o-1)**2-(o-m)**2),'vs_altitude_null_mse_reduction':np.mean((o-z)**2-(o-m)**2),'corr':station.corr(o,m),'abs_range_error':abs(np.ptp(o)-np.ptp(m)),'minimum_phase_error_deg':station.cdist(fm,fo)}
    for k,v in vv.items():assert limits[k][0]-2e-13<=v<=limits[k][1]+2e-13,(k,v,limits[k])
assert np.array_equal(station.load_table(b'# Ls p 3sigma\n01 02 03\n'),np.array([[1.,2.,3.]]))
print('PASS: freeze, source chronology, common support, negative controls and 120 uncertainty witnesses; synthetic data only.')
