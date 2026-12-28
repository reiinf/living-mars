#!/usr/bin/env python3
"""NASA PDS assessment TES sample: deterministic chosen orbits, data quality, derive only band integrals.
Usage: python3 select-tes.py opacity.json /tmp/q13-teswaven.tab /tmp/q13-tes21.tab /tmp/q13-tes34.tab tes-observations.json
"""
import sys,json,hashlib
from pathlib import Path
import numpy as np
op=json.loads(Path(sys.argv[1]).read_text())
wn=np.loadtxt(sys.argv[2],delimiter=',')[:,1]
assert len(wn)==143 and np.all(np.diff(wn)>0)
bands=[(b['lo'],b['hi']) for b in op['bands'] if b['lo']>=400 and b['hi']<=1650]
sha=lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
raw=[]
for orbit,path in [(21,sys.argv[3]),(34,sys.argv[4])]:
    b=Path(path).read_bytes()
    assert len(b)%1868==0 and b'LABEL_RECORDS                   = 5' in b[:9340]
    rows=[]
    for rid in range(5,len(b)//1868):
        x=b[rid*1868:(rid+1)*1868]
        try:
            seq=int(x[15:20]);det=int(x[29:30]);lat=float(x[39:46]);lon=float(x[31:38]);emi=float(x[55:62]);inc=float(x[63:70]);alt=int(x[117:122]);lt=float(x[129:134]);Ts=float(x[143:150]);bol=float(x[135:142]);rad=np.array([float(x[151+12*i:151+12*(i+1)]) for i in range(143)])
        except ValueError:continue
        # Detector 3 fixed; illuminated, on surface, nearly nadir; warm enough that TES surface T estimate
        # is reasonably supported, no filtering on model fit or residual.
        if not (det==3 and 0<=emi<20 and 0<=inc<90 and alt==0 and 240<=Ts<=310 and np.min(rad[24:126])>0):continue
        values=[]
        for lo,hi in bands:
            nu=np.r_[lo,wn[(wn>lo)&(wn<hi)],hi]
            # Units W/(cm² sr cm^-1) -> equivalent pi* directional radiance W/m² per band.
            values.append(float(np.trapz(np.interp(nu,wn,rad)*1e4*np.pi,nu)))
        rows.append(dict(orbit=orbit,record=rid+1,sequence=seq,detector=det,lat=lat,westLon=lon,emissionDeg=emi,incidenceDeg=inc,localHour=lt,surfaceK=Ts,bolometricBrightnessK=bol,bandRadiantEquivalentWm2=values))
    assert len(rows)>=12
    chosen=np.round(np.linspace(0,len(rows)-1,12)).astype(int)
    raw.append(dict(orbit=orbit,role='development' if orbit==21 else 'holdout',sha256=sha(path),eligible=len(rows),selected=[rows[j] for j in chosen]))
doc=dict(source='NASA PDS MGS-M-TES-3-SAMPLER-V1.0, orbit insertion assessment, calibrated radiance (ASCII), https://pds-geosciences.wustl.edu/mgs/mgs-sampler/mgs_0001/tes/radiance/',wavenumberSha256=sha(sys.argv[2]),selection='preselected orbit21 vs orbit34; detector#3, emission<20deg, incidence<90deg, altitude0, 240<=retrieved surfaceK<=310, positive channel 25..126; 12 evenly spaced among eligible record indices; no best spectral fit selection',radiance='π I at observed geometry, NOT hemispheric TOA flux',bands=bands,records=raw)
Path(sys.argv[5]).write_text(json.dumps(doc,indent=2)+'\n')
