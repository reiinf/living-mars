import json
from pathlib import Path
from dataclasses import replace
from model import *
base=Path(__file__).resolve().parents[2]
q28=json.loads((base/'Q-28/results.json').read_text())
q24=json.loads((base/'Q-24/solver/results.json').read_text())
r={}
for f in q24['selectedFrames']['103']:
    if f['site'] not in q28:continue
    a=q28[f['site']];c=Column(**a['input']); w,s=a['w'],a['s']; T=f['TgC']+273.15
    y=f['initialPco2Mbar']/f['Pmb'];N=c.p0*c.gas/(R*T)
    trials={}
    for seconds in [3600,86400]:
      for G in [0,1e-11,1e-10,1e-9]:
        cc=replace(c,G=G)
        for rate in [0,1e-5,1e-3,'equilibrium']:
          trials[f'{seconds}/{G}/{rate}']=solve(cc,T,w,s,y,seconds,rate)
    # fixed total carbon with 10% initially preloaded in donor, alternative unknown state
    pre=solve(c,T,w,s,y,3600,1e-3,initial_aq=.1*y*N)
    r[f['site']]=dict(input=a['input'],w=w,s=s,T=T,CO2_mole_fraction=y,
     source_age=103,eq_sealed_bound_water_kg=equilibrium_bound(c,T,w,s,y)*w/c.donor,
     q28_sealed_bound_water_kg=a['sealed_bound_water'],trials=trials,preloaded_donor_10pct=pre)
print(json.dumps(r,indent=2,sort_keys=True))
