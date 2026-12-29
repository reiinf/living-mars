import json
from pathlib import Path
from dataclasses import asdict,replace
from solver import *
base=Path(__file__).resolve().parents[1]
q26=json.loads((base/'Q-26/solver/results.json').read_text())
results={}
for ex in q26['example']:
    if ex['classification']!='conditional-warm-exposed': continue
    r=ex['row']; o=ex['outcomes']['reference1h']; fluid=o['fluid']; w,s=o['waterMassBefore'],o['saltBefore']
    c=Column(A=.2,theta=.25,depth=.1,donor=(w+s)/fluid['densityKgM3'],donor_area=1,
      gas=.005,p0=r['ambientPa'],rho=fluid['densityKgM3'],mu=fluid['viscosityPaS'],
      k=1e-13,pc=1000,gravity=3.71,cosine=1,G=0)
    cases={}
    for sec in (3600,86400):
        arr=[]
        for G in (0,1e-13,1e-12,1e-11,1e-10,1e-9,1e-8):
            m=simulate(replace(c,G=G),sec)
            f=m['volume']/c.donor
            m.update(G=G,water=w*f,salt=s*f,donor_water=w*(1-f),donor_salt=s*(1-f))
            arr.append(m)
        m=simulate(c,sec,'vented'); f=m['volume']/c.donor
        m.update(G='perfectly vented',water=w*f,salt=s*f,donor_water=w*(1-f),donor_salt=s*(1-f)); arr.append(m)
        cases[str(sec)]=arr
    results[r['site']]=dict(input=asdict(c),w=w,s=s,source_age=r['age'],sealed_bound_water=w*sealed_bound(c)/c.donor,q26_water_1h=o['transferWaterKg'],sweep=cases)
print(json.dumps(results,indent=2,sort_keys=True))
