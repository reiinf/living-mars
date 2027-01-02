"""Small result index and matched grid/time sensitivity, no duplicated raw vectors."""
from pathlib import Path
import hashlib,json,numpy as np
from codec import decode_temperature
P=Path(__file__).resolve().parent
R={a['name']:a for f in P.glob('*.json') if f.name not in ('measurements.json','scope-results.json','verification.json','guard-results.json','summary.json') for a in [json.loads(f.read_text())]}
base=[];grid=[]
for rho in (1540,1660):
 for pp in (400,600,800,1000):
  a=R[f'mms-{rho}-{pp}-r4'];base.append(dict(rho=rho,P=pp,initialSource=a['initialExcessJm2'],equilibriumK=a['equilibriumK'],Tdomain=[a['material']['lo'],a['material']['hi']],oneSol=a['marks'][-1]))
 for pref in ([f'mms-{rho}-{600 if rho==1540 else 400}-r2',f'mms-{rho}-{600 if rho==1540 else 400}-r4',f'mms-{rho}-{600 if rho==1540 else 400}-r8',f'mms-{rho}-{600 if rho==1540 else 400}-r8-dt75']):
  a=R[pref];grid.append(dict(name=pref,refine=a['refine'],dt=a['nominalDt'],marks=a['marks']))
summary=dict(cases=len(R),steps=sum(r['steps']for r in R.values()),maxCumulativeResidual=max(r['maxCumulativeResidual']for r in R.values()),maxContactLedgerResidual=max(r['maxSourceFluxResidual']for r in R.values()),byPressure=base,gridAndTime=grid)
(P/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n');print(json.dumps(summary,indent=2))
