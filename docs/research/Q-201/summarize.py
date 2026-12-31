"""Consolidate only fully accepted two-macro cases; preserve optional partial records."""
from pathlib import Path
import json
P=Path(__file__).resolve().parent
R=[]
for f in P.glob('cloud100h*.json'):
 c=json.loads(f.read_text())
 if len(c['steps'])==2:R.append(c)
R.sort(key=lambda c:-c['inner']);metrics=[]
prior=json.loads((P.parent/'Q-193/results.json').read_text());prev=next(c for c in prior['cases'] if c['name']=='cloud100h50');prevA=sum(s['settleKg'] for s in prev['stats']);prevD=None
for c in R:
 row=dict(inner=c['inner'])
 for k in ('settleKg','fallKg','released','activated','releaseEvents','evaporatedKg','depositedKg','settledN'):row[k]=sum(s[k] for s in c['steps'])
 for k in ('globalIce','globalVapor','globalGround','groundN'):row[k]=c['steps'][-1][k]
 a=row['settleKg'];delta=a-prevA;row['groundStepChangePercent']=100*delta/prevA;row['groundStepDifferenceRatio']=None if prevD is None else delta/prevD
 row['cpu']=c['cpu'];row['continuationTOA']=c['continuationTOA'];metrics.append(row);prevD=delta;prevA=a
out=dict(scope='research only, fixed macro100, Q181 t800 actual cloud opening, matched 200s',cases=R,summary=metrics,totalOperatorAssertions=sum(c['assertions'] for c in R))
(P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
for x in metrics:print(x)
