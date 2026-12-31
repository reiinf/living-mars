"""Consolidate only a complete matched Q207 two-macro trajectory."""
from pathlib import Path
import json
P=Path(__file__).resolve().parent
c=json.loads((P/'cloud100h1p5625.json').read_text()); assert len(c['steps'])==2 and [s['elapsed'] for s in c['steps']]==[900,1000]
old=json.loads((P.parent/'Q-201/results.json').read_text()); assert old['cases'][-1]['inner']==3.125
m=dict(inner=c['inner'])
for k in ('settleKg','fallKg','released','activated','releaseEvents','evaporatedKg','depositedKg','settledN'):m[k]=sum(s[k] for s in c['steps'])
for k in ('globalIce','globalVapor','globalGround','groundN'):m[k]=c['steps'][-1][k]
a0=old['summary'][-1]['settleKg'];m['groundStepChangePercent']=100*(m['settleKg']-a0)/a0;m['continuationTOA']=c['continuationTOA'];m['cpu']=c['cpu']
(P/'results.json').write_text(json.dumps(dict(scope='Q207 conditional Q193 macro100 h1.5625 from Q181 t800 actual cloud opening, matched 200 seconds',cases=[c],summary=[m],totalOperatorAssertions=c['assertions']),indent=2,allow_nan=False)+'\n');print(m)
