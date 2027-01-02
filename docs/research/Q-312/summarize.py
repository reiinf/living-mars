"""Final comparison against the smallest fixed partition in each bracket.
An error proxy, not a proof of convergence or real weather."""
from pathlib import Path
import json,numpy as np
P=Path(__file__).parent.resolve()
cfg=json.loads((P/'config.json').read_text());d=json.loads((P/'results.json').read_text())
rows=[]
for w in d['windows']:
 name=w['name'];c=[x for x in d['cases']if x['window']==name];ref=min([x for x in c if x['mode']=='fixed' and x['status']=='complete'],key=lambda x:x['parameter'])
 with np.load(P/ref['file'],allow_pickle=False)as a:z=a['states'][-1]
 for x in c:
  with np.load(P/x['file'],allow_pickle=False)as a:st=a['states'][-1]
  comp=x['status']=='complete' and x['coveredSeconds']==ref['coveredSeconds']
  err=float(np.max(abs(st-z)/(np.array(cfg['stockFloors'])+np.maximum(abs(st),abs(z)))))if comp else None
  rows.append(dict(window=name,mode=x['mode'],parameter=x['parameter'],status=x['status'],coveredSeconds=x['coveredSeconds'],acceptedSteps=x['acceptedSteps'],distinctEvaluations=x['distinctEvaluations'],rejectedTrials=sum(t['decision']!='acceptFine'for t in x['trials']),negativeSteps=x['negativeSteps'],minH=x['minH'],maxH=x['maxH'],totalDeltaPa=x['totalDeltaPa'],N85final=x['finalN85KgM2'],N75final=x['finalN75KgM2'],maxN85ContactJumpPa=x['maxN85ContactJumpPa'],fixedReferenceH=ref['parameter'],endpointNormalizedError=err,pressureDifferencePa=x['totalDeltaPa']-ref['totalDeltaPa']if comp else None,N85DifferenceKgM2=x['finalN85KgM2']-ref['finalN85KgM2']if comp else None))
out=dict(scope='same initial state, same finite forcing bracket, different time partitions; finest finite partition reference only, no convergence theorem',rows=rows)
(P/'summary.json').write_text(json.dumps(out,indent=2,allow_nan=False))
for row in rows:print(row)
