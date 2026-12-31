"""Combine independent disjoint replay subsets. Both subsets run same verifier."""
from pathlib import Path
import json,sys
P=Path(__file__).resolve().parent
def merge(paths):
 a,b=[json.loads(Path(x).read_text()) for x in paths];cases={};eventCount=0;eventMax=0.
 for x in (a,b):
  for k,v in x['cases'].items():
   if k=='eventIntegralCount':eventCount+=v
   elif k=='eventMaxAbsSeconds':eventMax=max(eventMax,v)
   else:
    assert k not in cases;cases[k]=v
 assert set(cases)=={c['name'] for c in json.loads((P/'results.json').read_text())['cases']}
 cases['eventIntegralCount']=eventCount;cases['eventMaxAbsSeconds']=eventMax
 out=dict(assertions=a['assertions']+b['assertions'],maxScaledDifference=max(a['maxScaledDifference'],b['maxScaledDifference']),cases=cases,replayBatches=[dict(cases=[k for k in x['cases'] if isinstance(x['cases'][k],dict)],assertions=x['assertions'])for x in (a,b)])
 (P/'verification.json').write_text(json.dumps(out,indent=2)+'\n');return out
if __name__=='__main__':print(merge(sys.argv[1:]))
