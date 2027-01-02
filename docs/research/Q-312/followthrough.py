"""One fixed next macro bracket detects moving the dip past the primary
window boundary. Same forcing, same controller, exact preceding endpoints.
Post-horizon diagnostic; not a new selected trajectory or tuning."""
from pathlib import Path
import json,numpy as np
from experiment import P,q,Case,sha,js
def run():
 cfg=json.loads((P/'config.json').read_text());f=json.loads((P/'follow-config.json').read_text());d=json.loads((P/'results.json').read_text())
 src=P.parent/cfg['source'];idx=json.loads((src/'continue-index.json').read_text());c=idx['chunks'][cfg['sourceSol']-1]
 with np.load(src/c['file'],allow_pickle=False)as a:s=a['states'];r=a['records'];st=a['stats']
 sources={(x['mode'],x['parameter']):x for x in d['cases'] if x['window']==f['window']}
 def end(x):
  with np.load(P/x['file'],allow_pickle=False)as a:return a['states'][-1].copy()
 assert np.array_equal(end(sources['adaptive',.02]),end(sources['adaptive',.005]))
 i=f['sourceFollowingLocalStep'];ii=int(r[i,2]);assert r[i,1]==f['followingSeconds'] and ii==sources['fixed',1200.]['forcingIndex']
 fc=dict(cfg,windowSeconds=f['followingSeconds'])
 out=dict(scope=f['scope'],sourceResultsSha=sha(P/'results.json'),followingForcingIndex=ii,followingForcingEndLs=float(q.END[ii]),caseCount=len(f['cases']),cases=[])
 for a in f['cases']:
  mode,param=a['mode'],a['parameter'];prior=sources[mode,param];assert prior['status']=='complete'
  case=Case(end(prior),q.SOL[ii],ii,fc,'follow_trigger',mode,param);row=case.run()
  if mode=='fixed' and param==1200.:
   assert np.array_equal(np.array(case.states),s[i:i+2]);aa,_=case.eval(case.states[0],1200.,uncached=True);assert np.array_equal(aa['stats'],st[i]);row['archivedBaselineExact']=True
  row['priorFile']=prior['file'];row['priorSha']=prior['sha'];row['combinedCoveredSeconds']=prior['coveredSeconds']+row['coveredSeconds'];row['combinedTotalDeltaPa']=prior['totalDeltaPa']+row['totalDeltaPa'];row['combinedNegativeSteps']=prior['negativeSteps']+row['negativeSteps']
  out['cases'].append(row);js(P/'follow-results.json',out)
  print(mode,param,row['status'],row['acceptedSteps'],row['negativeSteps'],row['combinedNegativeSteps'],row['combinedTotalDeltaPa'],row['finalN85KgM2'],flush=True)
if __name__=='__main__':run()
