#!/usr/bin/env python3
"""Independent matched-family support and physical gate scorer. No fitting; all families retained.
Pressure Pa, not RH or column water. Opening rows cannot improve score.
"""
import argparse,gzip,hashlib,json,math,statistics as st
from collections import defaultdict,Counter
from pathlib import Path

def load(p):return json.loads(gzip.decompress(p.read_bytes()))
def sha(x):return hashlib.sha256(x).hexdigest()
def valid(x):return isinstance(x,(int,float)) and math.isfinite(x)
def metrics(rows,c,ix):
    p=c['p'];v=c['vmr'];groups=defaultdict(list);logs=[];diff=[];within=[];censored=0;vr=[]
    for i in ix:
        r=rows[i];a=r['observedP'];b=p[i]
        if b is None:raise AssertionError('missing in common support')
        d=b-a;diff.append(d)
        if a>0 and b>0:
            l=math.log(b/a);logs.append(l);groups[r['sol']].append(l)
        else:censored+=1
        e=r.get('pError')
        if valid(e) and e>0:within.append(abs(d)<=e)
        if valid(r.get('observedVMR')) and valid(v[i]):vr.append(v[i]-r['observedVMR'])
    L=[st.mean(z*z for z in x)for x in groups.values()];safe=lambda f,x:f(x) if x else None
    return {'rows':len(ix),'sols':len({rows[i]['sol']for i in ix}),'nLog':len(logs),'nonPositivePrediction':censored,'logRMSEEqualSol':math.sqrt(st.mean(L)) if L and not censored else None,'logMAEEqualSol':st.mean(st.mean(abs(z)for z in x)for x in groups.values()) if groups and not censored else None,'pBiasPa':safe(st.mean,diff),'pMAEPa':safe(st.mean,[abs(x)for x in diff]),'pRMSEPa':math.sqrt(st.mean(x*x for x in diff)) if diff else None,'nWithinSourceErrorEvaluated':len(within),'withinSourceReportedError':safe(st.mean,within),'vmrMAEPpm':safe(st.mean,[abs(x)for x in vr]),'nVMRPpm':len(vr),'perSolSquaredLogError':{str(k):st.mean(z*z for z in x)for k,x in sorted(groups.items())}}
def support(rows,c):
    for i,r in enumerate(rows):
        if c['marks'][i]==0:assert c['p'][i] is None and c['segment'][i] is None and c['phaseUse'][i] is None;continue
        assert c['marks'][i] in (1,2,3) and valid(c['p'][i]) and c['p'][i]>=0 and valid(c['vmr'][i]) and c['segment'][i] is not None
        if c['marks'][i]==3:assert r['type']=='measured-skin' and r['strict']
        if r['type']=='air-as-skin-proxy':assert c['marks'][i]!=3
        assert abs(c['vmr'][i]-c['p'][i]*1e6/r['pPa'])<1e-4
        F,S,*_=c['phaseUse'][i];assert F>=0 and S>=0

def build(pred,summary):
    p=load(pred);s=load(summary);raw=gzip.decompress(pred.read_bytes());assert sha(raw)==s['rawPredictionSHA'];rows=p['rows'];C=p['cases'];SC=s['cases'];assert C.keys()==SC.keys() and len({r['uid']for r in rows})==len(rows)
    family=defaultdict(dict);byUid={r['uid']:r for r in rows};openingViolations=0
    for k,c in C.items():
        support(rows,c);a=SC[k]['cfg'];family[a['family']][a['mode']]=k
        starts={z['openingUid'] for z in SC[k]['segments'] if 'openingUid' in z}
        assert all(c['marks'][i]==0 for i,r in enumerate(rows) if r['uid'] in starts)
        assert all(r['observedP']>0 for r in rows)
    sets={};
    for site,split,kind in sorted({(r['site'],r['split'],r['type'] or 'missing')for r in rows}):
        for gate in ('strictComplete','anySupported','completeConditional','matched5min','excludeSol60'):
            base=[i for i,r in enumerate(rows)if (r['site'],r['split'],r['type'] or 'missing')==(site,split,kind) and (gate!='matched5min' or not valid(r.get('timeGapMin')) or r['timeGapMin']<=5) and (gate!='excludeSol60' or site!='Phoenix' or r['sol']!=60)]
            modeMark={'strictComplete':3,'completeConditional':2}.get(gate,1)
            obs={};familyBest=[]
            for f,m in sorted(family.items()):
                common=[i for i in base if all(C[k]['marks'][i]>=modeMark for k in m.values())];
                if not common:continue
                mm={name:metrics(rows,C[k],common)for name,k in sorted(m.items())}
                solCount=mm[next(iter(mm))]['sols'];paired={}
                for name in ['sorption','combined']:
                    if name not in mm:continue
                    for control in ['fixed','frost','transport']:
                        if control not in mm:continue
                        a=mm[name]['perSolSquaredLogError'];b=mm[control]['perSolSquaredLogError'];commonSol=a.keys()&b.keys()
                        d=[math.sqrt(b[x])-math.sqrt(a[x])for x in commonSol];paired[name+' vs '+control]={'n':len(d),'positive':sum(x>0 for x in d),'medianGainLogRMSE':st.median(d) if d else None,'minGain':min(d) if d else None,'maxGain':max(d) if d else None}
                obs[f]={'nCommon':len(common),'sols':solCount,'caseIDs':m,'modes':mm,'pairedGainBySol':paired}
            key='|'.join((site,split,kind,gate));sets[key]={'nSource':len(base),'nFamilyWithMatchedSupport':len(obs),'families':obs}
            # Cross-family ranking only on *identical* support across every eligible comparison family,
            # not every family result's own easier segment population.
            if obs:
                mm={f:family[f]for f in obs};allkeys=set(k for m in mm.values()for k in m.values());common=[i for i in base if all(C[k]['marks'][i]>=modeMark for k in allkeys)]
                if common:
                    score={k:metrics(rows,C[k],common)for k in sorted(allkeys)}
                    sets[key]['allEligibleFamiliesCommon']={'nRows':len(common),'nCases':len(allkeys),'metrics':score}
                else:sets[key]['allEligibleFamiliesCommon']={'nRows':0,'nCases':len(allkeys),'metrics':{}}
    return {'predictionsRawSHA':sha(raw),'summaryRawSHA':sha(gzip.decompress(summary.read_bytes())),'nRows':len(rows),'nCases':len(C),'nFamilies':len(family),'gates':sets,'note':'Equal-sol scores on exact per-family common support; cross-family ranking only where universal support exists. Missing/zero model pressure not discarded as favorable; zero means log-gate undefined. Proxy/partial groups never primary, regardless of better scores.'}
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('predictions',type=Path);p.add_argument('summary',type=Path);p.add_argument('out',type=Path);a=p.parse_args();raw=(json.dumps(build(a.predictions,a.summary),sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode();a.out.write_bytes(gzip.compress(raw,compresslevel=9,mtime=0) if a.out.suffix=='.gz' else raw)
